"""Compare fixed sets of mechanism proxies with geographically held-out observations."""
from pathlib import Path
from io import BytesIO
import subprocess
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

OUT = Path(__file__).resolve().parent
MAIN = "23f35623462287c686cfb878bffab94318a5696a"
PANEL = "6a9a484422eb6ee8e8fd739e6652dda9a371040f"


def table(path, rev=MAIN):
    path = "results/all_species_forest/" + path
    blob = subprocess.check_output(["git", "show", rev + ":" + path], cwd=OUT)
    return pd.read_csv(BytesIO(blob), compression="gzip" if path.endswith(".gz") else None)


def plant_data():
    plants = table("wet_reproduction/species.csv")
    partners = table("wet_partner_composition/species.csv")
    context = table("decline_traits/moisture_evidence.csv.gz")
    f = plants.merge(partners[["sp", "shared_accepted_name_excluded", "visitors_documented"]],
                     on="sp", validate="1:1").merge(context[["sp", "site_region", "site_band", "island_band"]],
                                                     on="sp", validate="1:1")
    f = f.loc[~f.shared_accepted_name_excluded].dropna(
        subset=["Pollination syndrome", "Generative reproduction type"]).copy()
    f["visitor_coverage"] = np.log1p(f.visitors_documented)
    for column, tokens in [("Pollination syndrome", ["insect-pollination", "wind-pollination", "selfing"]),
                           ("Generative reproduction type", ["mixed mating", "self-incompatibility", "autogamy"])]:
        for token in tokens:
            f[token] = f[column].str.contains(token, regex=False).astype(int)
    f["walton_table_match"] = f.walton_s3_moths.notna().astype(int)
    f["transport_review_entry"] = f.moth_transport_reviewed.notna().astype(int)
    base = ["indicator", "site_band", "island_band", "visitor_coverage"]
    blocks = {"pollination_mode": ["insect-pollination", "wind-pollination", "selfing"],
              "mating_system": ["mixed mating", "self-incompatibility", "autogamy"],
              "moth_pollen_record": ["documented_transport"],
              "moth_spider_link_record": ["moth_spider_any"]}
    return f, base, blocks


def site_data():
    f = table("wet_water/coordinate_trends.csv.gz", PANEL).merge(
        table("wet_shore/distance.csv").query("status == 'ok'")[["unit_id", "distance_m"]],
        on="unit_id", validate="1:1")
    f = f.groupby("block").filter(lambda g: len(g) > 1 and g.light.max() - g.light.min() > 1e-8).copy()
    base = "light light0 temp0 rain0 temp_trend rain_trend built0 built effort days spring summer autumn start span years island nc nr".split()
    blocks = {"water_proximity": ["distance_m"], "initial_surface_water": ["area0", "freq0"],
              "surface_water_change": ["area_trend", "freq_trend"]}
    for variables in blocks.values():
        for v in variables.copy():
            interaction = "light_x_" + v
            f[interaction] = f.light * f[v]
            variables.append(interaction)
    return f, base, blocks


def joint_data(sites, site_base, water_blocks):
    """Species composition at the first survey only, before estimating the long-term trend."""
    roster = pd.read_csv(OUT / "first_year_species.csv.gz")
    assert not roster.duplicated(["unit_id", "sp"]).any()
    plants = table("wet_reproduction/species.csv")
    links = table("wet_partner_composition/species.csv")
    f = roster.merge(plants, on=["sp", "candidate"], validate="m:1").merge(
        links[["sp", "visitors_documented", "shared_accepted_name_excluded"]], on="sp", validate="m:1")
    assert len(f) == len(roster)
    # Keep all detections in the baseline roster. Do not assign ambiguous links to a species.
    valid_link = ~f.shared_accepted_name_excluded
    pollination = f["Pollination syndrome"]
    mating = f["Generative reproduction type"]
    features = pd.DataFrame({
        "insect": pollination.str.contains("insect-pollination", na=False),
        "si_record": mating.str.contains("self-incompatibility", na=False),
        "pollen_record": f.documented_transport & valid_link,
        "spider_record": f.moth_spider_any & valid_link,
        "pollination_known": pollination.notna(), "mating_known": mating.notna(),
        "walton_match": f.walton_s3_moths.notna(), "review_entry": f.moth_transport_reviewed.notna(),
        "visitors_listed": (f.visitors_documented > 0) & valid_link})
    keys = [f.unit_id, f.candidate]
    means = features.groupby(keys).mean()
    difference = means.xs(True, level=1) - means.xs(False, level=1)
    counts = f.groupby(keys).size().unstack().rename(columns={True: "candidate_start_n", False: "reference_start_n"})
    joint = sites.merge(difference.dropna(), on="unit_id", validate="1:1").merge(counts, on="unit_id", validate="1:1")
    base = site_base + ["candidate_start_n", "reference_start_n", "pollination_known", "mating_known",
                        "walton_match", "review_entry", "visitors_listed"]
    biological = {"insect_pollination_record": "insect", "self_incompatibility_record": "si_record",
                  "moth_pollen_record": "pollen_record", "moth_spider_link_record": "spider_record"}
    blocks = water_blocks.copy()
    for name, variable in biological.items():
        interaction = "light_x_" + variable
        joint[interaction] = joint.light * joint[variable]
        blocks[name] = [variable, interaction]
    return joint, base, blocks


def compare(kind, f, base, blocks, id_col, region, target):
    sets = {"baseline": base, **{name: base + v for name, v in blocks.items()},
            "all_proxies": base + sum(blocks.values(), [])}
    assert f[id_col].is_unique and f[sets["all_proxies"] + [region, target]].notna().all().all()
    pred = f[[id_col, region, target]].rename(columns={id_col: "id", region: "region", target: "observed"}).copy()
    species = target == "candidate"
    diagnostics = []
    for group in sorted(f[region].unique()):
        test = f[region].eq(group)
        for name, cols in sets.items():
            estimator = LogisticRegression(C=0.05, max_iter=1000) if species else Ridge(alpha=10)
            model = make_pipeline(StandardScaler(), estimator)
            model.fit(f.loc[~test, cols], f.loc[~test, target])
            if kind == "joint_sites" and name in blocks:
                main_cols = base + [v for v in blocks[name] if not v.startswith("light_x_")]
                main_model = make_pipeline(StandardScaler(), Ridge(alpha=10)).fit(f.loc[~test, main_cols], f.loc[~test, target])
                pred.loc[test, name + "_main_only"] = main_model.predict(f.loc[test, main_cols])
                for v in blocks[name]:
                    if v.startswith("light_x_"):
                        j = cols.index(v)
                        diagnostics.append(dict(region=group, model=name, variable=v,
                            slope=model[-1].coef_[j] / model[0].scale_[j]))
            x = f.loc[test, cols]
            pred.loc[test, name] = model.predict_proba(x)[:, 1] if species else model.predict(x)
    assert pred.notna().all().all()
    pred["analysis"] = kind
    pred.to_csv(OUT / (kind + "_predictions.csv"), index=False)
    y = pred.observed.astype(float)
    losses = pd.DataFrame(index=f.index)
    for name in sets:
        p = pred[name]
        losses[name] = -y * np.log(p) - (1 - y) * np.log1p(-p) if species else (y - p)**2
    by_region = losses.groupby(pred.region).mean()
    by_region.to_csv(OUT / (kind + "_regional_losses.csv"))
    if diagnostics:
        pd.DataFrame(diagnostics).to_csv(OUT / "joint_training_interactions.csv", index=False)
    rows = []
    for name in sets:
        gain = losses.baseline - losses[name]
        region_gain = by_region.baseline - by_region[name]
        # Influence of dropping one evaluation region from the paired score; no refitting.
        omitted = [(gain[pred.region.ne(r)].mean()) for r in by_region.index]
        rows.append(dict(analysis=kind, model=name, n=len(f), regions=len(by_region),
                         mean_loss=losses[name].mean(), gain=gain.mean(),
                         relative_gain_pct=100 * gain.mean() / losses.baseline.mean(),
                         equal_region_relative_gain_pct=100 * region_gain.mean() / by_region.baseline.mean(),
                         regions_improved=(region_gain > 0).sum(),
                         omission_gain_min=min(omitted), omission_gain_max=max(omitted)))
    if kind == "joint_sites":
        rng = np.random.default_rng(20261202)
        sizes = pred.groupby("region").size().to_numpy()
        resample = rng.integers(len(sizes), size=(5000, len(sizes)))
        baseline = by_region.baseline.to_numpy() * sizes
        for row in rows:
            name = row["model"]
            error = by_region[name].to_numpy() * sizes
            pct = 100 * (baseline - error)[resample].sum(axis=1) / baseline[resample].sum(axis=1)
            row["block_boot_low_pct"], row["block_boot_high_pct"] = np.quantile(pct, [0.025, 0.975])
            if name in blocks:
                main_loss = ((pred[name + "_main_only"] - y)**2).mean()
                row["interaction_gain_pct_of_baseline"] = 100 * (main_loss - losses[name].mean()) / losses.baseline.mean()
    return rows


if __name__ == "__main__":
    plants, plant_base, plant_blocks = plant_data()
    sites, site_base, site_blocks = site_data()
    print("Plant cases:", plants.candidate.sum(), "of", len(plants))
    print(plants[["documented_transport", "moth_spider_any"]].sum())
    results = compare("species", plants, plant_base + ["walton_table_match", "transport_review_entry"],
                      plant_blocks, "sp", "site_region", "candidate")
    results += compare("species_without_source_coverage", plants, plant_base, plant_blocks,
                       "sp", "site_region", "candidate")
    results += compare("sites", sites, site_base, site_blocks, "unit_id", "block", "rate_difference")
    joint, joint_base, joint_blocks = joint_data(sites, site_base, site_blocks)
    results += compare("joint_sites", joint, joint_base, joint_blocks, "unit_id", "block", "rate_difference")
    summary = pd.DataFrame(results)
    summary.to_csv(OUT / "comparison.csv", index=False)
    print(summary.round(4).to_string(index=False))
