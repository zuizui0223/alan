"""Recorded cover of the fixed baseline wet-species cohort, NPMS inventory visits."""
import argparse
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import statsmodels.api as sm

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("archive", type=Path)
args = parser.parse_args()
plots = pd.read_csv(root / "docs/ALAN_NPMS_INVENTORY_REDETECTION.csv")
species = pd.read_csv(root / "results/all_species_forest/wet_reproduction/species.csv")
groups = species[["accepted", "candidate"]].dropna().drop_duplicates()
assert len(plots) == 97 and groups.accepted.is_unique
with ZipFile(args.archive) as archive:
    def read(name):
        return pd.read_csv(archive.open("data/" + name + ".csv"), low_memory=False)
    observed = read("occurrences_2015to2025")
    surveys = read("sampleinfowithlatlong_2015to2025").set_index("id")
    conversion = read("dominscores").set_index("domin").midPoint
assert (surveys.loc[plots.baseline_id, "survey_id"] == 154).all()
assert (surveys.loc[plots.revisit_id, "survey_id"] == 154).all()
observed["cover"] = observed.domin.map(conversion) * 100
by_visit = dict(tuple(observed.groupby("sample_id")))
results = []
for plot in plots.itertuples():
    first = by_visit[plot.baseline_id].merge(groups, left_on="preferred_taxon", right_on="accepted", validate="many_to_one")
    last = by_visit[plot.revisit_id]
    assert first.taxonversionkey.notna().all() and last.taxonversionkey.notna().all()
    # Conflicting or missing scores cannot supply a change for the full baseline cohort.
    changes = {True: [], False: []}
    recovered = {True: 0, False: 0}
    for (key, group), initial in first.groupby(["taxonversionkey", "candidate"]):
        match = last[last.taxonversionkey == key]
        recovered[group] += int(not match.empty)
        end = match.cover.unique() if not match.empty else [0.0]
        start = initial.cover.unique()
        changes[group].append(end[0] - start[0] if len(end) == len(start) == 1 else np.nan)
    assert [len(changes[True]), len(changes[False]), recovered[True], recovered[False]] == [
        plot.candidate_taxa, plot.comparison_taxa, plot.candidate_redetected, plot.comparison_redetected]
    results.append(dict(baseline_id=plot.baseline_id, candidate_change_pp=np.mean(changes[True]),
                        comparison_change_pp=np.mean(changes[False])))
plots = plots.merge(pd.DataFrame(results), validate="one_to_one")
plots["relative_change_pp"] = plots.candidate_change_pp - plots.comparison_change_pp
plots.to_csv(root / "docs/ALAN_NPMS_INVENTORY_RECORDED_COVER.csv", index=False)
wet = plots.habitat.isin(["Freshwater", "Marsh and fen", "Bog and wet heath"])
for name, population in [("all", plots), ("inland_wet", plots[wet])]:
    sample = population.dropna(subset=["relative_change_pp"])
    bright = sample[sample.light_direction == "increase"].relative_change_pp
    clusters = sample.groupby(["center_row", "center_col"]).ngroup()
    model = sm.OLS(sample.relative_change_pp, sm.add_constant(sample.delta_dn)).fit(
        cov_type="cluster", cov_kwds={"groups": clusters}, use_t=True)
    print(name, "complete", len(sample), "/", len(population), "pixels", clusters.nunique(),
          "slope", model.params.delta_dn, "interval", model.conf_int().loc["delta_dn"].tolist(),
          "bright n", len(bright), "mean", bright.mean(), "negative", (bright < 0).sum(),
          "positive", (bright > 0).sum())
