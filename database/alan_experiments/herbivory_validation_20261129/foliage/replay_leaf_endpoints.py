"""Decompose Swiss beech leaf means; compare paired Hong Kong sampling rounds."""
import argparse
import hashlib
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import t

HASH = {
    "raw_data_ceppi.xlsx": "b7c0c7a81315db06951cabcfcb070f926236a42d1f05c0b93b65333cad88e78d",
    "Spider_herbivory_to_ALAN_subtropical.zip": "6e1976cf8c744d40d14149a90d9b9da33744288313839d6dcfa5803a54a8c059",
    "Herb_Psyc.csv": "31b2d1d2e6f80b6611bde4f30f335167882cc1bef6a7db9ecb07adf8a2fa55bc",
    "Herb_Aporosa.csv": "9e97943ae6ff3ed8bfd4ba5be08ec58d6e760d568e2f0b296695a8a6d0172e4e",
}
DOSES = {"4000_30": 21, "4000_50": 35, "4000_100": 70}


def checked(data, name):
    if hashlib.sha256(data).hexdigest() != HASH[name]:
        raise ValueError(f"Source checksum mismatch: {name}")
    return BytesIO(data)


def save(rows, output, name):
    pd.DataFrame(rows).to_csv(output / name, index=False, float_format="%.10g")


def beech(source, out):
    filename = "raw_data_ceppi.xlsx"
    df = pd.read_excel(checked((source / filename).read_bytes(), filename), sheet_name="Leaf_area_consumed")
    label = "Treatment (color_intensity)"
    keep = df[df[label].isin(["control", *DOSES])]
    assert len(df) == 855 and len(keep) == 840 and keep["Tree_ID"].nunique() == 56
    assert keep["Perc_Herbivory"].between(0, 100).all()
    rows = []
    for site, site_data in keep.groupby("Site"):
        summaries = {}
        for condition, leaves in site_data.groupby(label):
            assert len(leaves) == 105 and leaves["Tree_ID"].nunique() == 7 and leaves["Site_ID"].nunique() == 1
            loss = leaves["Perc_Herbivory"]
            damaged = loss > 0
            summaries[condition] = (damaged.mean(), loss[damaged].mean(), loss.mean())
        p0, s0, y0 = summaries["control"]
        for condition, lux in DOSES.items():
            p1, s1, y1 = summaries[condition]
            incidence = (p1 - p0) * (s1 + s0) / 2
            severity = (s1 - s0) * (p1 + p0) / 2
            assert np.isclose(y1 - y0, incidence + severity)
            rows.append(dict(site=site, nominal_lux=lux, lit_damage_fraction=p1, dark_damage_fraction=p0,
                             lit_percent_on_damaged=s1, dark_percent_on_damaged=s0,
                             lit_percent_all=y1, dark_percent_all=y0, difference_pp=y1-y0,
                             incidence_contribution_pp=incidence, severity_contribution_pp=severity))
    by_site = pd.DataFrame(rows)
    assert len(by_site) == 6
    mean = by_site.drop(columns="site").groupby("nominal_lux", as_index=False).mean()
    mean.insert(0, "site", "equal_site_mean")
    save(pd.concat([by_site, mean], ignore_index=True), out, "ceppi_dose_decomposition.csv")


def hong_kong(source, out):
    filename = "Spider_herbivory_to_ALAN_subtropical.zip"
    by_site, rounds, contrasts, changes = [], [], [], []
    with ZipFile(checked((source / filename).read_bytes(), filename)) as zip_file:
        for member, species in (("Herb_Psyc.csv", "Psychotria asiatica"), ("Herb_Aporosa.csv", "Aporosa")):
            matches = [name for name in zip_file.namelist() if name.endswith("/Herbivory/"+member) and not name.startswith("__MACOSX/")]
            assert len(matches) == 1
            measurements = pd.read_csv(checked(zip_file.read(matches[0]), member))
            pairs = measurements.pivot(index=["Site", "Site_pair", "Sampling"], columns="Setup", values="Percentage")
            assert len(pairs) == 21 and pairs.index.get_level_values("Site_pair").nunique() == 7
            assert pairs.notna().all().all() and pairs.ge(0).all().all()
            sites = pairs.groupby(level=["Sampling", "Site"]).mean()
            assert len(sites) == 12 and sites.groupby(level="Site").size().eq(3).all()
            sites = sites.assign(difference_pp=sites.lit-sites.unlit)
            by_site.extend(sites.reset_index().assign(species=species).to_dict("records"))
            for time, cells in sites.groupby(level="Sampling"):
                light, dark = cells[["lit", "unlit"]].mean()
                rounds.append(dict(species=species, sampling_round=time, independent_sites=len(cells),
                                   lit_percent=light, unlit_percent=dark, difference_pp=light-dark, ratio=light/dark))
            first, last = sites.loc[1].sort_index(), sites.loc[3].sort_index()
            assert first.index.equals(last.index) and len(first) == 4
            site_change = last["difference_pp"]-first["difference_pp"]
            changes.extend(dict(species=species, site=site, third_minus_first_lit_dark_pp=x)
                           for site, x in site_change.items())
            # Paired cluster influence on a log ratio of marginal means L3/D3 divided by L1/D1.
            score = (last.lit/last.lit.mean() - last.unlit/last.unlit.mean()
                     - first.lit/first.lit.mean() + first.unlit/first.unlit.mean())
            ratio = (last.lit.mean()/last.unlit.mean())/(first.lit.mean()/first.unlit.mean())
            margin = t.ppf(.975, 3)*score.std(ddof=1)/2
            add_margin = t.ppf(.975, 3)*site_change.std(ddof=1)/2
            contrasts.append(dict(species=species, n_sites=4, third_over_first_rr=ratio,
                                  approximate_rr_low=ratio*np.exp(-margin), approximate_rr_high=ratio*np.exp(margin),
                                  third_minus_first_lit_dark_pp=site_change.mean(), difference_low_pp=site_change.mean()-add_margin,
                                  difference_high_pp=site_change.mean()+add_margin, sites_negative_additive_change=int((site_change<0).sum())))
    save(by_site, out, "guo_site_rounds.csv")
    save(rounds, out, "guo_rounds.csv")
    save(contrasts, out, "guo_matched_time_contrasts.csv")
    save(changes, out, "guo_site_time_changes.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Directory with the two original archives")
    parser.add_argument("output", type=Path, help="Output directory for five CSV files")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    beech(args.source, args.output)
    hong_kong(args.source, args.output)
