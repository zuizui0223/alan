"""Connect the Cirsium field experiments to one fixed five-year recording contrast.

Run with the original annual.duckdb. The Swiss coordinate match uses Table 1 of
Küchler (2017), WGS84 degrees/minutes/seconds, rounded to the nearest second.
"""
import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import duckdb
from sklearn.metrics.pairwise import haversine_distances

from compare import OUT, table
from cumulative_exposure import CONTROLS, data, fit
from wet_life_history_lag import contrast_panel, extract

FOCAL = "Cirsium oleraceum"


def long_records(db):
    taxa = table("wet_reproduction/species.csv")
    names = table("wet_partner_composition/species.csv")
    taxa = taxa.merge(names[["sp", "shared_accepted_name_excluded"]], on="sp", validate="1:1")
    mode = taxa["Pollination syndrome"].fillna("").str.split(", ")
    taxa = taxa[taxa.indicator.gt(7) & taxa.status.eq("verified") & ~taxa.shared_accepted_name_excluded
                & mode.map(lambda v: "insect-pollination" in v and "wind-pollination" not in v)].copy()
    focal, = taxa.loc[taxa.accepted.eq(FOCAL), "sp"]
    assert taxa.accepted.is_unique
    # Use the established roster extractor; these traits are unused for this named-species contrast.
    taxa = taxa.assign(life=None, seed=None, vector="insect")
    panel = pd.read_csv(OUT / "unselected_annual_panel.csv.gz")
    roster, hits = extract(db, panel, taxa)
    is_focal = roster.sp.eq(focal)
    # Keep the single focal species and require at least two other wet insect-pollinated species.
    n_other = roster[~is_focal].groupby("site").sp.nunique()
    eligible = set(n_other[n_other >= 2].index)
    groups = [("thistle", is_focal, 1), ("other", ~is_focal, -1)]
    gap, _ = contrast_panel(panel[panel.site.isin(eligible)], roster, hits, groups, minimum=1)
    _, frames = data()
    frame = frames[5].loc[lambda x: x.prospective].merge(gap, on=["site", "y"], validate="1:1")
    frame = frame.groupby("site").filter(lambda g: g.dose.nunique() > 1).copy()
    result = fit(frame.assign(outcome=frame.life_gap), "dose", CONTROLS + ["recent"], shore=False)
    assert result["sites"] == frame.site.nunique()
    result["other_species"] = roster.loc[~is_focal & roster.site.isin(frame.site), "sp"].nunique()
    result["all_eligible_insect_species"] = len(taxa)
    pd.DataFrame([result]).to_csv(OUT / "cirsium_five_year.csv", index=False)
    surveyed_units = frame[["unit_id", "y"]].drop_duplicates()
    with duckdb.connect(str(db), read_only=True) as con:
        con.register("focal_unit_years", surveyed_units)
        locations = con.sql("""select distinct unit_id, y, latitude, longitude
                               from geo join focal_unit_years using(unit_id)""").df()
    assert len(locations) == len(surveyed_units)
    return locations


def swiss_match(locations):
    # Published coordinates, Table 1. O stands for east in this table.
    seconds = pd.DataFrame([
        ("illuminated", 1, 39, 48, 37, 9), ("illuminated", 2, 39, 7, 34, 28),
        ("illuminated", 3, 37, 22, 32, 52), ("dark", 1, 40, 6, 36, 50),
        ("dark", 2, 38, 37, 34, 4), ("dark", 3, 36, 32, 31, 17)],
        columns=["arm", "thesis_site", "lat_min", "lat_sec", "lon_min", "lon_sec"])
    seconds["lat"] = 46 + seconds.lat_min / 60 + seconds.lat_sec / 3600
    seconds["lon"] = 7 + seconds.lon_min / 60 + seconds.lon_sec / 3600
    sources = OUT.parents[1] / "database/alan_experiments"
    giavi = pd.read_csv(sources / "giavi_landscape/giavi_water_context.csv")
    giavi["arm"] = giavi.site_id.str.split("_").str[-1]
    knop = pd.read_csv(sources / "knop_sources/sites_2015_primary.csv").query("fruit_experiment == 1")
    matches = seconds[["thesis_site", "arm", "lat", "lon"]].copy()
    for name, records in [("giavi", giavi), ("knop_fruit", knop)]:
        dist = haversine_distances(np.radians(matches[["lat", "lon"]]),
                                   np.radians(records[["lat", "lon"]])) * 6371008.8
        nearest = records.iloc[dist.argmin(axis=1)].reset_index(drop=True)
        matches[name + "_site"] = nearest.site_id
        matches[name + "_distance_m"] = dist.min(axis=1)
        matches[name + "_same_arm"] = nearest.get("arm", nearest.get("treatment")) == matches.arm
    for name, units in [("any_year", locations), ("2016", locations[locations.y.eq(2016)])]:
        coords = units[["latitude", "longitude"]].drop_duplicates()
        matches["nearest_long_record_m_" + name] = (np.nan if coords.empty else
            haversine_distances(np.radians(matches[["lat", "lon"]]), np.radians(coords)).min(axis=1) * 6371008.8)
    matches.to_csv(OUT / "cirsium_swiss_sites.csv", index=False)
    linked = matches[matches.giavi_distance_m.le(50) & matches.giavi_same_arm].copy()
    linked["pair"] = linked.giavi_site.str.extract(r"pair(\d+)").astype(int)
    assert linked.giavi_site.is_unique
    complete = linked.groupby("pair").arm.nunique().eq(2)
    pairs = table("wet_environment/cirsium_meadow_pairs.csv").set_index("site")
    subset = pairs.loc[complete[complete].index]
    signs = np.array(list(itertools.product([-1, 1], repeat=len(subset))))
    mean = subset.difference.mean()
    p = np.mean(abs(signs @ subset.difference / len(subset)) >= abs(mean) - 1e-10)
    print("2016 paired day visits, direction per pair and matched rounds:")
    print(subset.to_string())
    print("mean log(1+visits) difference, two-sided sign-flip p:", mean, p)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("db", type=Path)
    swiss_match(long_records(parser.parse_args().db))
