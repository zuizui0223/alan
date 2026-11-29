"""Read Giavi et al.'s Zenodo 4540407 data.Rdata and the ALAN macro crosswalk.

Usage: python alan_giavi_wet_common_rounds_20261129.py data.Rdata results/all_species_forest/wet_environment/giavi_diurnal.csv
Requires rdata (tested with 1.1.0). Output JSON is written to stdout.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import fmean

import rdata

RDATA_SHA = "fb72e4e8a238371acacfb83e950348d9765eb24f72923802084c8fe5cff7e4bf"
CROSSWALK_BLOB = "b54cadf945edf2eac129d1b45ce9d5edcbda78cf"
GUILDS = {"Diptera", "Hymenoptera", "Coleoptera"}
FOCAL = "Cirsium_oleraceum"
CONTROL = "Filipendula_ulmaria"


def crosswalk(path):
    data = path.read_bytes()
    if hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest() != CROSSWALK_BLOB:
        raise ValueError("Unexpected macro crosswalk")
    return {r["label"]: r for r in csv.DictReader(data.decode().splitlines())}


def cells_from_source(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != RDATA_SHA:
        raise ValueError("Unexpected Zenodo source")
    raw = rdata.read_rda(path)["DAT"]
    cells = defaultdict(dict)
    support = defaultdict(set)
    events = set()
    for (plant, site, r, arm), values in raw.groupby(
        ["plant", "site", "repeate", "treatment"], observed=True
    ):
        if set(values.insect_group) != GUILDS or len(values) != 3:
            raise ValueError("Missing or repeated insect order")
        if values.plab.nunique() != 1 or values.plab.isna().any() or values.plab.iloc[0] <= 0:
            raise ValueError("Unknown or inconsistent floral cover")
        if values.dVis.isna().any() or any(v < 0 or v % 1 for v in values.dVis):
            raise ValueError("Invalid visit count")
        event = (int(site), int(r))
        if arm not in ("C", "T") or int(r) != r:
            raise ValueError("Unknown sampling key")
        cells[plant, event][arm] = {"visits": int(values.dVis.sum()), "cover": float(values.plab.iloc[0])}
        events.add(event)
    for (plant, event), by_arm in cells.items():
        if set(by_arm) == {"C", "T"}:
            support[plant].add(event)
    return cells, support, {"order_rows": len(raw), "sampled_plant_arm_round_cells": sum(len(arms) for arms in cells.values()),
                            "daytime_visits": int(raw.dVis.sum()), "meadows_paired": raw.site.nunique(),
                            "survey_rounds_within_meadow_pairs": len(events)}


def equal_meadow_mean(values):
    by_meadow = defaultdict(list)
    for (site, _), value in values.items():
        by_meadow[site].append(value)
    return fmean(fmean(group) for group in by_meadow.values())


def summary(plant, cells, events):
    difference = {}
    measures = {}
    for arm in ("C", "T"):
        rows = {key: cells[plant, key][arm] for key in events}
        measures[arm] = {
            "mean_visits": equal_meadow_mean({k: v["visits"] for k, v in rows.items()}),
            "mean_flower_cover_units": equal_meadow_mean({k: v["cover"] for k, v in rows.items()}),
            "mean_visits_per_cover_unit": equal_meadow_mean({k: v["visits"] / v["cover"] for k, v in rows.items()}),
        }
    for key in events:
        row = cells[plant, key]
        difference[key] = math.log1p(row["T"]["visits"]) - math.log1p(row["C"]["visits"])
    dark, lit = measures["C"], measures["T"]
    return {"paired_rounds": len(events), "meadow_pairs": len({key[0] for key in events}),
            "by_arm": measures,
            "mean_lit_minus_dark_log1p_total_visits": equal_meadow_mean(difference),
            "lit_over_dark_ratio_of_mean_visits": lit["mean_visits"] / dark["mean_visits"],
            "lit_over_dark_ratio_of_mean_visits_per_cover_unit": lit["mean_visits_per_cover_unit"] / dark["mean_visits_per_cover_unit"]}


def run(source, lookup):
    links = crosswalk(lookup)
    cells, support, totals = cells_from_source(source)
    if {plant for plant, _ in cells} != set(links):
        raise ValueError("Raw and project plant labels do not match")
    wet = {label for label, row in links.items() if row["moisture"] and float(row["moisture"]) > 7}
    if wet != {FOCAL, CONTROL} or links[FOCAL]["candidate"] != "True" or links[CONTROL]["candidate"] != "False":
        raise ValueError("Wet macro classification has changed")
    common = sorted(support[FOCAL] & support[CONTROL])
    gates = []
    for name in sorted(links):
        both = support[FOCAL] & support[name]
        gates.append({"label": name, "macro_screened": links[name]["screened"] == "TRUE",
                      "macro_candidate": {"True": True, "False": False, "": None}[links[name]["candidate"]],
                      "moisture_EIV": float(links[name]["moisture"]) if links[name]["moisture"] else None,
                      "own_paired_rounds": len(support[name]), "own_meadow_pairs": len({k[0] for k in support[name]}),
                      "joint_rounds_with_cirsium": len(both), "joint_meadow_pairs_with_cirsium": len({k[0] for k in both})})
    common_results = {name: summary(name, cells, common) for name in sorted(wet)}
    c, f = common_results[FOCAL], common_results[CONTROL]
    measures = ["lit_over_dark_ratio_of_mean_visits", "lit_over_dark_ratio_of_mean_visits_per_cover_unit"]
    return {
        "provenance": {"doi": "10.5281/zenodo.4540407", "paper": "10.1038/s41467-021-22011-8",
                       "sha256_data_Rdata": RDATA_SHA, "macro_crosswalk": "results/all_species_forest/wet_environment/giavi_diurnal.csv",
                       "macro_crosswalk_git_blob": CROSSWALK_BLOB},
        "analysis": "For each plant and both arms of a meadow-pair survey round, sum the three recorded insect orders. Retain both species and both arms for joint comparisons. Average within meadow pairs first, then equally across pairs. Floral cover units estimate circles ~5 cm in diameter. Rates divide visits by cover within each arm and round before averaging. Both metrics are descriptive. This is one programme; the deposited data specify round IDs, without calendar dates.",
        "source_dimensions": totals,
        "plant_coverage": gates,
        "all_available_per_wet_species": {name: summary(name, cells, sorted(support[name])) for name in sorted(wet)},
        "common_round_observations": [{"meadow_pair": k[0], "survey_round": k[1], **{name: cells[name, k] for name in sorted(wet)}} for k in common],
        "on_common_rounds": common_results,
        "on_common_rounds_candidate_over_reference": {metric: c[metric] / f[metric] for metric in measures},
        "on_common_rounds_difference_of_mean_log1p_visit_contrasts": c["mean_lit_minus_dark_log1p_total_visits"] - f["mean_lit_minus_dark_log1p_total_visits"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rdata", type=Path)
    parser.add_argument("crosswalk", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.rdata, args.crosswalk), indent=2))
