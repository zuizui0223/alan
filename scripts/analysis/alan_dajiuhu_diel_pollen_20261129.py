"""Read Teng's stigma counts and compare a candidate's Chinese and UK carrier records.

Usage: python alan_dajiuhu_diel_pollen_20261129.py DATA.xlsx moisture_evidence.csv.gz moth.csv day_other.csv day_social_bees.csv --companion Table1.xlsx
Companion binary matrices: https://doi.org/10.3389/fpls.2024.1464970.s005.
Input data: https://doi.org/10.6084/m9.figshare.23004563.v20 (file 43138696).
Norfolk: https://doi.org/10.6084/m9.figshare.c.4633631.v1 (files 17357477, 17357714, 17357720).
Macro: results/all_species_forest/decline_traits/moisture_evidence.csv.gz.
Requires openpyxl. Writes JSON to stdout.
"""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from math import isclose
from statistics import fmean, median

from openpyxl import load_workbook


FOCAL_LABEL = "Epelobium hirsutum"
FOCAL_MATCH = "Epilobium hirsutum"
DEP, GERM = 0, 1
ARMS = ("autogamy", "day", "night", "control")


def positive_links(header, values):
    return {label.strip(): value for label, value in zip(header[1:], values[1:])
            if label and value is not None and value > 0}


def summarise_arms(groups, use_id_means=False, drop_mismatches=False):
    means = {}
    for arm in ARMS:
        by_id = defaultdict(list)
        for plant_id, dep, germ, ungerm in groups[arm]:
            if not drop_mismatches or dep == germ + ungerm:
                by_id[plant_id].append((dep, germ))
        values = [pair for pairs in by_id.values() for pair in pairs]
        if use_id_means:
            values = [(fmean(v[DEP] for v in pairs), fmean(v[GERM] for v in pairs))
                      for pairs in by_id.values()]
        means[arm] = {
            "n": len(values),
            "deposited": fmean(v[DEP] for v in values),
            "germinated": fmean(v[GERM] for v in values),
        }
    contrasts = {}
    for outcome in ("deposited", "germinated"):
        bag, day, night, opened = [means[arm][outcome] for arm in ARMS]
        contrasts[outcome] = {
            "day_over_open": day / opened,
            "night_over_open": night / opened,
            "bag_over_open": bag / opened,
            "open_minus_day": opened - day,
            "night_minus_bag": night - bag,
        }
    return {"arms": means, "contrasts": contrasts}


def norfolk_links(paths):
    sources = [
        ("moth_pollen", 17357477, "eb6a22bd8363d2e688f26355e05b4b7c0876f2b4e5323ae1982f94e36fd7cecb"),
        ("day_flower_visits_other", 17357714, "b723442b39022a38bd0d3db3d68aed18d0eb17db1e4ecc28cbebd4a7b69dbfe8"),
        ("day_flower_visits_social_bees", 17357720, "e12d91673727f68eafbd91e5764e275c340c2b10893e47bbc3cbbd9f0336ca62"),
    ]
    out = {}
    for (key, file_id, expected), path in zip(sources, paths, strict=True):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected Norfolk file for {key}")
        with path.open(encoding="utf-8-sig", newline="") as stream:
            rows = csv.reader(stream)
            header = next(rows)
            row, = [r for r in rows if r[0] == FOCAL_MATCH]
        entries = positive_links(header, [row[0]] + [int(x or 0) for x in row[1:]])
        out[key] = {"figshare_file": file_id, "sha256": expected, "partner_count": len(entries),
                    "frequency_sum": sum(entries.values()), "by_partner": entries}
    return out


def companion_audit(path, night_sheet, inventory):
    expected = "ee10fd434f24967dc4f63fe00d8e7901efe10e9e4deaab98fac8975be1d58de1"
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Unexpected companion network workbook")
    wb = load_workbook(path, read_only=True, data_only=True)
    plants = {r[0]: r for r in wb["Supplementary Table 1"].values if isinstance(r[0], int)}
    source = list(wb["Supplementary Table 3"].values)
    wb.close()
    # Each titled binary matrix is followed by its own header and plant data rows.
    matrices = {}
    for i, row in enumerate(source):
        if not str(row[0]).endswith(" matrix"):
            continue
        names = [v.strip() for v in source[i+1][1:] if isinstance(v, str) and v.strip()]
        values = {}
        for data_row in source[i+2:]:
            if data_row[0] is None or str(data_row[0]).endswith(" matrix"):
                break
            vals = data_row[1:len(names)+1]
            if any(v not in (0, 1) for v in vals):
                raise ValueError(f"Invalid binary matrix {row[0]}")
            values[data_row[0].strip()] = vals
        matrices[row[0]] = (names, values)
    partner_names = [n.strip() for n in night_sheet[0][1:]]
    main = {row[0].strip(): row[1:] for row in night_sheet[1:]}
    supp_names, supp = matrices["Pn matrix"]
    if len(set(partner_names)) != len(partner_names) or supp_names != partner_names or list(supp) != list(main):
        raise ValueError("The printed row/column names do not match")
    if not all(isclose(sum(row), 1, abs_tol=1e-7) for row in main.values()):
        raise ValueError("Expected main nocturnal matrix normalized by plant")

    def column_profiles(matrix):
        return {partner: tuple(plant for plant, vals in matrix.items() if vals[i] > 0)
                for i, partner in enumerate(partner_names)}

    def positive_pairs(profiles):
        return {(s, p) for p, names in profiles.items() for s in names}

    baseline, companion = column_profiles(main), column_profiles(supp)
    main_pairs, companion_pairs = positive_pairs(baseline), positive_pairs(companion)
    focal_cells = {}
    for matrix_name, (headers, plant_rows) in matrices.items():
        focal_cells[matrix_name] = {name: [p for p, v in zip(headers, vals) if v]
                                    for name, vals in plant_rows.items() if name.startswith("Epelobium ")}
    differing = [{"id": n, "main": name.strip(), "companion": plants[n][2].strip(),
                  "night_flags": [night, plants[n][6]]}
                 for n, _, name, _, _, _, night in inventory if name.strip() != plants[n][2].strip()]
    return {"data_doi": "10.3389/fpls.2024.1464970.s005", "paper": "10.3389/fpls.2024.1464970",
            "file": "Table1.xlsx", "sha256": expected, "same_field_programme": True,
            "plant_labels_differing_by_inventory_number": differing, "companion_focal_matrix_labels": focal_cells,
            "support_comparison": {"plants": len(main), "insects": len(partner_names),
                                   "same_plant_and_insect_headers_in_same_order": True,
                                   "positive_links_main": len(main_pairs), "positive_links_companion": len(companion_pairs),
                                   "shared_named_links": len(main_pairs & companion_pairs),
                                   "equal_multisets_of_plant_incidence_profiles_across_insect_columns":
                                       Counter(baseline.values()) == Counter(companion.values()),
                                   "main_column_matches_to_focal_companion_pn_column": {
                                       p: [other for other, signature in baseline.items() if signature == companion[p]]
                                       for p in focal_cells["Pn matrix"][FOCAL_LABEL]}},
            "interpretation": "Main night rows sum to one within plant. The companion matrices are binary. "
                              "A unit entry is not a count of insects or grains. The same column profiles are present "
                              "under a permutation of insect labels. The integrated and separate nighttime matrices "
                              "disagree about the named insect at the focal plant. The daytime pollen-only block "
                              "uses the genus-level plant label. The two reports share field data."}


def analyse(book_path, roster_path, norfolk, companion_path=None):
    hashes = {k: hashlib.sha256(p.read_bytes()).hexdigest()
              for k, p in (("workbook", book_path), ("macro", roster_path))}
    if hashes != {"workbook": "54e6a184524ca75bc0119ced5c9094056f1181f3a76af1eca456a87e6caa8930",
                  "macro": "f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9"}:
        raise ValueError("Input files differ from the published extraction")
    wb = load_workbook(book_path, read_only=True, data_only=True)
    with gzip.open(roster_path, "rt") as f:
        macro = {r["species"]: r for r in csv.DictReader(f)}
    inventory = [row for row in wb["Plants"].values if isinstance(row[0], int)]
    experiment = defaultdict(lambda: defaultdict(list))
    problems = []
    id_arms = defaultdict(set)
    for i, (species, arm, plant_id, germ, ungerm, dep) in enumerate(
            list(wb["nine_species_four_treatments"].values)[1:], 2):
        arm = arm.lower()
        if arm not in ARMS or min(germ, ungerm, dep) < 0:
            raise ValueError(f"Unexpected arm or value at row {i}")
        experiment[species][arm].append((plant_id, dep, germ, ungerm))
        id_arms[species, plant_id].add(arm)
        if dep != germ + ungerm:
            problems.append({"row": i, "species": species, "arm": arm, "id": plant_id,
                             "deposited": dep, "germinated": germ, "ungerminated": ungerm})
    matches = {}
    for _, family, name, abundance, transect, day_pollen, night_trap in inventory:
        taxon = name.strip()
        # This single probable spelling correction stays separate from exact matches.
        key = FOCAL_MATCH if taxon == FOCAL_LABEL and family.strip() == "Onagraceae" else taxon
        if key in macro:
            m = macro[key]
            matches[taxon] = {"macro_name": key, "match": "exact" if key == taxon else "probable_spelling",
                              "candidate": m["candidate"] == "True", "macro_id": m["sp"],
                              "moisture": float(m["indicator"]) if m["indicator"] else None,
                              "in_access_experiment": taxon in experiment, "plot_abundance": abundance,
                              "day_transect": transect, "day_pollen": day_pollen, "night_trap": night_trap}
    day_sheet = list(wb["Diurnal_network"].values)
    starts = {r[0]: i for i, r in enumerate(day_sheet) if "network" in str(r[0]).lower()}
    day_start = starts["Diurnal pollen analysis network"]
    focal_day = next(r for r in day_sheet[day_start+1:] if r[0] == FOCAL_LABEL)
    night_sheet = list(wb["Nocturnal_network"].values)
    focal_night = next(r for r in night_sheet[1:] if r[0] == FOCAL_LABEL)
    roster_result = {}
    for name, groups in sorted(experiment.items()):
        roster_result[name] = {
            "as_recorded": summarise_arms(groups),
            "equal_weight_ids_within_arm": summarise_arms(groups, use_id_means=True),
            "exclude_inconsistent_totals": summarise_arms(groups, drop_mismatches=True),
        }
    night_history = {r[2].strip(): r[6] for r in inventory}
    grouped = {}
    for flag in ("yes", "no"):
        names = sorted(s for s in experiment if night_history[s] == flag)
        ratios = [roster_result[s]["as_recorded"]["contrasts"]["germinated"]["day_over_open"] for s in names]
        grouped[flag] = {"species": names, "median_day_over_open_germinated_count": median(ratios),
                         "min_max": [min(ratios), max(ratios)]}
    companion = companion_audit(companion_path, night_sheet, inventory) if companion_path else None
    for flag, summary in grouped.items():
        summary["sensitivity_medians"] = {
            mode: median(roster_result[s][mode]["contrasts"]["germinated"]["day_over_open"]
                         for s in summary["species"])
            for mode in ["equal_weight_ids_within_arm", "exclude_inconsistent_totals"]
        }
    wb.close()
    return {
        "companion_audit": companion,
        "source": {"study": "10.1016/j.gecco.2024.e02798", "data": "10.6084/m9.figshare.23004563.v20",
                   "figshare_file": 43138696, "sha256": hashes, "role": "Diel access under ambient conditions; no ALAN manipulation."},
        "network_n": len(inventory), "exact_and_conditional_spelling_matches": matches,
        "focal_network_positive_entries": {"source_label": FOCAL_LABEL,
            "day_pollen": positive_links(day_sheet[day_start], focal_day),
            "night_pollen": positive_links(night_sheet[0], focal_night)},
        "norfolk_same_candidate": {"study": "10.1098/rsbl.2019.0877", "dataset": "10.6084/m9.figshare.c.4633631.v1",
                                   "species": FOCAL_MATCH, "matrices": norfolk_links(norfolk)},
        "access_rows": sum(len(v) for arms in experiment.values() for v in arms.values()),
        "distinct_species_id_keys": len(id_arms),
        "distinct_species_arm_id_keys": sum(len(v) for v in id_arms.values()),
        "species_id_keys_used_in_multiple_arms": [[s, i, sorted(a)] for (s, i), a in sorted(id_arms.items()) if len(a) > 1],
        "raw_total_discrepancies": problems, "species_results": roster_result,
        "access_by_detection_in_night_transport_network": grouped,
        "scope": "Counts of conspecific pollen on stigmas, not seeds. No site or sampling-round key in the four-arm sheet. Ratios are descriptive. Night-trap pollen does not timestamp flower contact.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("macro", type=Path)
    parser.add_argument("norfolk", type=Path, nargs=3, help="Moth, daytime other and daytime social-bee CSV files, in that order.")
    parser.add_argument("--companion", type=Path, help="Table1.xlsx from the companion network paper")
    a = parser.parse_args()
    print(json.dumps(analyse(a.workbook, a.macro, a.norfolk, a.companion), ensure_ascii=False, indent=2, allow_nan=False))
