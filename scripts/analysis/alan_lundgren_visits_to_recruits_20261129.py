"""Reproduce matched plot-pair sensitivities for Lundgren et al. (2015).

python alan_lundgren_visits_to_recruits_20261129.py 'data for JeO.xlsx'
Input is file 1864473 in 10.6084/m9.figshare.1287696.v1. Uses pandas and openpyxl.
"""
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd


SOURCE = "5a99430b31b0abda93674594963199b3b8ab194addecb7916e34862eeb99bcd9"
SPECIES = ("Leucanthemum", "Centaurea")
STAGES = {
    "visits_per_head_20min": ("Pollinator visitation", "Visitation_rate"),
    "seed_set": ("Seed set and weight", "Seed_set"),
    "next_year_seedlings": ("Seedling recruitment", "Seedlings_following_year"),
}


def arm_statistics(values):
    result = {}
    for species in SPECIES:
        control = float(values[(species, "C")])
        reduced = float(values[(species, "E")])
        result[species] = {"control": control, "reduced": reduced,
                           "reduced_over_control": reduced / control if control else None}
    return result


def summary(panel, keep):
    frame = panel.loc[keep]
    # Compare the ratio of the two means; zeros from observed plots are valid.
    # Within pair, average its eligible years before equally weighting pairs.
    pair_means = frame.groupby(level="pair").mean()
    result = arm_statistics(pair_means.mean())
    for species in SPECIES:
        omission = [arm_statistics(pair_means.drop(index=i).mean())[species]["reduced_over_control"]
                    for i in pair_means.index]
        result[species]["leave_one_pair_out_ratio_range"] = [min(omission), max(omission)]
    return {"pair_years": len(frame), "pairs": len(pair_means), "means": result}


def run(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("Unexpected Figshare file")
    panels, input_audit = {}, {}
    for name, (sheet, value) in STAGES.items():
        table = pd.read_excel(path, sheet_name=sheet)
        table.columns = table.columns.str.strip()
        table["Species"] = table["Species"].str.strip()
        table["Plotname"] = table["Plotname"].str.strip()
        parts = table["Plotname"].str.extract(r"^(\d+)([CE])$")
        if parts.isna().any().any() or not parts[1].eq(table["Exclosure"]).all():
            raise ValueError("Arm label differs from plot name")
        table["pair"] = parts[0].astype(int)
        key = ["Year", "pair", "Species", "Exclosure"]
        if name == "visits_per_head_20min":
            if ((table["Total_no_visits"] / table["Density_of_flowers"] - table[value]).abs().max() > 1e-7):
                raise ValueError("Deposited visitation rate is inconsistent with visit and head counts")
        elif table.groupby(key)[value].nunique().max() != 1:
            raise ValueError("Conflicting repeated plot-year measurements")
        if set(table.Species) != set(SPECIES) or table[value].isna().any():
            raise ValueError("Unexpected species or missing response")
        counts = table.groupby(key).size()
        input_audit[name] = {"rows": len(table), "unique_species_arm_pair_years": len(counts),
                             "observed_zeros": int(table[value].eq(0).sum())}
        panels[name] = table.groupby(key)[value].mean().unstack(["Species", "Exclosure"])
    complete = pd.concat(panels, axis=1).dropna()
    results = {}
    for name, panel in panels.items():
        results[name] = {
            "all_reported_plot_years_each_arm": arm_statistics(panel.mean()),
            "stage_with_both_species_both_arms": summary(panel, panel.dropna().index),
            "same_pairs_years_all_three_stages": summary(panel, complete.index),
        }
    # Rounded means, Table/Methods of the article, DOI 10.1111/1365-2745.12374.
    # The workbook does not identify supplemental flowers for these four means.
    addition = {}
    for species, (open_c, open_e, sup_c, sup_e) in {
        "Leucanthemum": (.63, .44, .55, .51),
        "Centaurea": (.67, .60, .59, .55),
    }.items():
        addition[species] = {"natural_control": open_c, "natural_reduced": open_e,
                             "supplement_control": sup_c, "supplement_reduced": sup_e,
                             "gap_natural_reduced_minus_control": open_e - open_c,
                             "gap_supplemented_reduced_minus_control": sup_e - sup_c,
                             "difference_in_gaps": (sup_e - sup_c) - (open_e - open_c)}
    return {
        "source": "10.6084/m9.figshare.1287696.v1", "file_id": 1864473, "sha256": SOURCE,
        "paper": "10.1111/1365-2745.12374", "roster_commit": "db82976",
        "species": {"Leucanthemum": {"name": "Leucanthemum vulgare", "id": "723WW", "candidate": True, "EIV": None},
                    "Centaurea": {"name": "Centaurea jacea", "id": "S6S6", "candidate": False, "EIV": 5.3}},
        "input_audit": input_audit,
        "field_design": "30 randomized pairs in one Norwegian hay meadow. E restricts pollinator access, C is open. No ALAN manipulation. Visits were recorded in daylight.",
        "aggregation": "Visitation rates averaged over available rounds in species/arm/pair/year. All-reported means equally weight observed plot-years in each arm. Paired estimates weight pairs equally after averaging each pair's available common years. Missing plot-years are not zeros. In the recruits sheet Leucanthemum 7E 2008 occurs twice after trimming spaces, both with 10 next-year seedlings. Count once.",
        "all_three_common_pair_years": [{"flowering_year": int(y), "pair": int(n)} for y, n in complete.index],
        "support_caution": "Shared observations condition on occurrence and measurement. All species need not have been seen in the same 20-minute round. Seedlings in t+1 need not be descendants of the measured flowers.",
        "results": results,
        "supplementation_subexperiment_2006_published_means": addition,
        "supplementation_caution": "Descriptive difference in gaps uses rounded means; separate simple-effect tests in paper are not a test of the interaction. Years 2007-2008 were not supplementation replicates.",
    }


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), ensure_ascii=False, allow_nan=False, indent=2))
