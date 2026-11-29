"""Audit the Rodger 2021 open/exclusion data against the frozen ALAN species rosters.

Usage: python alan_rodger_wet_candidate_bridge_20261129.py S3_pc_publish.csv moisture_evidence.csv.gz species.csv
The first input is Figshare file 28041726. Both rosters are from ALAN main db82976.
"""
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod
from pathlib import Path
from statistics import fmean


EXPECTED = (
    "38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a",
    "f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9",
    "acf851b087e81b0897437db187a34437ed9ffe9ad75d220b7e1e3ea239f390ae",
)
# Rodger row 339 is the GloPL label V. microcarpum. The cited primary paper
# (10.1139/b96-165) reports V. oxycoccos. Retain 339 in the source audit only.
UNCONFIRMED_TAXON = "339"


def species_values(rows):
    by_taxon = defaultdict(lambda: defaultdict(list))
    for row in rows:
        name = row["genus.species"].replace("_", " ")
        by_taxon[name][row["taxon.population.code"]].append(float(row["pc.comb.r"]))
    return {name: fmean(fmean(values) for values in pops.values())
            for name, pops in by_taxon.items()}


def matched_values(roster, values, global_names, names=("species",)):
    indices = {key: Counter(row[key] for row in roster) for key in names}
    output = []
    for row in roster:
        if global_names[row["species"]] != 1:
            continue
        labels = {row[key] for key in names if indices[key][row[key]] == 1 and row[key] in values}
        if len(labels) == 1:
            label = labels.pop()
            output.append(dict(row, study_name=label, pc=values[label]))
    # A source species can only be linked to one macro ID in any given matching rule.
    counts = Counter(row["study_name"] for row in output)
    return [row for row in output if counts[row["study_name"]] == 1]


def count_groups(rows):
    return {k: sum(r["candidate"] == val for r in rows)
            for k, val in [("candidate", "True"), ("reference", "False")]}


def matched_contrast(rows, keys, exact=False):
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        groups[tuple(r[k] for k in keys)][r["candidate"]].append(r["pc"])
    common = [g for g in groups.values() if "True" in g and "False" in g]
    n = sum(len(g["True"]) for g in common)
    result = {
        "strata": len(common), "candidates": n,
        "references": sum(len(g["False"]) for g in common),
        "mean_difference_candidate_minus_reference":
            sum(len(g["True"]) * (fmean(g["True"]) - fmean(g["False"])) for g in common) / n if n else None,
    }
    if exact and common:
        possible = []
        for g in common:
            n_candidate = len(g["True"])
            values = g["True"] + g["False"]
            total = sum(values)
            strata_totals = []
            for selected in combinations(values, n_candidate):
                subtotal = sum(selected)
                contrast = subtotal - n_candidate * (total - subtotal) / len(g["False"])
                strata_totals.append(contrast)
            possible.append(strata_totals)
        observed = abs(result["mean_difference_candidate_minus_reference"])
        denominator = prod(map(len, possible))
        extreme = sum(abs(sum(parts) / n) >= observed - 1e-12 for parts in product(*possible))
        result["exact_within_stratum_label_permutation"] = {
            "assignments": denominator, "as_or_more_extreme": extreme,
            "two_sided_p": extreme / denominator,
        }
    return result


def run(source, macro_path, wet_path):
    for path, expected in zip((source, macro_path, wet_path), EXPECTED):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Unexpected input digest: {path}")
    with source.open(encoding="latin1", newline="") as handle:
        raw = list(csv.DictReader(handle))
    with gzip.open(macro_path, "rt", newline="", encoding="utf8") as handle:
        macro = list(csv.DictReader(handle))
    with wet_path.open(encoding="utf8", newline="") as handle:
        wet = list(csv.DictReader(handle))
    macro_ids = {r["sp"]: r for r in macro}
    names = Counter(r["species"] for r in macro)
    for r in wet:
        for key in ("species", "indicator", "candidate"):
            if r[key] != macro_ids[r["sp"]][key]:
                raise ValueError((r["sp"], key))
        r.update({k: macro_ids[r["sp"]][k] for k in ("site_region", "island_band", "site_band")})
    errors = []
    for r in raw:
        metric = r["pc.comb.fec.var"]
        op = float(r[f"open.{metric}.x"])
        bag = float(r[f"auto.{metric}.x"])
        predicted = max(0, 1 - bag / op) if op > 0 else 0
        errors.append(abs(predicted - float(r["pc.comb.r"])))
    if max(errors) > 1e-8:
        raise ValueError("Source composite index failed independent reconstruction")
    summary = {}
    for label, rows in [
        ("source_labels", raw),
        ("withhold_uncorroborated_label", [r for r in raw if r["pc.unique.number"] != UNCONFIRMED_TAXON]),
    ]:
        values = species_values(rows)
        population = matched_values(macro, values, names)
        wet_exact = matched_values(wet, values, names)
        moist = matched_values(wet, values, names, ("species", "accepted"))
        summary[label] = {
            "all_exact_binomials": count_groups(population),
            "all_unstratified": matched_contrast(population, ()),
            "all_matched": matched_contrast(population, ("site_region", "island_band", "site_band"), exact=True),
            "wet_exact_binomials": count_groups(wet_exact),
            "wet_with_accepted_names": count_groups(moist),
            "wet_matched": matched_contrast(moist, ("site_region", "island_band", "site_band")),
            "wet_region_only": matched_contrast(moist, ("site_region",)),
            "wet_matched_labels": [{"id": r["sp"], "name": r["study_name"], "candidate": r["candidate"] == "True",
                                    "EIV": float(r["indicator"]), "mean_pc": r["pc"]} for r in moist],
        }
    raw_wet_candidates = {r["name"] for r in summary["source_labels"]["wet_matched_labels"] if r["candidate"]}
    fields = ("pc.unique.number", "study", "source.dataset", "year.study.estimate", "genus.species",
              "taxon.population.code", "latitude", "longitude", "open.fs.x", "auto.fs.x", "pc.comb.r")
    candidate_records = [{k: r[k] for k in fields} for r in raw
                         if r["genus.species"].replace("_", " ") in raw_wet_candidates]
    return {
        "source_doi": "10.6084/m9.figshare.14607882.v1", "figshare_file": 28041726,
        "source_sha256": EXPECTED[0], "macro_commit": "db82976f834cc048e76e69e6f621ba11e3ef33e5",
        "published_dataset": {"records": len(raw), "binomials": len(species_values(raw)),
                              "study_strings": len({r["study"] for r in raw}),
                              "population_codes": len({r["taxon.population.code"] for r in raw}),
                              "max_absolute_error_pc": max(errors)},
        "denominators": {"all": count_groups(macro), "wet_EIV_gt_7": count_groups(wet)},
        "summary": summary, "source_rows_for_wet_candidates": candidate_records,
        "primary_reference": "10.1139/b96-165",
        "interpretation": "1 independent source publication for the 3 wet candidate matches in this dataset. Primary paper names V. oxycoccos. Species identity under a modern narrow taxonomy is unresolved. Removing the paper removes all candidate matches. Visitor exclusion assesses baseline reproductive contribution, without a light or time-of-day treatment.",
    }


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), ensure_ascii=False, indent=2, allow_nan=False))
