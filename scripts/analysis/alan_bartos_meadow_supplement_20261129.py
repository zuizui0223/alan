"""Reproduce the Czech wet-meadow contrast from Bartoš et al. (2020), table 1.

Usage: python alan_bartos_meadow_supplement_20261129.py article.xml moisture_evidence.csv.gz
Obtain article.xml from https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7285000/fullTextXML
and the roster from results/all_species_forest/decline_traits/ at ALAN main db82976.
Prints JSON. Only the article tables and frozen roster are required.
"""
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from math import log
from pathlib import Path
from statistics import fmean
import sys
import xml.etree.ElementTree as ET


ROSTER_SHA = "f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9"
TABLE_HASHES = {
    "t001": "a870ad4087e7468281f5ff51c9dcc353f145699f0e147358f9d6c9a065b0ceab",
    "t004": "f4047e333b98a13b15ec66a3199afaaf752bcbfb6cdb230ef40705730a8658ed",
}
# POWO species-level crosswalk. For Bistorta and Myosotis, the accepted
# nominotypical subspecies rolls up to its parent species in the roster.
SYNONYMS = {
    "Lychnis flos-cuculi": ("Silene flos-cuculi", "310715-2"),
    "Potentilla palustris": ("Comarum palustre", "30109819-2"),
    "Bistorta major": ("Bistorta officinalis", "693215-1"),
    "Myosotis palustris": ("Myosotis scorpioides", "119167-1"),
}


def table_rows(article, table_id):
    table = article.find(f".//table-wrap[@id='plants-09-00640-{table_id}']")
    rows = [
        [" ".join("".join(cell.itertext()).split()) for cell in row]
        for row in table.findall(".//tr")
    ]
    # JATS wrapper metadata can change without changing the table.
    canonical = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode()
    if hashlib.sha256(canonical).hexdigest() != TABLE_HASHES[table_id]:
        raise ValueError(f"Unexpected headings, numeric cells, or footnote markers in {table_id}")
    return rows


def outcome(cells):
    natural, natural_sd, supplemented, supplemented_sd, pseudo_f, p_value = cells
    if not natural:
        return None
    return {
        "natural_mean": float(natural),
        "natural_sd": float(natural_sd.strip("(±)")),
        "supplemented_mean": float(supplemented),
        "supplemented_sd": float(supplemented_sd.strip("(±)")),
        "pseudo_F": float(pseudo_f),
        "reported_p": float(p_value.strip(" *")),
        "author_positive_test_star": "*" in p_value,
        "ln_supplemented_over_natural": log(float(supplemented) / float(natural)),
    }


def contrast(rows):
    seed_rows = [r for r in rows if r["output_unit"] != "capsule mass (g)"]
    groups = {}
    for key in ("candidate", "reference"):
        values = [r["seed_or_capsule_output"]["ln_supplemented_over_natural"]
                  for r in seed_rows if r["group"] == key]
        groups[key] = {"species": len(values), "mean_ln_ratio": fmean(values) if values else None}
    groups["candidate_minus_reference_mean_ln_ratio"] = (
        groups["candidate"]["mean_ln_ratio"] - groups["reference"]["mean_ln_ratio"]
        if all(groups[k]["species"] for k in ("candidate", "reference")) else None
    )
    return groups


def run(xml_path, roster_path):
    if hashlib.sha256(roster_path.read_bytes()).hexdigest() != ROSTER_SHA:
        raise ValueError("Unexpected frozen macro roster")
    with gzip.open(roster_path, "rt", newline="", encoding="utf-8") as stream:
        index = defaultdict(list)
        for row in csv.DictReader(stream):
            index[row["species"]].append(row)

    article = ET.parse(xml_path)
    reproduction = table_rows(article, "t001")
    visitors = table_rows(article, "t004")
    moth_col = visitors[0].index("Moths")
    total_visits_col = visitors[0].index("Total Visits by Plants")
    visit_rows = {row[0]: row for row in visitors[2:] if row[-1]}
    matched, wet, excluded = [], [], defaultdict(list)
    for cells in reproduction[3:]:
        if not cells[1]:
            continue  # Family heading.
        raw_name = cells[0].rstrip(" *")
        label = SYNONYMS.get(raw_name, (raw_name, None))[0]
        matches = index.get(label, [])
        if len(matches) != 1:
            reason = "unmatched_roster_name" if not matches else "ambiguous_roster_name"
            excluded[reason].append(raw_name)
            continue
        record = matches[0]
        eiv = float(record["indicator"]) if record["indicator"] else None
        unit = {
            "Aegopodium podagraria": "viable seeds per umbellet",
            "Chaerophyllum aromaticum": "viable seeds per umbellet",
            "Crepis paludosa": "viable seeds per capitulum",
            "Tephroseris crispa": "viable seeds per capitulum",
            "Bistorta major": "viable seeds per inflorescence",
            "Dactylorhiza majalis": "capsule mass (g)",
        }.get(raw_name, "viable seeds per flower")
        row = {
            "paper_name": raw_name, "macro_name": label, "id": record["sp"],
            "group": "candidate" if record["candidate"] == "True" else "reference",
            "EIV": eiv, "output_unit": unit,
            "seed_or_capsule_output": outcome(cells[1:7]),
            "individual_seed_weight_table_units": outcome(cells[7:13]),
        }
        matched.append(row)
        if eiv is not None and eiv > 7:
            wet.append(row)
        else:
            reason = "unavailable_frozen_EIV" if eiv is None else "frozen_EIV_le_7"
            excluded[reason].append(raw_name)
    if len(wet) + sum(map(len, excluded.values())) != 22:
        raise ValueError("Table 1 must account for all 22 measured species")
    if len({r["id"] for r in matched}) != len(matched):
        raise ValueError("Two source labels map to a single roster ID")

    focal_visits = visit_rows["Crepis paludosa"]
    direct_seed_rows = [r for r in matched if r["output_unit"] != "capsule mass (g)"]
    site_candidates = [r for r in direct_seed_rows if r["group"] == "candidate"]
    site_summary = {
        "estimand": "Species with direct seed counts at this actual wet meadow in 2017 and a unique roster label, irrespective of species-level EIV. Includes species with missing EIV. The 22 abundant insect-pollinated species were selected in one meadow and season. This is a descriptive comparison for those species.",
        "matched_labels": len(matched),
        "direct_seed_count_contrast": contrast(direct_seed_rows),
        "direct_seed_count_contrast_exact_names_only": contrast(
            [r for r in direct_seed_rows if r["paper_name"] == r["macro_name"]]),
        "leave_one_candidate_out": {
            candidate["macro_name"]: contrast([r for r in direct_seed_rows if r["id"] != candidate["id"]])
            for candidate in site_candidates
        },
        "all_direct_seed_species": [
            {**{k: r[k] for k in ("paper_name", "macro_name", "id", "group", "EIV", "output_unit")},
             **{k: r["seed_or_capsule_output"][k] for k in
                ("natural_mean", "supplemented_mean", "reported_p", "ln_supplemented_over_natural")}}
            for r in direct_seed_rows
        ],
    }
    return {
        "article_doi": "10.3390/plants9050640",
        "source_XML": "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7285000/fullTextXML",
        "table_cell_sha256": TABLE_HASHES,
        "macro_commit": "db82976f834cc048e76e69e6f621ba11e3ef33e5",
        "macro_roster_sha256": ROSTER_SHA,
        "taxonomy": {
            name: {"species_level": value[0],
                   "POWO": "https://powo.science.kew.org/taxon/urn:lsid:ipni.org:names:" + value[1]}
            for name, value in SYNONYMS.items()
        },
        "field_study": {
            "locality": "Chobotovský rybník pond, Železné hory, Czech Republic",
            "latitude_DMS_N": "49°46′57″", "longitude_DMS_E": "15°50′17″", "area_ha": 1.2,
            "field_period": "Early May to mid-July 2017",
            "sampling": "22 abundant insect-pollinated species. 51 insect-pollinated species flowered over the growing season.",
            "original_design": "20–30 selected individuals per species. A flower receiving additional conspecific pollen was compared with a natural control. Both treatments remained open during pollination. Asteraceae treatments used whole heads, and Apiaceae used umbellets. Bistorta and Anemone were paired between neighboring individuals. Bagging after wilting prevented seed loss.",
            "source_statistics": "Means and SD from table 1. Species-level tests are one-sided permutation ANOVA with authors' positive-significance markers. The orchid endpoint is capsule mass in g. The individual seed weight column is in μg as labelled in table 1. No flower-pair data or species-specific sample sizes are given in table 1; the linked supplement is a trait correlation matrix.",
        },
        "wet_eligibility": "Unique frozen macro label with EIV > 7, after listed nomenclatural matches. Missing EIV cannot be filled from the wet field-site description.",
        "excluded_paper_labels_by_reason": dict(excluded),
        "all_wet_species": wet,
        "signed_seed_count_effect": "Natural log of supplemented mean / natural mean on the species' own unit, from rounded table-1 means. Negative values retained. This descriptive quantity differs from the paper's zero-bounded index.",
        "seed_count_contrast_all_wet": contrast(wet),
        "seed_count_contrast_exact_names_only": contrast([r for r in wet if r["paper_name"] == r["macro_name"]]),
        "all_roster_species_at_this_field_site": site_summary,
        "scope": "One candidate species, one meadow and season; the candidate used heads, all eligible seed-count references used flowers. Across-species contrast is descriptive; no light treatment, demography, deposition timing or recruitment.",
        "crepis_visitors_table4": {
            "all_recorded_visits": int(focal_visits[total_visits_col]),
            "moth_cell_as_printed": focal_visits[moth_col],
            "sampling": "72 h per species, equal day and night, across three nearby localities. A visit touched anthers or stigmas. Table totals pool localities and day/night, and are separate from the supplementation experiment.",
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), ensure_ascii=False, indent=2, allow_nan=False))
