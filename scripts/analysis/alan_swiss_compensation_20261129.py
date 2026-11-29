"""Crosswalk plant visits before lighting to the later Swiss daylight survey.

Usage: python alan_swiss_compensation_20261129.py mmc1.docx moisture_evidence.csv.gz wcvp.zip giavi_diurnal.csv

mmc1.docx is Appendix A to Razanajatovo et al. (2024). The macro roster,
Giavi survey crosswalk and WCVP match the pinned files used by this project.
The published appendix has plant-presence flags pooled over sites and dates.
"""
import csv
import gzip
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

from alan_glopl_shared_study_20261129 import unique_taxa

APPENDIX = "https://ars.els-cdn.com/content/image/1-s2.0-S1439179124000318-mmc1.docx"
W = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
GIT_BASE = "db82976"
HASHES = {
    "appendix": "d65aeb6fccae783ae7e824c59efae86ba1525c2b8a4531a7e01f497c1c6885f2",
    "macro": "f50c1d28447ab44f13e19269c1521a1ba0feafa69a081e3c2bc448c26640bac9",
    "wcvp": "d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa",
    "giavi": "1691b60b459742ad59e0e62044cbefb98d3e0a41d4b9f7dc1498e399e03351d1",
}
CATEGORIES = {("Yes", "Yes"): "day_and_night", ("No", "Yes"): "day_only",
              ("Yes", "No"): "night_only"}


def read_visits(docx):
    with ZipFile(docx) as doc:
        root = ET.fromstring(doc.read("word/document.xml"))
    for table in root.findall(".//w:tbl", W):
        rows = []
        for tr in table.findall("w:tr", W):
            rows.append(["".join(t.text or "" for t in cell.findall(".//w:t", W)).strip()
                         for cell in tr.findall("w:tc", W)])
        if rows[0] == ["Plant species", "Visited at night", "Visited during the day"]:
            records = {name: CATEGORIES[(night, day)] for name, night, day in rows[1:]}
            if len(records) != len(rows) - 1:
                raise ValueError("Duplicate source label")
            return records
    raise ValueError("Appendix A Table 2 not found")


def group_counts(rows):
    return {g: {level: sum(r["group"] == g and r["observed_2014"] == level for r in rows)
                for level in sorted(CATEGORIES.values())} for g in ["candidate", "reference"]}


def focal_transects():
    # Read visually from the printed means in Knop et al., Extended Data Tables 2 and 4.
    # Day/night counts are a different sample from the dark/lit counts.
    counts = {"all_visitors": (27.8, 34.9, 74.6, 27.2),
              "author_strict_taxonomic_subset": (26.5, 26.6, 43.7, 13.7)}
    return {group: {"2014_day": day, "2014_night": night,
                    "2014_night_over_day": night / day,
                    "2015_night_dark": dark, "2015_night_lit": lit,
                    "2015_night_lit_over_dark": lit / dark}
            for group, (day, night, dark, lit) in counts.items()}


def analyze(appendix, macro, wcvp, giavi):
    for label, path in zip(HASHES, [appendix, macro, wcvp, giavi]):
        if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES[label]:
            raise ValueError(f"Source hash changed: {path}")
    visits = read_visits(appendix)
    with gzip.open(macro, "rt", newline="") as f:
        roster = {r["sp"]: r for r in csv.DictReader(f)}
    with giavi.open(newline="") as f:
        later = {r["label"].replace("_", " "): int(r["shared_meadow_pairs"]) for r in csv.DictReader(f)}

    direct = defaultdict(set)
    for sp, r in roster.items():
        direct[r["species"]].add(sp)
    taxa = unique_taxa(wcvp, set(visits) | set(direct))
    taxon_codes = defaultdict(set)
    for name, codes in direct.items():
        if name in taxa:
            taxon_codes[taxa[name]].update(codes)

    records, unmatched = [], []
    for name, category in visits.items():
        exact = direct.get(name, set())
        possibilities = exact | taxon_codes.get(taxa.get(name), set())
        if len(possibilities) != 1:
            unmatched.append({"source": name, "observed_2014": category,
                              "possible_roster_ids": sorted(possibilities)})
            continue
        sp, = possibilities
        r = roster[sp]
        eiv = float(r["indicator"]) if r["indicator"] else None
        # Any later match must be at the precise roster or source species name.
        later_names = sorted({name, r["species"]} & set(later))
        if len(later_names) > 1:
            raise ValueError(f"Multiple 2016 labels for {name}")
        records.append({"source_name": name, "roster_name": r["species"], "macro_id": sp,
                        "exact_roster_name": bool(exact), "group": "candidate" if r["candidate"] == "True" else "reference",
                        "eiv_moisture": eiv, "observed_2014": category,
                        "selected_daytime_label_2016": later_names[0] if later_names else None,
                        "shared_meadow_pairs_2016": later[later_names[0]] if later_names else None})

    if len({r["macro_id"] for r in records}) != len(records):
        raise ValueError("Two source labels map to one macro species; inspect before counting")
    wet = [r for r in records if r["eiv_moisture"] is not None and r["eiv_moisture"] > 7]
    comparable = [r for r in wet if r["observed_2014"] == "day_and_night" and r["shared_meadow_pairs_2016"]]
    counts = Counter(visits.values())
    return {
        "sources": {"appendix_a": APPENDIX, "original": "10.1016/j.baae.2024.04.008",
                    "knop_ED2_ED4": "10.1038/nature23288",
                    "later_paper": "10.1038/s41467-021-22011-8", "later_data": "10.5281/zenodo.4540407",
                    "macro": "results/all_species_forest/decline_traits/moisture_evidence.csv.gz",
                    "later_roster": "results/all_species_forest/wet_environment/giavi_diurnal.csv",
                    "roster_commit_prefix": GIT_BASE, "wcvp": "https://sftp.kew.org/pub/data-repositories/WCVP/wcvp.zip",
                    "wcvp_version": "v16 (2026-06-04)", "sha256": HASHES},
        "measurement": "2014 observations in eight Swiss meadows. Night 22:00-05:59; other hours day. "
                       "Source flags pooled over meadows, dates and flower visitors; no per-species count, effort, "
                       "conspecific pollen quantity or stigma deposition in Appendix A Table 2. "
                       "A missing visit is a non-detection. The 2016 crosswalk describes the selected daytime "
                       "plant labels and their shared meadow pairs only; correspondence does not link events or individuals.",
        "selection": "Preserve literal labels. Match exact roster name or uniquely resolved species-level WCVP "
                     "accepted ID, dropping ambiguous or unranked matches. No spelling correction or genus-to-species "
                     "assignment. Daytime survey species matched by exact source or roster name. Macro wet group EIV > 7.",
        "cirsium_knop_sampling_windows_by_year": {
            "methods": "Knop et al. ED2, eight sites in 2014 with afternoon and early-night sampling; ED4, seven "
                       "site pairs in 2015 with night sampling only. Counts are mean numbers per site for each "
                       "sampling regime, not hourly rates or a full-day time budget. The strict subset filters "
                       "putative pollinators by taxon; neither species-specific deposition nor pollen per visit was measured.",
            "counts_from_printed_means_and_within_year_ratios": focal_transects()},
        "counts_all_source_labels": dict(sorted(counts.items())),
        "day_also_observed_among_source_labels_seen_at_night":
            counts["day_and_night"] / (counts["day_and_night"] + counts["night_only"]),
        "exact_roster_name_after_ambiguity_check": group_counts([r for r in records if r["exact_roster_name"]]),
        "alias_inclusive_roster_group_counts": group_counts(records),
        "alias_inclusive_wet_counts": group_counts(wet),
        "roster_coverage": {g: {"all": sum(r["candidate"] == flag for r in roster.values()),
                                "wet": sum(r["candidate"] == flag and bool(r["indicator"])
                                           and float(r["indicator"]) > 7 for r in roster.values()),
                                "matched_missing_moisture": sum(r["group"] == g and r["eiv_moisture"] is None
                                                               for r in records)}
                            for g, flag in [("candidate", "True"), ("reference", "False")]},
        "wet_rows": wet, "wet_observed_both_2014_with_both_arms_in_2016": comparable,
        "matched_records": records, "unmatched_source_labels": unmatched,
    }


if __name__ == "__main__":
    print(json.dumps(analyze(*(Path(p) for p in sys.argv[1:])), indent=2, ensure_ascii=False))
