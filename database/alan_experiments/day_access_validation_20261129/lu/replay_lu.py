"""Recover estimable within-dark access contrasts from all pairwise EMM contrasts in Lu S2."""
import argparse
import csv
from decimal import Decimal
import hashlib
from itertools import combinations
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
from scipy.stats import t


HASH = "c9cc7ea119c6a99bcfee2b6956c76988c73cf776f20944f5570d00101c3e3abe"
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
ARMS = ["Open", "Diurnal", "Nocturnal", "Bagged"]
# These weights operate on the four access means in ARMS order.
CONTRASTS = {
    "open_minus_bagged": [1, 0, 0, -1],
    "day_added_to_night": [1, 0, -1, 0],
    "day_added_to_bagged": [0, 1, 0, -1],
    "night_added_to_day": [1, -1, 0, 0],
    "night_added_to_bagged": [0, 0, 1, -1],
    "day_access_average_gain": [.5, .5, -.5, -.5],
    "night_access_average_gain": [.5, -.5, .5, -.5],
    "day_by_night_access_interaction": [1, -1, -1, 1],
    "day_gain_minus_night_gain": [0, 1, -1, 0],
}


def load_source(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Publisher supplement bytes have changed")
    with zipfile.ZipFile(path) as archive:
        root = ET.fromstring(archive.read("word/document.xml"))
    body = root.find("w:body", NS)
    tables = {}
    label = None
    for node in body:
        if node.tag.endswith("}p"):
            content = "".join(node.itertext()).lstrip()
            for name in ["S2", "S3", "S4a", "S4b"]:
                if content.startswith(f"Table {name}"):
                    label = name
        elif node.tag.endswith("}tbl") and label is not None:
            rows = [["".join(c.itertext()).strip() for c in row.findall("w:tc", NS)]
                    for row in node.findall("w:tr", NS)]
            records = []
            for cells in rows[1:]:
                r = dict(zip(rows[0], cells, strict=True))
                if "Species" in r:
                    if r["Species"]:
                        species = r["Species"]
                    if r["Response"]:
                        response = r["Response"]
                    r["Species"], r["Response"] = species, response
                records.append(r)
            tables[label] = records
            label = None
    if {k: len(v) for k, v in tables.items()} != {"S2": 18, "S3": 5, "S4a": 12, "S4b": 12}:
        raise ValueError("Missing rows")
    return tables


def rounding_half_width(s):
    return float(Decimal(1).scaleb(Decimal(s).as_tuple().exponent) / 2)


def contrasts_by_species(rows):
    for species in ["P. kansuensis", "E. regelii"]:
        seed = [r for r in rows if r["Species"] == species and r["Response"] == "Seed set"]
        pair = {tuple(r["Contrast"].split(" - ")): r for r in seed}
        if set(pair) != set(combinations(ARMS, 2)):
            raise ValueError("All six pairwise SEs are required")
        means = {a: float(pair[a, "Bagged"]["Estimate"]) for a in ARMS[:3]}
        means["Bagged"] = 0.0  # reference origin only. No biological zero imposed.
        for (a, b), r in pair.items():
            if abs(means[a] - means[b] - float(r["Estimate"])) > .000051:
                raise ValueError("Pairwise effects inconsistent")
        variance = np.zeros((4, 4))
        for (a, b), r in pair.items():
            i, j = ARMS.index(a), ARMS.index(b)
            variance[i, j] = variance[j, i] = float(r["SE"])**2
        # A Gram matrix for three independent contrasts relative to Bagged.
        cov = (variance[:3, 3, None] + variance[3, None, :3] - variance[:3, :3]) / 2
        if np.min(np.linalg.eigvalsh(cov)) < -1e-12:
            raise ValueError("Implied contrast covariance is not PSD")
        for name, coefficients in CONTRASTS.items():
            c = np.array(coefficients)
            effect = sum(k * means[a] for a, k in zip(ARMS, c))
            var = float(c[:3] @ cov @ c[:3])
            var_identity = 0.
            vlo, vhi = 0., 0.
            for (a, b), r in pair.items():
                mult = -c[ARMS.index(a)] * c[ARMS.index(b)]
                se = float(r["SE"])
                half = rounding_half_width(r["SE"])
                var_identity += mult * se**2
                choices = [mult * (se - half)**2, mult * (se + half)**2]
                vlo += min(choices)
                vhi += max(choices)
            if not np.isclose(var, var_identity, rtol=1e-10, atol=1e-12):
                raise ValueError("Second covariance computation disagrees")
            se = np.sqrt(var)
            yield dict(species=species, outcome="arcsine_sqrt_seed_set", contrast=name,
                       estimate=effect, model_se=se, se_min_from_rounding=np.sqrt(max(vlo, 0)),
                       se_max_from_rounding=np.sqrt(vhi),
                       normal_low=effect-1.96*se, normal_high=effect+1.96*se,
                       t4_sensitivity_low=effect-t.ppf(.975, 4)*se,
                       t4_sensitivity_high=effect+t.ppf(.975, 4)*se)


def between_species(contrasts):
    lookup = {(row["species"], row["contrast"]): row for row in contrasts}
    for name in ["day_access_average_gain", "night_access_average_gain",
                 "day_gain_minus_night_gain", "day_by_night_access_interaction"]:
        p = lookup["P. kansuensis", name]
        e = lookup["E. regelii", name]
        estimate = p["estimate"] - e["estimate"]
        # Using the upper ends of the digit-rounding ranges preserves the outer envelope.
        se_max = p["se_max_from_rounding"] + e["se_max_from_rounding"]
        yield dict(contrast=name, pedicularis_minus_euphrasia=estimate,
                   max_se_including_rounding=se_max,
                   normal_outer_low=estimate-1.96*se_max, normal_outer_high=estimate+1.96*se_max,
                   t4_outer_low=estimate-t.ppf(.975, 4)*se_max,
                   t4_outer_high=estimate+t.ppf(.975, 4)*se_max)


def light_sensitivity(rows):
    for species in ["P. kansuensis", "E. regelii"]:
        for endpoint in ["Pollen number", "Seed set"]:
            group = [r for r in rows if r["Species"] == species and r["Response"] == endpoint]
            if len(group) != 3 or {r["Contrast"] for r in group} != {"Unlit - Lit"}:
                raise ValueError("Unexpected S4b access cells")
            arms = {r["Pollination treatment"]: r for r in group}
            night, op = arms["Nocturnal"], arms["Open"]
            est = float(night["Estimate"]) - float(op["Estimate"])
            a, b = float(night["SE"]), float(op["SE"])
            se_max, se_min = a + b, abs(a-b)
            yield dict(species=species, outcome=endpoint,
                       open_lit_minus_dark=-float(op["Estimate"]),
                       night_lit_minus_dark=-float(night["Estimate"]),
                       open_minus_night_light_response=est,
                       possible_se_min=se_min, possible_se_max=se_max,
                       outer_t4_sensitivity_low=est-t.ppf(.975, 4)*se_max,
                       outer_t4_sensitivity_high=est+t.ppf(.975, 4)*se_max,
                       rho_threshold_for_t4_individual_exclusion=(
                           a*a + b*b - (est/t.ppf(.975, 4))**2)/(2*a*b))


def write(path, rows):
    rows = list(rows)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.8g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("docx", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    tables = load_source(args.docx)
    visits = tables["S3"]
    if [r["Order"] for r in visits] != ["Total", "Diptera", "Lepidoptera", "Coleoptera", "Others"]:
        raise ValueError("Unexpected nocturnal visitation rows")
    write(args.output / "nocturnal_visitation_source_S3.csv", visits)
    omnibus = [r for r in tables["S4a"] if r["Effect"] == "Light × Pollination"]
    if len(omnibus) != 4:
        raise ValueError("Unexpected number of omnibus tests")
    write(args.output / "light_by_access_omnibus_source_S4a.csv", omnibus)
    dark = list(contrasts_by_species(tables["S2"]))
    write(args.output / "dark_access_contrasts.csv", dark)
    write(args.output / "dark_species_differences.csv", between_species(dark))
    write(args.output / "day_access_light_sensitivity.csv", light_sensitivity(tables["S4b"]))
