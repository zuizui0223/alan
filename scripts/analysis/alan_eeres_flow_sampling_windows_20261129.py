"""Recompute upstream drift/benthos contrasts and check the archived velocity series.

Usage: python alan_eeres_flow_sampling_windows_20261129.py DISCONNECTED_alldata.xlsx
Dependencies: openpyxl and the Python standard library. Writes JSON to stdout.
"""
import hashlib
import json
import math
from collections import defaultdict
from datetime import datetime
from itertools import combinations
from pathlib import Path
from statistics import fmean, stdev
import sys

from openpyxl import load_workbook


DIGEST = "496dcfa07436619084dc677317525dc674775e9965a0fdfb482cfa1cb4d8977f"
HEADERS = tuple(f"ht{i}" for i in range(1, 7))
ARMS = ("CT", "L", "F", "L+F")
WEEKS = ("T1", "T2", "T3", "T4")
T95_DF5 = 2.570581835636305


def sample_cells(sheet, endpoint):
    """Reduce each sample to abundance and observed richness, retaining the paired design."""
    rows = sheet.values
    fields = next(rows)
    first_taxon = 8 if endpoint == "drift" else 6
    cells = defaultdict(list)
    dates = {}
    for row in rows:
        meta = dict(zip(fields[:first_taxon], row[:first_taxon]))
        if endpoint == "drift":
            arm = meta["treatment_up"]
            window = meta["time"]
            date = datetime.strptime(meta["date"], "%d/%m/%Y").date().isoformat()
            if dates.setdefault(window, date) != date:
                raise ValueError(f"Conflicting sample dates in {window}")
        else:
            if meta["section"] != "up":
                continue
            arm = meta["treatment"].removesuffix("_up")
            window = "terminal"
        counts = row[first_taxon:]
        if any(type(x) is not int or x < 0 for x in counts):
            raise ValueError(f"Invalid count in {endpoint}: {meta['ID']}")
        cells[window, meta["HT"], arm].append((sum(counts), sum(x > 0 for x in counts)))

    windows = WEEKS if endpoint == "drift" else ("terminal",)
    reduced = {}
    for window in windows:
        for header in HEADERS:
            for arm in ARMS:
                values = cells[window, header, arm]
                expected = (3 if arm == "CT" else 1) * (1 if endpoint == "drift" else 2)
                if len(values) != expected:
                    raise ValueError((window, header, arm, len(values), expected))
                reduced[window, header, arm] = tuple(fmean(x) for x in zip(*values))
    return reduced, dates


def compare(matrix, selected):
    """Ratio of arm means; keep all eight arm observations paired within each header."""
    d_ct, d_l, d_f, d_lf, b_ct, b_l, b_f, b_lf = (
        fmean(column[i] for i in selected) for column in matrix
    )
    drift_normal, drift_treated = d_l / d_ct, d_lf / d_f
    benthos_normal, benthos_treated = b_l / b_ct, b_lf / b_f
    normal = drift_normal / benthos_normal
    treated = drift_treated / benthos_treated
    return {
        "drift_light_rr_by_flow": [drift_normal, drift_treated],
        "terminal_benthos_light_rr_by_flow": [benthos_normal, benthos_treated],
        "drift_over_benthos_rr_by_flow": [normal, treated],
        "interaction_rr": treated / normal,
    }


def estimate(matrix):
    selected = range(len(HEADERS))
    result = compare(matrix, selected)
    # Log interaction = +log D_CT -log D_L -log D_F +log D_LF
    #                   -log B_CT +log B_L +log B_F -log B_LF.
    signs = (1, -1, -1, 1, -1, 1, 1, -1)
    means = [fmean(column) for column in matrix]
    scores = [sum(s * column[i] / m for s, column, m in zip(signs, matrix, means))
              for i in selected]
    se = stdev(scores) / math.sqrt(len(HEADERS))
    rr = result["interaction_rr"]
    result["se_log_header_delta"] = se
    result["nominal_t5_95"] = [rr * math.exp(k * T95_DF5 * se) for k in (-1, 1)]
    omitted = [compare(matrix, kept)["interaction_rr"] for kept in combinations(selected, 5)]
    result["omit_one_header_range"] = [min(omitted), max(omitted)]
    return result


def hydraulic_summary(sheet):
    by_arm = defaultdict(list)
    rows = sheet.values
    fields = next(rows)
    for row in rows:
        r = dict(zip(fields, row))
        if r["section"] == "up" and r["phase"] == "Treatment":
            by_arm[r["treatment"]].append(r)
    out = {}
    for arm in ("CT_up", "L", "F", "L+F"):
        records = by_arm[arm]
        velocity = [r["vel"] for r in records]
        depth = [r["depth"] for r in records]
        out[arm] = {
            "n": len(records), "n_zero_velocity": velocity.count(0),
            "velocity_m_s_mean": fmean(velocity),
            "velocity_m_s_range": [min(velocity), max(velocity)],
            "depth_cm_range": [min(depth), max(depth)],
            "hydraulic_dates": sorted({r["date_hydro"].date().isoformat() for r in records}),
        }
    return out


def analyze(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Workbook checksum differs from Dryad version 400512")
    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        drift, dates = sample_cells(workbook["drift"], "drift")
        benthos, _ = sample_cells(workbook["benthos"], "benthos")
        hydraulics = hydraulic_summary(workbook["background_data"])
    finally:
        workbook.close()
    estimates = {}
    for name, weeks in [("all", WEEKS)] + [(week, (week,)) for week in WEEKS]:
        estimates[name] = {}
        for index, metric in enumerate(("abundance", "sample_taxon_richness")):
            matrix = [[fmean(drift[w, h, a][index] for w in weeks) for h in HEADERS]
                      for a in ARMS]
            matrix.extend([[benthos["terminal", h, a][index] for h in HEADERS] for a in ARMS])
            estimates[name][metric] = estimate(matrix)
    return {
        "doi": "10.5061/dryad.rfj6q57k5", "dryad_version": 400512,
        "source_sha256": DIGEST, "drift_date_labels": dates,
        "benthos_collection": "day 22 (2021-08-23); terminal samples shared by all windows",
        "flow_order": ["normal assigned", "flow alteration assigned"],
        "design": "Six header tanks; within each header average upstream samples within each arm. Compare ratios of equally weighted header means. Weekly outputs overlap through shared terminal benthos.",
        "interval": "Exploratory delta method with joint header-level covariance and t(5); nominal, without multiplicity adjustment.",
        "hydraulics_upstream_during_treatment": hydraulics, "estimates": estimates,
    }


if __name__ == "__main__":
    print(json.dumps(analyze(Path(sys.argv[1])), ensure_ascii=False, indent=2))
