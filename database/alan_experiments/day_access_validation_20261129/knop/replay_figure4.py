"""Digitise the four arms of each panel in Knop et al. (2017), Figure 4."""
import argparse
import csv
import hashlib
from pathlib import Path

import fitz
import numpy as np


SOURCE_SHA256 = "884b477906bef0beb718371c31a522b59503cec87cc1fa15e04192cf0e228f6c"
ARMS = (("excluded", "dark"), ("excluded", "lit"), ("open", "dark"), ("open", "lit"))
# Zero coordinates and x positions read against the labels on Figure 4.
PANELS = (("developed_fruits_per_head", 343.124, 667.448, 140),
          ("developed_fruit_percent", 470.313, 667.528, 100))


def read_panel(page, metric, axis_x, baseline, top_tick):
    drawing = page.get_drawings()
    ticks = set()
    bars = []
    for shape in drawing:
        for item in shape["items"]:
            if item[0] != "l":
                continue
            a, b = item[1:3]
            if abs(a.x - axis_x) < .01 and a.y == b.y and 2.45 < a.x - b.x < 2.55:
                ticks.add(a.y)
        rect = shape["rect"]
        if (len(shape["items"]) == 1 and shape["items"][0][0] == "re"
                and shape["fill"] is not None and abs(rect.y1 - baseline) < .02
                and 14.8 < rect.width < 15.2 and axis_x < rect.x0 < axis_x + 80):
            bars.append((rect.x0, rect.height, shape["fill"]))
    ticks = sorted(ticks, reverse=True)
    data_ticks = np.arange(0, top_tick + 1, 20)
    # Check axis labels directly in the PDF text in addition to counting tick marks.
    labels = sorted((y, int(s)) for x, y, _, _, s, *_ in page.get_text("words")
                    if axis_x - 17 < x < axis_x and ticks[-1] - 6 < y < baseline
                    and s.isdigit())
    if [n for _, n in labels] != list(reversed(data_ticks)) or len(ticks) != len(data_ticks):
        raise ValueError(f"Unexpected ticks in {metric}")
    if abs(ticks[0] - baseline) > .02 or len(bars) != 4:
        raise ValueError(f"Unexpected baseline or bars in {metric}")
    pixel_height = ticks[0] - np.array(ticks)
    slope = np.dot(pixel_height, data_ticks) / np.dot(pixel_height, pixel_height)
    if abs(slope * pixel_height - data_ticks).max() > 1:
        raise ValueError("Axis calibration drift")
    rows = []
    for (access, light), (_, height, fill) in zip(ARMS, sorted(bars)):
        white = min(fill) > .99
        if (light == "lit") != white:
            raise ValueError("Bar fill does not match original legend")
        rows.append(dict(outcome=metric, access=access, illumination=light,
                         mean=float(slope * height),
                         mean_local_tick=float(np.interp(height, pixel_height, data_ticks))))
    return rows


def calculate(arms):
    output = []
    for metric, *_ in PANELS:
        for method in ("mean", "mean_local_tick"):
            d = {(r["access"], r["illumination"]): r[method] for r in arms if r["outcome"] == metric}
            dark_gain = d["open", "dark"] - d["excluded", "dark"]
            lit_gain = d["open", "lit"] - d["excluded", "lit"]
            output.append(dict(outcome=metric, calibration=method,
                               open_lit_over_dark=d["open", "lit"]/d["open", "dark"],
                               excluded_lit_minus_dark=d["excluded", "lit"]-d["excluded", "dark"],
                               open_lit_minus_dark=d["open", "lit"]-d["open", "dark"],
                               dark_open_minus_excluded=dark_gain, lit_open_minus_excluded=lit_gain,
                               access_by_light_additive=lit_gain-dark_gain,
                               lit_over_dark_access_gain=lit_gain/dark_gain))
    return output


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: round(v, 5) if isinstance(v, float) else v
                          for k, v in row.items()} for row in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_pdf", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    if hashlib.sha256(args.source_pdf.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected the archived reproduction of the original article")
    with fitz.open(args.source_pdf) as doc:
        page = doc[173]
        if "Effects of artificial lighting on fruit set" not in page.get_text():
            raise ValueError("Could not identify Figure 4")
        all_arms = [row for panel in PANELS for row in read_panel(page, *panel)]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    save(args.output_dir / "figure4_arms.csv", all_arms)
    save(args.output_dir / "figure4_contrasts.csv", calculate(all_arms))
