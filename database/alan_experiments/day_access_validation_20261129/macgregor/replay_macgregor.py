"""Re-read fitted values in Macgregor et al. 2019 Fig. 4 with their original PDF."""
import argparse
import csv
import hashlib
import io
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

SOURCE = "e0f83cc2086f2f494f175b0d1eee8495cf9153dd62f9ca7f35338ff9e5f1ad1c"
# Fig. 4 maps y-axis ticks linearly. Choose a vertical run through short
# axis ticks rather than plot labels, and another through the three bar lines.
PANELS = [
    ("probability_any_seed", 209, (77, 533), [1, .75, .5, .25, 0], (215, 490)),
    ("seeds_per_unparasitized_seed_capsule", 184, (628, 1137), [100, 80, 60, 40, 20, 0], (650, 1090)),
    ("mg_per_unparasitized_seed_capsule", 167, (1234, 1743), [50, 40, 30, 20, 10, 0], (1280, 1660)),
]
# Four bar centers are on two side-by-side plots. All selected columns are
# inside error-bar caps but away from the vertical whisker and its center.
ARMS = [("full_night", "lit", 300), ("full_night", "unlit", 530),
        ("part_night", "lit", 880), ("part_night", "unlit", 1170)]


def y_positions(image, x, bounds, threshold):
    start, stop = bounds
    ys = np.flatnonzero(image[start:stop+1, x] < threshold) + start
    return np.array([run.mean() for run in np.split(ys, np.flatnonzero(np.diff(ys) > 1) + 1)])


def read_figure(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("Input is not the verified White Rose repository PDF")
    with fitz.open(pdf) as doc:
        page = doc[10]
        if "Fig. 4." not in page.get_text() or len(page.get_images()) != 1:
            raise ValueError("Unexpected figure position")
        xref, = [im[0] for im in page.get_images()]
        img = Image.open(io.BytesIO(doc.extract_image(xref)["image"])).convert("L")
        a = np.asarray(img)
    if a.shape != (1885, 1509):
        raise ValueError("Unexpected embedded image dimensions")
    predictions = []
    comparisons = []
    for name, axis_x, tick_span, labels, bar_span in PANELS:
        tick_y = y_positions(a, axis_x, tick_span, 75)
        if len(tick_y) != len(labels):
            raise ValueError(f"{name}: printed axis labels and tick counts differ")
        slope, intercept = np.polyfit(tick_y, labels, 1)
        if np.max(np.abs(tick_y - (np.array(labels) - intercept) / slope)) > .5:
            raise ValueError("Tick calibration exceeds half a source pixel")
        by_arm = {}
        for regime, arm, x in ARMS:
            ys = y_positions(a, x, bar_span, 28)
            if len(ys) != 3:
                raise ValueError(f"{regime}/{arm} lacks the two caps and bar top")
            hi, estimate, lo = slope * ys + intercept
            predictions.append(dict(endpoint=name, regime=regime, arm=arm, estimate=estimate,
                                    plotted_lower=lo, plotted_upper=hi))
            by_arm[regime, arm] = estimate
        for regime in ("full_night", "part_night"):
            lit, dark = (by_arm[regime, k] for k in ("lit", "unlit"))
            comparisons.append(dict(endpoint=name, regime=regime, fitted_lit=lit,
                                    fitted_dark=dark, difference=lit-dark, response_ratio=lit/dark))
    return predictions, comparisons


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: round(v, 6) if isinstance(v, (float, np.floating)) else v for k, v in r.items()})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input_pdf", type=Path)
    p.add_argument("output_dir", type=Path)
    args = p.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    predictions, comparisons = read_figure(args.input_pdf)
    save(args.output_dir / "macgregor_fig4_arm_predictions.csv", predictions)
    save(args.output_dir / "macgregor_fig4_contrasts.csv", comparisons)
