"""Read the two published PDFs, verifying the original bytes before digitising."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import re

import fitz
import numpy as np
from PIL import Image

SOURCES = {
    "appendixE.pdf": "0750306d92de677eaaae4f75896e1050d7e0f8bdf86514c06595d3c76d509aa7",
    "kuijper.pdf": "180611cac4097e4af21005ef377f8d03180262f9cb4f92f81c26e4372a029427",
}
# Right-facing order of the four labelled PDF treatments is dark, low, medium, high.
# Left-axis x coordinates and printed tick labels (top to bottom) were read visually.
CHARTS = {
    "daubenton_passes": (2, 72, [500, 400, 300, 200, 100]),
    "daubenton_buzzes": (3, 72, [100, 80, 60, 40, 20]),
    "daubenton_buzzes_with_pass_offset": (4, 65, [16, 14, 12, 10, 8, 6, 4]),
    "pygmaeus_passes": (5, 79, [1000, 800, 600, 400, 200]),
    "caddisfly_emergence": (6, 58, [6, 5, 4, 3, 2, 1]),
}


def verified_pdf(folder, name):
    path = folder / name
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCES[name]:
        raise ValueError(f"Different PDF version: {name}")
    return fitz.open(path)


def mathews_points(doc, figure, axis_x, labels):
    page = doc[figure + 12]  # Figure 2 on printed page 15
    if re.findall(r"\b(Control|Low|Medium|High)\b", page.get_text()) != [
        "Control", "Low", "Medium", "High"
    ]:
        raise ValueError("Unexpected treatment labels")
    images = page.get_images()
    if len(images) != 1:
        raise ValueError("Unexpected embedded figure count")
    raster = doc.extract_image(images[0][0])["image"]
    rgb = np.asarray(Image.open(io.BytesIO(raster)).convert("RGB"), dtype=int)
    black = rgb.max(axis=2) < 120
    ticks = np.flatnonzero(black[:, axis_x - 4:axis_x - 1].all(axis=1))
    slope, intercept = np.polyfit(ticks, np.log(labels), 1)
    fitted_y = (np.log(labels) - intercept) / slope
    if np.max(np.abs(fitted_y - ticks)) > 0.5:
        raise ValueError(f"Figure {figure}: axis mismatch")
    red = (rgb[:, :, 0] - rgb[:, :, 1] > 100) & (rgb[:, :, 1] < 150)
    # Vertical red uncertainty bars locate marker columns; their intervals
    # are not treated as intervals for a ratio across fitted endpoint models.
    xs = np.where(red[:, 80:].sum(axis=0) > 100)[0] + 80
    if len(xs) != 4:
        raise ValueError("Expected four independent plotted point positions")
    values = []
    for x in xs:
        dense = (rgb[:, x - 4:x + 5].max(axis=2) < 65).sum(axis=1) >= 8
        runs = np.split(np.flatnonzero(dense), np.flatnonzero(np.diff(np.flatnonzero(dense)) > 1) + 1)
        marker, = [run for run in runs if 7 <= len(run) <= 12]
        values.append(np.exp(slope * marker.mean() + intercept))
    return np.array(values)


def devon(doc):
    series = {name: mathews_points(doc, *spec) for name, spec in CHARTS.items()}
    out = []
    for i, light in enumerate(["dark", "low", "medium", "high"]):
        vals = {key: data[i] for key, data in series.items()}
        rr = {key: data[i] / data[0] for key, data in series.items()}
        out.append({
            "treatment": light, "lux_mean": [None, 12.3, 23.4, 45.1][i],
            **{key + "_fitted_plot": val for key, val in vals.items()},
            **{key + "_RR": val for key, val in rr.items()},
            "buzz_RR_over_caddisfly_RR": rr["daubenton_buzzes"] / rr["caddisfly_emergence"],
        })
    return out


def friesland(doc):
    page = doc[7]  # Table 2 and Figure 3, journal p.44
    table = page.get_text().split("Table 2.")[-1].split("Workumertrekvaart")[-1]
    capture = [float(s) for s in re.findall(r"(\d+\.\d+)\s*\(\d+\.\d+\)", table)]
    if len(capture) != 6:
        raise ValueError("Expected three insect means for each of two periods")
    # The figure is vector artwork. Filled bars on the y=0 baseline,
    # black/white for periods 1/2. Scale checked against ticks 0 to 60.
    base, top = 244.285, 66.067
    bars = []
    for draw in page.get_drawings():
        rect = draw["rect"]
        if (draw["fill"] is not None and len(draw["items"]) == 1
                and draw["items"][0][0] == "re" and 15 < rect.width < 16
                and abs(rect.y1 - base) < 0.05 and top + 1 < rect.y0 < base - 1):
            bars.append((rect.x0, 60 * rect.height / (base - top)))
    if len(bars) != 6:
        raise ValueError("Expected six bars in Figure 3")
    percents = np.array([height for _, height in sorted(bars)]).reshape(3, 2).T
    out = []
    for period, (insects, buzzes) in enumerate(zip(np.array(capture).reshape(2, 3), percents), 1):
        rec = {"period": period}
        for key, values in [("insect_catch", insects), ("buzz_percent_fig3", buzzes)]:
            rec.update(dict(zip([key + "_" + arm for arm in ["dark_before", "lit", "dark_after"]], values)))
            rec[key + "_RR_vs_bracketing_dark"] = values[1] / np.mean(values[[0, 2]])
            rec[key + "_RR_vs_before"] = values[1] / values[0]
            rec[key + "_RR_vs_after"] = values[1] / values[2]
        out.append(rec)
    return out


def write_rows(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: round(float(v), 6) if isinstance(v, (float, np.floating)) else v
                          for k, v in row.items()} for row in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf_dir", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for file, method, result in [("appendixE.pdf", devon, "devon_fitted_responses.csv"),
                                 ("kuijper.pdf", friesland, "friesland_period_responses.csv")]:
        with verified_pdf(args.pdf_dir, file) as pdf:
            write_rows(args.output_dir / result, method(pdf))
