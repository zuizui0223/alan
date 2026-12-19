"""Digitize the two main panels of Egri et al. Fig. 4; never treat switches as sites."""
from pathlib import Path
import hashlib
import sys
import pymupdf
import numpy as np
import pandas as pd

pdf = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(pdf).hexdigest() == "a1d563fb11b26f2388c32ebd557a9c9820ec55993b845856a764efe1770faefb"
paths = pymupdf.open(stream=pdf)[5].get_drawings()
rows = []
# Axis tick positions and blackout rectangles read directly from the vector artwork.
for river, trace, shades, dx12, dy, step, zero in [
    ("Ipoly", 7, [4,5,6], 198.10-127.91, 160.39-139.13, 200, 160.39),
    ("Raba", 69, [3,1,2], 202.82-140.40, 304.09-282.88, 500, 304.09)]:
    items = paths[trace]["items"]
    assert all(item[0] in ("l","c") for item in items) and paths[trace]["dashes"] == "[] 0"
    points = [np.array(items[0][1])]
    for kind, *vertices in items:
        v = np.asarray(vertices)
        if kind == "l":
            points.append(v[-1])
        else:
            for t in np.linspace(0,1,33)[1:]:
                points.append((1-t)**3*v[0]+3*t*(1-t)**2*v[1]+3*t**2*(1-t)*v[2]+t**3*v[3])
    points = np.asarray(points)
    assert np.all(np.diff(points[:,0]) >= 0)
    for i, shade in enumerate(shades, 1):
        rect = paths[shade]["rect"]
        width = 2 * dx12 / 12
        assert rect.width >= width and rect.x0-width >= points[0,0]
        def mean_count(left,right):
            x = np.r_[left,points[(points[:,0]>left)&(points[:,0]<right),0],right]
            counts = np.maximum(0, (zero-np.interp(x,points[:,0],points[:,1]))*step/dy)
            return np.sum((counts[1:]+counts[:-1])*0.5*np.diff(x))/(right-left)
        before = mean_count(rect.x0-width,rect.x0)
        after = mean_count(rect.x0,rect.x0+width)
        rows.append(dict(river=river,switch_off=i,lit_2min_before=before,
                         off_2min_after=after,difference=after-before))
out = pd.DataFrame(rows)
out.to_csv(Path(__file__).with_name("beacon_switch.csv"),index=False)
print(out.round(1).to_string(index=False))
