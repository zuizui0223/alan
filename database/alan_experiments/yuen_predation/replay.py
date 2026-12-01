"""Replay the Hong Kong single-programme contrasts from the published supplement."""
from pathlib import Path
from collections import defaultdict
from statistics import mean, stdev
import csv
import hashlib
import itertools
import math
import sys
import openpyxl

p = Path(sys.argv[1])
assert hashlib.md5(p.read_bytes()).hexdigest() == "ec10488afe0488651506e4a7b0317b12"
sheet = openpyxl.load_workbook(p, data_only=True).active
head, *rows = list(sheet.values)
blocks = defaultdict(dict)
for row in rows:
    r = dict(zip(head, row))
    key = (r["Painted"], r["Lit"])
    assert key not in blocks[r["Site"]]
    blocks[r["Site"]][key] = r
out = []
for denom, scale in [("Attracted", 100), ("Hours", 1)]:
    for endpoint in ["Number of predation events", "Interception"]:
        paired = []
        for site, arms in blocks.items():
            diffs = []
            for paint in ["Y", "N"]:
                if all((paint, a) in arms for a in ["Y", "N"]):
                    lit, dark = (arms[paint,a] for a in ["Y","N"])
                    diffs.append(scale*(lit[endpoint]/lit[denom]-dark[endpoint]/dark[denom]))
            paired.append(mean(diffs))
        assert len(paired)==6
        d = mean(paired)
        h = 2.570581835636305*stdev(paired)/math.sqrt(len(paired))
        out.append([endpoint,denom,len(paired),d,d-h,d+h,*paired])
with Path(__file__).with_name("site_contrasts.csv").open("w",newline="",encoding="utf8") as f:
    w=csv.writer(f)
    w.writerow(["numerator","denominator","sites","lit_minus_dark","approx_low","approx_high",*blocks.keys()])
    w.writerows(out)
