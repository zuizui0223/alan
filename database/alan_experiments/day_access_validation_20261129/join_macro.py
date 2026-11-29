"""Exact-name coverage of the focal experimental plants in the frozen ALAN macro tables."""
import csv
import gzip
import io
from pathlib import Path
import subprocess
import sys

NAMES = ("Pedicularis kansuensis", "Euphrasia regelii", "Centaurea jacea",
         "Cirsium oleraceum", "Silene latifolia")
SOURCES = {"72ee46c92794d4bb70069b043e0afd3f349c09d4": "screen",
           "c603e16c96f5ee90d06df05205836dba9d206198": "wet"}

def get_lookups():
    lookups = {}
    for blob, table in SOURCES.items():
        data = subprocess.check_output(
            ["git", "cat-file", "blob", blob], cwd=Path(__file__).resolve().parent)
        if table == "screen":
            data = gzip.decompress(data)
        values = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
        lookup = {}
        for r in values:
            for s in set([r["species"], r.get("accepted", "")]) & set(NAMES):
                if s in lookup:
                    raise ValueError(f"Ambiguous experimental taxon in {table}: {s}")
                lookup[s] = r
        lookups[table] = lookup
    return lookups

if __name__ == "__main__":
    tables = get_lookups()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["experimental_species", "screen_exact_match", "macro_id", "candidate",
                     "moisture_indicator", "in_wet_crosswalk"])
    for s in NAMES:
        screen = tables["screen"].get(s, {})
        wet = tables["wet"].get(s, {})
        if wet and (wet["sp"] != screen["sp"] or wet["candidate"] != screen["candidate"]):
            raise ValueError(f"Inconsistent indicator source for {s}")
        writer.writerow([s, bool(screen), screen.get("sp", ""), screen.get("candidate", ""),
                         screen.get("indicator", ""), bool(wet)])
