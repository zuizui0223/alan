"""Reconstruct prey identity and exposure in the Melbourne empty-web experiment."""
from pathlib import Path
import argparse
import hashlib
import re

import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument("workbook", type=Path, help="juvcap.xlsx from figshare 6662462.v1")
args = parser.parse_args()
assert hashlib.md5(args.workbook.read_bytes()).hexdigest() == "3ac3603ef6cf9c61fbd099056ef2cb92"
webs = pd.read_excel(args.workbook)
categories = {
    "small Diptera": "diptera", "Mosquito": "diptera", "mosquito": "diptera",
    "mosquitoes": "diptera", "alate ant": "other_insects", "alate termite": "other_insects",
    "small Coleoptera": "other_insects", "large beetle": "other_insects",
    "small Arachnid (Acari?)": "arachnid",
}
size_counts = webs[["Small Prey", "Medium Prey", "Large Prey"]]
assert size_counts.notna().all().all()
webs["all_prey"] = size_counts.sum(axis=1)
for group in set(categories.values()):
    webs[group] = 0
for index, label in webs.Types.dropna().items():
    for part in label.split(", "):
        n, taxon = re.fullmatch(r"(\d+) (.+)", part).groups()
        webs.loc[index, categories[taxon]] += int(n)
webs["insects"] = webs.diptera + webs.other_insects
assert (webs.insects + webs.arachnid).equals(webs.all_prey)
summary = webs.groupby(["Date", "Foraging"]).agg(
    webs=("ID", "size"), all_prey=("all_prey", "sum"), insects=("insects", "sum"),
    diptera=("diptera", "sum"), other_insects=("other_insects", "sum"), arachnid=("arachnid", "sum"))
summary["web_hours"] = 2.5 * summary.webs
summary.to_csv(Path(__file__).with_name("melbourne_night_counts.csv"),lineterminator="\n")
total = summary.groupby("Foraging").sum()
for endpoint in ["all_prey", "insects", "diptera"]:
    rates = total[endpoint] / total.web_hours
    print(endpoint, total[endpoint].to_dict(), rates.L / rates.D)
