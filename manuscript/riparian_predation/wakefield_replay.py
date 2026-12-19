"""Replay the four-site behavioural comparison in Wakefield et al. (2015)."""
from pathlib import Path
import argparse
import hashlib
import numpy as np
import pandas as pd
from scipy.stats import t

parser = argparse.ArgumentParser()
parser.add_argument("supplement", type=Path, help="rsos150291supp2.xlsx, PMC4555863.1")
args = parser.parse_args()
assert hashlib.sha256(args.supplement.read_bytes()).hexdigest() == "070afe59b46ea77a43c2a83ce034684f40d728950104346c1d1ae02868f314b1"
moths = pd.read_excel(args.supplement, sheet_name="Y1ResultsLunar")
eligible = moths.loc[moths.Use.eq("y")].dropna(subset=["Powerdives"])
assert eligible.Powerdives.isin([0, 1]).all()
assert eligible.groupby("Treatment").size().to_dict() == {1: 14, 2: 15, 3: 27, 4: 38}
trial = eligible.groupby(["Site", "Treatment"]).agg(
    n=("Powerdives", "size"), dives=("Powerdives", "sum"), date=("Date", "first"))
assert len(trial) == 16
assert eligible.groupby(["Site", "Treatment"]).Date.nunique().eq(1).all()
trial["dives"] = trial.dives.astype(int)
trial["proportion"] = trial.dives / trial.n
trial.to_csv(Path(__file__).with_name("wakefield_sites.csv"), lineterminator="\n")
site = trial.proportion.unstack()
# Treatment 4 and 2 both play bat calls. Treatments 3 and 1 omit playback.
difference = site[4] - site[2]
half_width = t.ppf(.975, len(difference)-1) * difference.sem()
print("Mean paired difference, site t interval, percentage points:",
      np.round(100*np.array([difference.mean(), difference.mean()-half_width,
                            difference.mean()+half_width]), 2))
print("Site differences:", (difference*100).round(2).to_dict())
