"""Descriptive equal-study synthesis of illuminated vs comparison web prey stocks."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("gomes_webs", type=Path)
parser.add_argument("willmott_workbook", type=Path)
args = parser.parse_args()
us = pd.read_csv(root.parent / "parkinson_independent/unit_values.csv")
fr = pd.read_csv(args.gomes_webs)
au = pd.read_excel(args.willmott_workbook)
rows = []
for study, unit, data, treatment, endpoint, lit, dark in [
    ("Parkinson2020", "mesocosm", us, "treatment", "P2020_prey_final", "ALAN", "no ALAN"),
    ("Gomes2020", "observed web, one bridge", fr, "Condition", "Prey", "Light", "No Light"),
]:
    arms = data.groupby(treatment)[endpoint].agg(["mean", "count", "std"])
    rows.append(dict(study=study, unit=unit, lit_mean=arms.loc[lit,"mean"], dark_mean=arms.loc[dark,"mean"],
                     lit_n=arms.loc[lit,"count"], dark_n=arms.loc[dark,"count"],
                     lit_sd=arms.loc[lit,"std"], dark_sd=arms.loc[dark,"std"]))
out = pd.DataFrame(rows)
out["RR"] = out.lit_mean / out.dark_mean
assert out[["lit_n","dark_n"]].values.tolist() == [[10,10],[26,27]]
out.to_csv(root/"web_prey_stock_studies.csv",index=False)
logs = np.log(out.RR)
mu = logs.mean()
# Equal weight per programme. Reference t interval describes dispersion of two
# observed programme estimates under an exchangeable normal log-effect model.
h = t.ppf(.975,len(logs)-1)*logs.sem()
print("stock",out.RR.tolist(),np.exp([mu,mu-h,mu+h]))
sizes=au[["Small Prey","Medium Prey","Large Prey"]]
assert sizes.notna().all().all()
trapped=sizes.sum(axis=1).groupby(au.Foraging).agg(["sum","count"])
assert trapped.loc["L"].tolist()==[82,25] and trapped.loc["D"].tolist()==[13,23]
print("Melbourne retained per web hour RR",(82/(25*2.5))/(13/(23*2.5)))
