"""Post-screen directional check in blocks with all four observed shore/light cells."""
import pandas as pd
from scipy.stats import t
from compare import OUT, joint_data, site_data

data = joint_data(*site_data())[0].merge(pd.read_csv(OUT / "spline_holdouts.csv.gz")[["unit_id", "baseline"]],
                                         on="unit_id", validate="1:1")
data = data[(data.distance_m.le(300) | data.distance_m.ge(800)) & data.light.between(-1, 3)].copy()
data["near"] = data.distance_m.le(300)
data["brightening"] = data.light.ge(1)
data["residual"] = data.rate_difference - data.baseline
cells = data.groupby(["block", "near", "brightening"]).agg(
    sites=("unit_id", "size"), raw=("rate_difference", "mean"), adjusted=("residual", "mean"))
cells.to_csv(OUT / "shore_cells.csv")
complete = cells.unstack(["near", "brightening"]).dropna()
for outcome in ["raw", "adjusted"]:
    v = complete[outcome]
    contrast = v[True, True] - v[True, False] - v[False, True] + v[False, False]
    half = t.ppf(.975, len(contrast)-1) * contrast.sem()
    print(outcome, "sites", int(complete.sites.sum().sum()), "blocks", len(contrast),
          "negative", sum(contrast < 0), "mean", contrast.mean(),
          "interval", contrast.mean()-half, contrast.mean()+half)
