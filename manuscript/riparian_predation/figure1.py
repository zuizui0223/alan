"""Build Figure 1 from archived study summaries and matched video-site contrasts."""
from pathlib import Path
from statistics import NormalDist
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
source = out.parents[1]/"database/alan_experiments/yuen_predation"
stock = pd.read_csv(source/"web_prey_stock_studies.csv").set_index("study")
video = pd.read_csv(source/"site_contrasts.csv")
rows = []
for name, unit, lit, dark in [
    ("Melbourne", "retained per web-hour", 82/62.5, 13/57.5),
    ("Michigan", "prey per experimental unit", stock.loc["Parkinson2020","lit_mean"], stock.loc["Parkinson2020","dark_mean"]),
    ("Loire", "prey per web on one bridge", stock.loc["Gomes2020","lit_mean"], stock.loc["Gomes2020","dark_mean"]),
]:
    rows.append({"location":name,"endpoint":unit,"lit_mean":lit,"dark_mean":dark,"ratio":lit/dark})
table=pd.DataFrame(rows)
# The Michigan experiment archived one observation per mesocosm at final census.
# Web counts within a single bridge or shared site/night do not provide
# independent installations for equivalent treatment-level intervals.
units = pd.read_csv(source.parent / "parkinson_independent/unit_values.csv")
assert units.mesocosm_id.is_unique and len(units) == 20
arms = units.groupby("treatment").P2020_prey_final.agg(["mean", "std", "count"])
assert arms["count"].to_dict() == {"ALAN": 10, "no ALAN": 10}
ratio = arms.loc["ALAN", "mean"] / arms.loc["no ALAN", "mean"]
assert np.isclose(ratio, table.loc[table.location.eq("Michigan"), "ratio"].item())
variance = (arms["std"].pow(2) / (arms["count"] * arms["mean"].pow(2))).sum()
archived = pd.read_csv(source.parent / "parkinson_independent/effects_reextracted.csv").set_index("effect_id")
assert np.isclose(variance, archived.loc["P2020_prey_final", "sampling_variance"])
half_width = NormalDist().inv_cdf(.975) * np.sqrt(variance)
lower, upper = ratio * np.exp([-half_width, half_width])
table["low95"] = np.nan
table["high95"] = np.nan
table.loc[table.location.eq("Michigan"), ["low95", "high95"]] = [lower, upper]
table.to_csv(out/"figure1_ratios.csv",index=False)
fig,axs=plt.subplots(1,3,figsize=(11,3.5),layout="constrained",gridspec_kw={"width_ratios":[1.5,1,1]})
ax=axs[0]
for y, row in enumerate(table.itertuples()):
    if np.isfinite(row.low95):
        ax.hlines(y,row.low95,row.high95,color="#246057",lw=2)
        ax.vlines([row.low95,row.high95],y-.05,y+.05,color="#246057",lw=1)
    ax.scatter(row.ratio,y,color="#246057",s=38)
    ax.text(row.ratio,y+.14,f"{row.ratio:.2f}",ha="center",fontsize=9)
ax.set_yticks(range(3),["Melbourne\nempty web / hour","Michigan\nprey / mesocosm","Loire bridge\nprey / web"])
ax.set(xlim=(.6,7.1),ylim=(2.6,-.6),xlabel="Lit / comparison mean",title="a   Retention and standing prey")
ax.axvline(1,ls=":",lw=1,color="gray")
for axis,denom,title,xlabel in zip(axs[1:],["Attracted","Hours"],["b   Per 100 approaches","c   Per web-hour"],["Difference in feeding events\nper 100 approaches","Difference in feeding events\nper web-hour"]):
    row=video.loc[video.numerator.eq("Number of predation events")&video.denominator.eq(denom)].iloc[0]
    values=row.iloc[6:].astype(float).to_numpy()
    assert len(values)==6 and np.isclose(values.mean(),row.lit_minus_dark)
    axis.scatter(values,np.arange(6),color="#677681",s=27)
    axis.hlines(7,row.approx_low,row.approx_high,color="#a54b28",lw=2)
    axis.scatter(row.lit_minus_dark,7,marker="D",color="#a54b28",s=33)
    axis.axvline(0,ls=":",lw=1,color="gray")
    axis.set(ylim=(8,-1),xlabel=xlabel,title=title)
    axis.set_yticks([2.5,7],["Sites","Mean"] if denom=="Attracted" else ["",""])
for axis in axs:
    axis.spines[["top","right","left"]].set_visible(False)
    axis.tick_params(axis="y",length=0)
fig.savefig(out/"figure1.png",dpi=200,bbox_inches="tight")
fig.savefig(out/"figure1.pdf",bbox_inches="tight")
