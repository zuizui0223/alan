"""Rebuild JVS main figures from the saved analytical tables and GBIF survey panel."""
from pathlib import Path
import sys
import duckdb
import shapefile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import statsmodels.api as sm

out = Path(__file__).resolve().parent
repo = out.parents[1]
cache = Path(sys.argv[1])
result = repo / "results/all_species_forest"
teal, clay, grey = "#08695f", "#a44624", "#66717a"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlelocation": "left", "pdf.fonttype": 42, "font.family":"DejaVu Sans"})
def save(fig, stem):
    fig.savefig(out / (stem+".pdf"), bbox_inches="tight")
    fig.savefig(out / (stem+".png"), dpi=200, bbox_inches="tight")
    plt.close(fig)

with duckdb.connect(str(cache / "annual.duckdb"), read_only=True) as db:
    xy = db.sql("""SELECT DISTINCT unit_id, longitude, latitude FROM geo SEMI JOIN
        (SELECT site FROM year_surveys GROUP BY site HAVING count(DISTINCT y)>=5
        AND max(y)-min(y)>=20) USING(site) ORDER BY unit_id""").df()
assert len(xy)==xy.unit_id.nunique()==5360
fig, ax = plt.subplots(figsize=(8,4.1),layout="constrained")
lines=[]
for poly in shapefile.Reader(str(cache/"countries.zip")).shapes():
    edges=list(poly.parts)+[len(poly.points)]
    lines.extend(poly.points[a:b] for a,b in zip(edges,edges[1:]))
ax.add_collection(LineCollection(lines,colors="#c2c8c6",linewidths=.35))
ax.scatter(xy.longitude,xy.latitude,s=4,alpha=.43,c=teal,linewidths=0,rasterized=True)
ax.set(xlim=(-180,180),ylim=(-65,85),xlabel="Longitude (°)",ylabel="Latitude (°)")
ax.set_aspect("equal")
save(fig,"fig1_sampling")

traits=pd.read_csv(result/"decline_traits/traits.csv").query("trait=='MOIST'").set_index("comparison")
env=pd.read_csv(result/"wet_environment/environment.csv").query("model=='environment' and term=='candidate'").iloc[0]
dist=pd.read_csv(result/"decline_traits/moisture_distribution.csv")
fig,(a,b)=plt.subplots(1,2,figsize=(9.7,3.45),layout="constrained",gridspec_kw={"width_ratios":[1,1.18]})
x=np.arange(len(dist))
for off,col,key,label in [(-.19,teal,"candidate_percent","Candidates"),(.19,"#aeb8be","reference_percent","Matched references")]:
    a.bar(x+off,dist[key],.36,color=col,label=label)
a.set_xticks(x,["≤3",">3–5",">5–7",">7–9",">9"])
a.set(xlabel="Moisture indicator class",ylabel="Species (%)",title="a   Habitat affinities")
a.legend(frameon=False,fontsize=8)
labels=["All matched references","Environment-adjusted","Other declining species"]
vals=[traits.loc["all","difference"],env.estimate,traits.loc["other_declines","difference"]]
b.axvline(0,color=grey,linewidth=.8)
for j,v in enumerate(vals):
    y=2-j
    if j==1:b.hlines(y,env.low,env.high,color=teal,linewidth=2)
    b.scatter(v,y,color=teal if j==1 else clay,s=47,zorder=3)
    b.text(v,y+.16,f"{v:+.2f}",ha="center",fontsize=9)
b.set_yticks([2,1,0],labels)
b.set(xlim=(-.07,1.03),ylim=(-.45,2.50),xlabel="Candidate − reference (indicator units)",title="b   Dependence on the reference group")
save(fig,"fig2_moisture")

uk=pd.read_csv(repo/"docs/ALAN_NPMS_INVENTORY_RECORDED_COVER.csv")
wet=uk[uk.habitat.isin(["Freshwater","Marsh and fen","Bog and wet heath"])].dropna(subset=["relative_change_pp"])
bright=wet.light_direction.eq("increase")
model=sm.OLS(wet.relative_change_pp,sm.add_constant(wet.delta_dn)).fit(cov_type="cluster",cov_kwds={"groups":wet.groupby(["center_row","center_col"]).ngroup()},use_t=True)
interval = model.conf_int().loc["delta_dn"]
clusters = wet[["center_row", "center_col"]].drop_duplicates()
assert len(wet) == 37 and len(clusters) == 31 and bright.sum() == 6
assert (wet.loc[bright, "relative_change_pp"] < 0).sum() == 5
assert np.isclose(model.params.delta_dn, -.00940875)
slope_label = (f"Slope per DN: {model.params.delta_dn:.3f} "
               f"(95% CI {interval.iloc[0]:.2f} to {interval.iloc[1]:+.2f})").replace("-", "−")

fig,(a,b)=plt.subplots(1,2,figsize=(8.7,3.7),layout="constrained",gridspec_kw={"width_ratios":[1.4,1]})
for flag,col,label in [(False,grey,"Other wetland plots"),(True,teal,"Surrounding pixels all brighter")]:
    g=wet[bright==flag]
    a.scatter(g.delta_dn,g.relative_change_pp,c=col,s=35,alpha=.78,label=label,edgecolor="white",linewidth=.4)
xs=np.array([wet.delta_dn.min(),wet.delta_dn.max()])
a.plot(xs,model.params.const+xs*model.params.delta_dn,color="black",lw=1.2)
a.axhline(0,color=grey,ls=":",lw=.8)
a.set(title="a   All 37 inland wetland plots",xlabel="Change in night light (DN)\n" + slope_label,ylabel="Relative cover change (percentage points)")
a.legend(frameon=False,fontsize=8)
g=wet[bright].sort_values("relative_change_pp")
for i,v in enumerate(g.relative_change_pp):
    b.plot([0,v],[i,i],color=teal,lw=1.5)
    b.scatter(v,i,color=teal,s=32)
b.axvline(0,color=grey,ls=":",lw=.9)
b.set_yticks([])
b.set(title="b   Six brightening plots",xlabel="Candidate − reference cover change\n(percentage points)")
save(fig,"fig3_uk")
