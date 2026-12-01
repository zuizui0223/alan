"""Exploratory matched-species harvest comparison, percentage points per plot."""
from pathlib import Path
import json
import math
import pandas as pd
from scipy.stats import t

root = Path(__file__).resolve().parents[2]
src = root / "database/alan_experiments"
names = ["Lotus pedunculatus", "Agrostis tenuis", "Anthoxanthum odoratum"]
p = pd.read_csv(src / "plant_sources/species_biomass_source_rows.csv")
p = p[p.species.isin(names)].pivot(index=["mesocosm", "light", "trophic"], columns="species", values="shoot_g").reset_index()
l = pd.read_csv(src / "grassland_sources/final_plot_materials.csv").rename(columns=dict(zip(["Lotus", "Agrostis", "Anthoxanthum"], names)) | {"Light":"light"})
l["trophic"] = "field"
assert len(p)==54 and len(l)==30 and p.mesocosm.is_unique and l.Plot.is_unique
for frame in (p,l):
    assert frame[names].notna().all().all() and (frame[names]>=0).all().all() and (frame[names].sum(axis=1)>0).all()
    frame["share"] = 100*frame[names[0]]/frame[names].sum(axis=1)

def contrast(frame, dark, lights):
    y = v = 0.
    strata = frame.trophic.unique()
    for _, group in frame.groupby("trophic"):
        for arm, weight in [(dark,-1.)]+[(a,1/len(lights)) for a in lights]:
            x=group.loc[group.light==arm,"share"]
            assert len(x)==6
            w=weight/len(strata)
            y += w*x.mean()
            v += w*w*x.var()/len(x)
    return float(y),float(v)

def meta(studies):
    (a,v),(b,u)=studies
    tau=max(0.,((a-b)**2-v-u)/2)
    w,z=1/(v+tau),1/(u+tau)
    est=(w*a+z*b)/(w+z)
    se=math.sqrt(max(1.,w*(a-est)**2+z*(b-est)**2)/(w+z))
    h=t.ppf(.975,1)*se
    return dict(difference_pp=est,interval=[est-h,est+h],tau2=tau,weights=[w/(w+z),z/(w+z)],equal_programme_mean=(a+b)/2)

out={}
for spec,pa,la in [("all_installed",["L2","L3"],["A","HIW","LIW","LIWT"]),("amber_only",["L2"],["A"])]:
    studies=[contrast(p,"L1",pa),contrast(l,"CON",la)]
    out[spec]=dict(Penryn=studies[0],Lizard=studies[1],effect_variance_order=["percentage_point_difference","sampling_variance"],pooled=meta(studies))
out["positive_plots_by_arm"]={key:f.groupby("light").share.apply(lambda x:int((x>0).sum())).to_dict() for key,f in [("Penryn",p),("Lizard",l)]}
dest=root/"manuscript/biotic_synthesis/LOTUS_SHARE_META.json"
dest.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
print(dest.read_text())
