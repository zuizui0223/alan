"""Reproduce the descriptive within-bridge area overlap summary.
Run after acquire.py. Does not estimate capture rate or treatment-level uncertainty.
"""
import csv, hashlib, math, statistics, json
from pathlib import Path
ROOT=Path("gomes_inventory")
ARCHIVE=ROOT/"Spiders_in_Light-v1.0.0.zip"
assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()=="3a77c0391c9de4d61f80da4ba6eeb705a070be4f618c960ebc0ba18675e04d08"
def read(name,sha):
    p=ROOT/"unpacked"/"dgomes50-Spiders_in_Light-cf5f4cc"/name
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with p.open(newline="",encoding="utf-8-sig") as f:return list(csv.DictReader(f))
w=read("webs.csv","84b8aaacd30f06a0175076b0f61b851629508e1fddd1f32c16c825ff132dd74e")
p=read("TOURS.csv","3bf1827f4b0145397804c662c903479704301430cd8f1a2b1ce10ab0b56d1b12")
assert len(w)==86 and len(p)==88
assert {r["Condition"] for r in w}=={"Light","No Light"}
assert {r["Light"] for r in p}=={"0","1"}
obs=[]
for r in w:
    area=math.pi*(float(r["Dv"])*float(r["Dh"])-float(r["Dfz"])**2)/4
    assert area>0
    value=None if r["Prey"] in ("NA","NaN","") else int(r["Prey"])
    assert value is None or value>=0
    obs.append((r["Condition"]=="Light",area,value))
measured=[r for r in obs if r[2] is not None]
assert len(measured)==53
assert [sum(r[0]==l for r in measured) for l in (False,True)]==[27,26]
mean=statistics.mean
def q(x,p):
    s=sorted(x);t=(len(s)-1)*p;i=math.floor(t)
    return s[i]+(t-i)*(s[min(i+1,len(s)-1)]-s[i])
low=max(min(r[1] for r in measured if r[0]==l) for l in (False,True))
high=min(max(r[1] for r in measured if r[0]==l) for l in (False,True))
common=[r for r in measured if low<=r[1]<=high]
cuts=[q([r[1] for r in common],x) for x in (0,1/3,2/3,1)]
bins=[]
for i in range(3):
    group=[r for r in common if cuts[i]<=r[1] and (r[1]<=cuts[i+1] if i==2 else r[1]<cuts[i+1])]
    d,l=([r for r in group if r[0]==v] for v in (False,True))
    assert d and l
    bins.append(dict(low=cuts[i],high=cuts[i+1],weight=len(group)/len(common),n_dark=len(d),n_lit=len(l),dark_mean=mean(r[2] for r in d),lit_mean=mean(r[2] for r in l),dark_area=mean(r[1] for r in d),lit_area=mean(r[1] for r in l)))
for b in bins:b["ratio"]=b["lit_mean"]/b["dark_mean"]
std=sum(b["weight"]*b["lit_mean"] for b in bins)/sum(b["weight"]*b["dark_mean"] for b in bins)
arms=[]
for l in (False,True):
    g=[r for r in measured if r[0]==l]
    arms.append(dict(lit=l,panels_mean=mean(int(r["Spiders"]) for r in p if (r["Light"]=="1")==l),all_web_area_mean=mean(r[1] for r in obs if r[0]==l),prey_n=len(g),prey_mean=mean(r[2] for r in g),stock_per_100cm2_ratio_of_sums=100*sum(r[2] for r in g)/sum(r[1] for r in g),stock_per_100cm2_equal_web_mean=mean(100*r[2]/r[1] for r in g)))
print(json.dumps(dict(arms=arms,overlap_area=[low,high],overlap_n=len(common),bins=bins,standardized_ratio=std),indent=2))
