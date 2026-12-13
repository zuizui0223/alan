"""Reproduce joint stock/density contrasts using audited mesocosm values."""
import csv, json, random, statistics
from pathlib import Path
ROOT=Path(__file__).resolve().parent
with (ROOT/"unit_values.csv").open(newline="") as f:
    rows=list(csv.DictReader(f))
lit=[r for r in rows if r["treatment"]=="ALAN"]
dark=[r for r in rows if r["treatment"]=="no ALAN"]
assert len(lit)==len(dark)==10
def mean(a,k):return statistics.mean(float(r[k]) for r in a)
def calc(a,b,sk,pk):
    s=mean(a,sk)/mean(b,sk);p=mean(a,pk)/mean(b,pk)
    m=lambda rr:statistics.mean(float(r[pk])/float(r[sk]) for r in rr)
    return dict(lit_spider=mean(a,sk),dark_spider=mean(b,sk),lit_prey=mean(a,pk),dark_prey=mean(b,pk),density_rr=s,stock_rr=p,per_spider_aggregate_rr=p/s,unit_equal_per_spider_rr=m(a)/m(b),fraction_ratio_threshold=1/p)
# Match the executed JS linear congruential generator and floor quantile convention.
state=20261213
def sample(a):
    global state
    result=[]
    for _ in a:
        state=(1664525*state+1013904223)%2**32
        result.append(a[state*len(a)//2**32])
    return result
def q(v,p):return sorted(v)[int(p*(len(v)-1))]
results=[]
for label,sk,pk in [("final","P2020_spider_final","P2020_prey_final"),("three_date_mean","P2020_spider_mean_3dates","P2020_prey_in_web_mean_3dates")]:
    point=calc(lit,dark,sk,pk)
    keys=["density_rr","stock_rr","per_spider_aggregate_rr","unit_equal_per_spider_rr","fraction_ratio_threshold"]
    b=[calc(sample(lit),sample(dark),sk,pk) for _ in range(20000)]
    loo=[calc([x for x in lit if x is not r],[x for x in dark if x is not r],sk,pk) for r in rows]
    results.append(dict(label=label,**point,bootstrap_percentile_95={k:[q([x[k] for x in b],.025),q([x[k] for x in b],.975)] for k in keys},loo={k:[min(x[k] for x in loo),max(x[k] for x in loo)] for k in keys[:-1]}))
print(json.dumps(results,indent=2))
