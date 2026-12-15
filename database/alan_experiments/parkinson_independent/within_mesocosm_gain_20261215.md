# Within-mesocosm changes in web prey and spiders

[Source CSV](https://github.com/LizzParkinson/ALAN_Data/blob/master/Spider%20and%20Prey%20Insect%20Abundance.csv) · [Previous between-unit models](web_prey_lag_20261215.md) · [Arm means](temporal_stock_decomposition_20261213.json)

## Results for manuscript development

Across 20 mesocosms, the ratio of mean web insect abundance to mean spider abundance was initially 2.38 times as high under lighting as in controls. Fifteen days later the lit-to-control ratio was 0.43. The ratio of these two contrasts was 0.181 (approximate simultaneous 95% interval 0.067–0.489). The subsequent increase was uncertain (3.35, 0.77–14.61). Within mesocosms, ten additional insects at the start of an interval were associated with a difference of −0.51 spiders in subsequent net change (95% bootstrap interval −6.10 to 4.45). These data show a shift in relative standing stock. Evidence for prey-driven spider recruitment remains inconclusive.

## Estimands and limits

- Three post-treatment dates (8 July, 23 July and 4 August 2016) yield two intervals and one difference per unit. For gain, regress (S3−S2)−(S2−S1) on (P2−P1)/10 with separate intercepts by light arm. This removes stable differences in typical gains and allows arm-specific temporal shifts. The 15-day sensitivity rescales the 12-day second gain assuming linear change. Next count uses S3−S2 as outcome. These differ from the prior conditional comparison across units. The middle spider count enters gain twice with negative sign and web stock may depend on spider counts. Measurement noise, regression to the mean and time-varying confounding limit interpretation.
- Stock is the change in the lit/control ratio of arm total insects per counted spider. The log1p sensitivity uses geometric means of unit-level (P+1)/(S+1), giving each unit equal weight and retaining zero counts. Both compare later with earlier dates. A fall in the ratio can arise from a growing denominator. Neither measure estimates individual feeding rate, insect input or pollinator loss.
- Sample whole three-date trajectories with replacement within each arm (10 units each, 30,000 draws). Slopes use pointwise percentile intervals. For the six stock contrasts together use the bootstrap 95th percentile of the largest absolute centered log contrast divided by its bootstrap SD, then exponentiate the simultaneous limits. This exploratory correction covers only these six comparisons. Deletion ranges drop each entire mesocosm once. Fish allocation is unavailable in this table. The experiment provides one study.

## Replay

Save the original CSV as input.csv, preserving line endings. Run the following as within.py.

```python
"""python within.py input.csv   (Python 3, NumPy 2.3.5)"""
import csv, hashlib, sys
from pathlib import Path
import numpy as np

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == 'b5f5f9dff419f71597759fdbf185a6e6d509639d605fcd42ab3ff0508fdfff9a'
dates = ['7/8/2016','7/23/2016','8/4/2016']
a = np.full((20,3,3),np.nan)
for unit,arm,date,s,p in list(csv.reader(raw.decode().splitlines()))[1:]:
    a[int(unit)-1,dates.index(date)] = [arm=='ALAN',int(s),int(p)]
light = a[:,0,0]
assert np.isfinite(a).all() and (a[:,:,0]==light[:,None]).all() and light.sum()==10
rng = np.random.default_rng(20261215)
draw = np.hstack([rng.choice(np.flatnonzero(light==g),(30000,10)) for g in [0,1]])
s,p = a[:,:,1],a[:,:,2]
arms = [np.where(light==g)[0] for g in (0,1)]
def calc(groups):
    sums,contrasts,slopes = [],[],[]
    for i in groups:
        x = (p[i,1]-p[i,0])/10
        delta = np.diff(s[i],axis=-1)
        y = np.stack([delta[...,1]-delta[...,0],
                      delta[...,1]*15/12-delta[...,0],s[i,2]-s[i,1]],axis=-1)
        x = x-x.mean(axis=-1,keepdims=True)
        xy = (x[...,None]*y).sum(axis=-2)
        xx = (x*x).sum(axis=-1,keepdims=True)
        sums.append((xy,xx))
        slopes.append(xy[...,0]/xx[...,0])
        stock = np.log(p[i].mean(axis=-2)/s[i].mean(axis=-2))
        individual = (np.log1p(p[i])-np.log1p(s[i])).mean(axis=-2)
        contrasts.append(np.concatenate([v[...,[1,2,2]]-v[...,[0,1,0]]
                                         for v in [stock,individual]],axis=-1))
    b = (sums[0][0]+sums[1][0])/(sums[0][1]+sums[1][1])
    return np.concatenate([b,np.stack([*slopes,slopes[1]-slopes[0]],axis=-1),
                           contrasts[1]-contrasts[0]],axis=-1)

est = calc(arms)
boot = calc(np.split(draw,2,axis=1))
assert np.isfinite(boot).all()
loo = np.array([calc([g[g!=i] for g in arms]) for i in range(20)])
design = np.column_stack([np.ones(20),light,(p[:,1]-p[:,0])/10])
assert np.isclose(est[0],np.linalg.lstsq(design,np.diff(s,n=2).ravel(),rcond=None)[0][-1])
print("estimate | 95% limits | deletion range")
for j,label in enumerate(['gain','15-day gain','next count','control gain','lit gain','lit minus control']):
    print(label,np.round([est[j],*np.quantile(boot[:,j],[.025,.975]),loo[:,j].min(),loo[:,j].max()],4))
sd = boot[:,6:].std(axis=0,ddof=1)
critical = np.quantile(np.max(abs((boot[:,6:]-est[6:])/sd),axis=1),.95)
for j,label in enumerate(['stock','log1p']):
    for k,pair in enumerate(['2/1','3/2','3/1']):
        h = 3*j+k
        e = est[6+h]
        w = critical*sd[h]
        print(label,pair,np.exp([e,e-w,e+w,loo[:,6+h].min(),loo[:,6+h].max()]).round(4))
```

## Output

```text
estimate | 95% limits | deletion range
gain [-0.5148 -6.0958  4.4471 -2.2216  0.5919]
15-day gain [-0.4842 -6.535   5.3969 -2.5224  0.7308]
next count [ 0.1224 -2.0077  4.1529 -1.2034  0.9986]
control gain [-1.0569 -9.9056 12.7043 -2.6076  1.1918]
lit gain [-0.4456 -7.638   5.7837 -2.389   0.8253]
lit minus control [  0.6113 -13.9672  11.0542  -1.6374   2.162 ]
stock 2/1 [0.181  0.067  0.4888 0.1586 0.2186]
stock 3/2 [ 3.3493  0.7677 14.6121  2.3301  4.2986]
stock 3/1 [0.6061 0.1591 2.3087 0.4498 0.8911]
log1p 2/1 [0.2195 0.0699 0.689  0.1726 0.3013]
log1p 3/2 [2.307  0.5445 9.774  1.6733 2.9684]
log1p 3/1 [0.5065 0.1473 1.7413 0.4065 0.6815]
```
