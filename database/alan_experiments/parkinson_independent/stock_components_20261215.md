# What changed in the first 15 days?

In [Parkinson et al.](https://doi.org/10.1371/journal.pone.0240138), the lit/control contrast in standing web insects per counted spider fell by 81.9% between the first two post-treatment censuses. Two changes contributed almost equally on a log scale. The spider contrast rose 2.392-fold and the web insect contrast fell to 0.433 of its earlier value. Only their ratio excluded unity under the 12-comparison adjustment below. The 51% and 49% shares describe the point estimate. They cannot assign causal responsibility or establish equivalence.

|Mean per mesocosm|8 July|23 July|4 August|
|---|---:|---:|---:|
|Lit spiders|6.5|18.0|18.6|
|Control spiders|5.7|6.6|9.1|
|Lit web insects|28.0|10.0|37.8|
|Control web insects|10.3|8.5|12.8|

For each pair, S and P are later/earlier changes in treatment ratios of spiders and insects. The change in relative stock per spider is P/S. Log contributions are −log(S) and log(P). Their signed difference in the order insect minus spider is log(P×S), so product = 1 tests equal contributions. The product interval is wide. This analysis extends the [within-unit check](within_mesocosm_gain_20261215.md). Both use the same 20 units. Fish allocation unavailable. Census stock cannot distinguish consumption from arrival, retention or web turnover.

## Independent evidence screen

Targeted search of the project and web for ALAN, orb webs, prey capture, spider density, repeated nights and riparian subsidies. Direct replication requires both spider abundance and standing web insect counts on matched sampling units by light arm at multiple dates. No eligible independent series was verified in this set. No pooled estimate.

|Study|Endpoint verified or reported|Implication|
|---|---|---|
|[Gomes](https://doi.org/10.7717/peerj.8808)|Single bridge snapshot, panel counts and web prey|[Archived table audit](../../../docs/ALAN_SUBSIDY_BUFFERING_AND_WEB_AREA_20261213.md) found no dates or panel key for joint trajectories|
|[Yuen and Bonebrake](https://doi.org/10.7717/peerj.4070)|Moth interception at selected webs|[Video endpoint audit](../yuen_predation/README_ja.md), event rates differ from standing counts|
|[Tokyo green spaces](https://doi.org/10.1016/j.actao.2024.104017)|Web density, web size and spider traits|Abstract does not establish repeated paired prey counts|
|[Grass spider choice experiment](https://doi.org/10.1016/j.anbehav.2025.123365)|Web placement favored the illuminated corner over prey in a dark corner|Abstract supports a possible light cue independent of immediate prey location in a different species. No test of temporal stock changes|

The focal observations remain compatible with direct responses to light and changing insect availability. The data do not establish a link to pollinator loss or plant community change.

## Reproduction

Save [the original file](https://github.com/LizzParkinson/ALAN_Data/blob/master/Spider%20and%20Prey%20Insect%20Abundance.csv) as input.csv with original line endings. Bootstrap 30,000 sets of whole trajectories within arms. Approximate simultaneous 95% intervals use the 95th percentile of the maximum absolute centered log contrast scaled by its bootstrap SD across 3 pairs × 4 measures. This family differs from the previous six contrasts and covers only this exploratory analysis.

```python
"""python components.py input.csv   (Python 3, NumPy 2.3.5)"""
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

def effects(ids):
    # arithmetic means by date and outcome within each arm
    d,l = [a[i,:,1:].mean(axis=-3) for i in ids]
    r = np.log(l/d)
    z = r[...,[1,2,2],:] - r[...,[0,1,0],:]
    s,p = z[...,0],z[...,1]
    return np.stack([s,p,p-s,p+s],axis=-1)
arms = [np.where(light==g)[0] for g in (0,1)]
est = effects(arms)
boot = effects(np.split(draw,2,axis=1))
assert np.isfinite(boot).all()
sd = boot.std(axis=0,ddof=1)
q = np.quantile(np.max(abs((boot-est)/sd),axis=(1,2)),.95)
print('pair, component, estimate, simultaneous lower and upper')
for i,pair in enumerate(['2/1','3/2','3/1']):
    for j,name in enumerate(['spiders','insects','insects/spiders','product']):
        print(pair,name,np.exp(est[i,j]+np.array([0,-q,q])*sd[i,j]).round(4))
print('first decline log fractions, spiders then insects',
      (est[0,:2]*[-1,1]/est[0,2]).round(4))
```

```text
pair, component, estimate, simultaneous lower and upper
2/1 spiders [2.3916 0.963  5.9396]
2/1 insects [0.4328 0.1613 1.1615]
2/1 insects/spiders [0.181  0.0601 0.5453]
2/1 product [1.035  0.2207 4.853 ]
3/2 spiders [0.7495 0.4104 1.3685]
3/2 insects [ 2.5102  0.5171 12.1854]
3/2 insects/spiders [ 3.3493  0.6528 17.1841]
3/2 product [ 1.8812  0.3287 10.7663]
3/1 spiders [1.7924 0.7932 4.0502]
3/1 insects [1.0863 0.2835 4.163 ]
3/1 insects/spiders [0.6061 0.1373 2.6749]
3/1 product [ 1.9471  0.3726 10.1757]
first decline log fractions, spiders then insects [0.5101 0.4899]
```
