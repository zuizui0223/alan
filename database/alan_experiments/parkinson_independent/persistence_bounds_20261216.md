# Can persistence of previously counted spiders account for the lit excess?

[Parkinson et al.](https://doi.org/10.1371/journal.pone.0240138) counted Tetragnatha on 20 mesocosms on three post-treatment dates. Individual identities are unavailable. Each count is assumed to represent distinct spiders within that census. The outcome below is the number of current observations without a same-unit match at the earlier census.

For earlier count A and later count B, at most min(A,B) individuals can match. Hence unmatched counts range from max(0,B−A) to B. Sum these limits within each arm. Subtract the control upper from the lit lower for the smallest possible difference, and conversely for the largest. These bounds are pairwise.

|Dates|Lit unmatched|Control unmatched|Lit minus control per mesocosm|
|---|---:|---:|---:|
|July 8 to July 23|116–180|25–66|5.0 to 15.5|
|July 23 to August 4|29–186|33–91|−6.2 to 15.3|
|July 8 to August 4|121–186|40–91|3.0 to 14.6|

At the second census the observed gap was 180−66 = 114. At most 64 of those 114 could reflect differential persistence of earlier observations in the same unit. At least 50 (43.9%) must come from unmatched observations. Even allowing matches anywhere in the same arm leaves 49. For this relaxed bound to reach zero solely through missed lit spiders at the first census would require at least 49 more than the 65 recorded, assuming all could reappear and the other counts were complete.

The first lower endpoint remains positive after deleting any single unit. The 2.5th and 97.5th percentiles of its bootstrap distribution are 0.8 and 9.3 per unit. These are exploratory diagnostics for a nonsmooth endpoint, with ten units per arm and missing fish assignment. They provide no simultaneous coverage guarantee. The full-period lower endpoint has percentiles −1.5 and 7.7.

Unmatched observations can include previously missed spiders, local development or movement. Neither arrivals nor retention during the interval are observed. Equal cumulative arrivals with different survival or residence of newcomers remain possible. The first census already followed lighting. No effect on pollination can be inferred.

## Independent evidence by endpoint

Targeted primary abstract screen. No pooled estimate.

- [Northern Japan](https://doi.org/10.1034/j.1600-0706.2003.12477.x) reported lower tetragnathid density following aquatic insect exclusion in May and June, with no detected reduction in July.
- [Marczak and Richardson](https://doi.org/10.1111/j.1365-2656.2007.01240.x) reported 62.9% fewer aquatic insects and 57% fewer tetragnathids across a comparison involving four exclosures on two streams. Both field studies support a resource pathway to abundance. Neither isolates responses to illumination or individual persistence.
- [Cyclosa prey removal](https://doi.org/10.1006/anbe.1999.1105) links relocation to prior site experience. [Argiope feeding and web damage](https://doi.org/10.1006/anbe.2000.1541) links feeding to cumulative movement over seven days. These species and outcomes differ from the [light-switch experiment](cue_relocation_20261216.py).

## Replay

Save [the original CSV](https://github.com/LizzParkinson/ALAN_Data/blob/master/Spider%20and%20Prey%20Insect%20Abundance.csv) as input.csv preserving line endings. Run python bounds.py input.csv. Resampling retains each entire trajectory independently within light arm. Output percentile rows are 2.5% and 97.5%, columns are lower and upper endpoints.

```python
import csv, sys, hashlib
from pathlib import Path
import numpy as np

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == 'b5f5f9dff419f71597759fdbf185a6e6d509639d605fcd42ab3ff0508fdfff9a'
dates = ['7/8/2016','7/23/2016','8/4/2016']
a = np.full((20,3),np.nan)
arm = {}
for unit,g,date,s,p in list(csv.reader(raw.decode().splitlines()))[1:]:
    i,j = int(unit)-1,dates.index(date)
    assert arm.setdefault(i,g)==g and np.isnan(a[i,j])
    a[i,j] = int(s)
lit,ctrl = [a[[i for i in range(20) if arm[i]==g]] for g in ['ALAN','no ALAN']]
assert lit.shape==ctrl.shape==(10,3) and np.isfinite(a).all()
rng = np.random.default_rng(20261216)
L,C = [g[rng.integers(10,size=(50000,10))] for g in [lit,ctrl]]
def endpoints(l,c,i,j):
    def limits(x):
        return np.maximum(0,x[...,j]-x[...,i]).mean(-1),x[...,j].mean(-1)
    lo,hi = limits(l)
    co,ch = limits(c)
    return np.stack([lo-ch,hi-co],axis=-1)

for i,j in [(0,1),(1,2),(0,2)]:
    print(dates[i],dates[j])
    for g in [lit,ctrl]:
        print('start,end,min unmatched',int(g[:,i].sum()),int(g[:,j].sum()),
              int(np.maximum(0,g[:,j]-g[:,i]).sum()))
    print('bounds per unit',endpoints(lit,ctrl,i,j).round(2))
    print('endpoint percentiles',np.quantile(endpoints(L,C,i,j),[.025,.975],axis=0).round(2))
    loo = [endpoints(np.delete(lit,k,0),ctrl,i,j)[0] for k in range(10)]
    loo += [endpoints(lit,np.delete(ctrl,k,0),i,j)[0] for k in range(10)]
    print('lower bound deletion range',np.round([min(loo),max(loo)],3))
    # Relax matching to anywhere in each arm
    print('arm-wide lower total',int(max(0,lit[:,j].sum()-lit[:,i].sum())-ctrl[:,j].sum()))
```

```text
7/8/2016 7/23/2016
start,end,min unmatched 65 180 116
start,end,min unmatched 57 66 25
bounds per unit [ 5.  15.5]
endpoint percentiles [[ 0.8 11.9]
 [ 9.3 19.2]]
lower bound deletion range [3.733 6.289]
arm-wide lower total 49
7/23/2016 8/4/2016
start,end,min unmatched 180 186 29
start,end,min unmatched 66 91 33
bounds per unit [-6.2 15.3]
endpoint percentiles [[-9.4 11. ]
 [-1.8 19.7]]
lower bound deletion range [-8.1   -5.767]
arm-wide lower total -85
7/8/2016 8/4/2016
start,end,min unmatched 65 186 121
start,end,min unmatched 57 91 40
bounds per unit [ 3.  14.6]
endpoint percentiles [[-1.5 10.2]
 [ 7.7 19.1]]
lower bound deletion range [1.344 4.011]
arm-wide lower total 30
```
