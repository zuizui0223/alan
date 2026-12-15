# Does standing web prey predict later spider abundance?

Exploratory follow-up to [the group trajectories](temporal_stock_decomposition_20261213.json) in [Parkinson et al.](https://doi.org/10.1371/journal.pone.0240138). Twenty mesocosms, ten per light arm. All three censuses occurred after treatment began.

The first unadjusted association (+3.84 spiders at the next census per ten additional insects in webs) fell to +1.68 after controlling for light arm and +1.89 after also controlling for current spider abundance. The common adjusted slope was +1.79 (95% bootstrap interval −0.67 to +4.17). Its sign survived each single-unit deletion. The second transition alone changed sign on removing mesocosm 9. Adding prey reduced held-out RMSE by only 0.019 spiders in the first transition and increased it by 0.792 in the second. The group trajectories therefore motivate a delayed response hypothesis, with little predictive support at the mesocosm level.

OLS compares units within light arms, conditional on current spider counts. The pooled sensitivity model assumes a common prey slope over 15 and 12 days and allows all other coefficients to vary by transition. Resample whole trajectories within arms for percentile intervals. Leave out each mesocosm in turn for slope sensitivity and prediction against an arm + current spiders model. Arm 1 denotes ALAN. These are comparisons across units followed through time, without unit fixed effects. The two transitions share a census and are dependent. Fish allocation is missing from the source table. Standing stock can depend on web area, retention and consumption. These observations cannot identify prey influx, attack rate, a causal mediator or effects on pollination.

## Replay

Download the [author CSV](https://github.com/LizzParkinson/ALAN_Data/blob/master/Spider%20and%20Prey%20Insect%20Abundance.csv) as input.csv without changing line endings. The code verifies the original bytes (Git blob 63965aaedae5254ea0064b9346a7fc2a8f7b610a).

```python
"""python lag.py input.csv   (Python 3, NumPy 2.3.5)"""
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

def fit(x,y):
    b,_,rank,_ = np.linalg.lstsq(x,y,rcond=None)
    assert rank == x.shape[1]
    return b

for t in range(2):
    s,p = a[:,t,1:].T
    y = a[:,t+1,1]
    x = np.column_stack([np.ones(20),light,s,p/10])
    print(dates[t], 'to', dates[t+1])
    print('raw, arm, arm+spider slopes',*[round(float(fit(x[:,idx],y)[-1]),4)
          for idx in ([0,3],[0,1,3],[0,1,2,3])])
    for g in [0,1]:
        k = light==g
        print('arm',g,'adjusted slope',round(float(fit(x[k][:,[0,2,3]],y[k])[-1]),4))
    xb = x[draw]
    ok = np.linalg.matrix_rank(xb)==4
    boot = (np.linalg.pinv(xb[ok]) @ y[draw[ok],None])[:,-1,0]
    print('valid',len(boot),'percentile CI',np.quantile(boot,[.025,.975]).round(4))
    errors,slopes = [],[]
    for i in range(20):
        k = np.arange(20)!=i
        b = fit(x[k],y[k])
        slopes.append(b[-1])
        errors.append([x[i,:3]@fit(x[k,:3],y[k])-y[i], x[i]@b-y[i]])
    print('LOO range',np.round([min(slopes),max(slopes)],4),
          'IDs yielding min/max',np.argmin(slopes)+1,np.argmax(slopes)+1)
    print('LOO RMSE without/with prey',np.sqrt(np.mean(np.square(errors),axis=0)).round(4))

# Common slope, separate intercepts, light and current-spider effects by transition.
def pooled(ids):
    num = den = 0
    for t in range(2):
        z = np.column_stack([np.ones(20),light,a[:,t,1]])[ids]
        v = np.column_stack([a[:,t,2]/10,a[:,t+1,1]])[ids]
        assert np.all(np.linalg.matrix_rank(z)==3)
        r = v - z @ (np.linalg.pinv(z) @ v)
        num += (r[...,0]*r[...,1]).sum(axis=-1)
        den += (r[...,0]**2).sum(axis=-1)
    assert np.all(den>1e-10)
    return num/den

ids = np.arange(20)
loo = pooled(np.array([ids[ids!=i] for i in ids]))
print('common slope, CI, LOO range',pooled(ids).round(4),
      np.quantile(pooled(draw),[.025,.975]).round(4),np.round([loo.min(),loo.max()],4))
```

## Observed output

```text
7/8/2016 to 7/23/2016
raw, arm, arm+spider slopes 3.8356 1.6835 1.8879
arm 0 adjusted slope 3.6283
arm 1 adjusted slope 1.5401
valid 30000 percentile CI [-1.9918  4.268 ]
LOO range [0.9994 3.1944] IDs yielding min/max 3 7
LOO RMSE without/with prey [5.3077 5.2887]
7/23/2016 to 8/4/2016
raw, arm, arm+spider slopes 2.5954 1.8466 1.5854
arm 0 adjusted slope 1.7315
arm 1 adjusted slope 4.5277
valid 30000 percentile CI [-4.1283  5.5781]
LOO range [-1.4305  3.0848] IDs yielding min/max 9 3
LOO RMSE without/with prey [5.9641 6.7556]
common slope, CI, LOO range 1.7886 [-0.6735  4.1718] [0.8466 2.5818]
```
