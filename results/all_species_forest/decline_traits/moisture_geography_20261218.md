# Geographic concentration of moisture affinity by indicator class

[Previous analysis](moisture_concentration_20261218.md) · [Species inputs](moisture_evidence.csv.gz) · [Candidate coverage](cohort.csv)

## Results

The two primary survey grids with the most candidates (3528 and 3628) contain 94 of 158 matched candidates. Their share of the signed contrast sum is 77.1%. With identical mean contrasts the expected accounting share would be 59.5%, leaving 17.6 percentage points attributable to the observed difference in group means. This identity has no causal interpretation.

|Candidate minus matched reference|Two grids|Other ten grids|Two minus other|
|---|---:|---:|---:|
|Mean moisture indicator|+0.768|+0.335|+0.433|
|Above 7, percentage points|+16.78|+7.90|+8.87|
|Above 7 through 9, percentage points|+8.92|+11.46|−2.54|
|Above 9, percentage points|+7.86|−3.55|+11.41|

The broader 7–9 class (excluding 7) contributes a positive excess in both groups. Among 20 candidates above 9, 17 have one of the two major grids as their primary grid. All three outside those grids have 4030 as their primary grid. This classification refers to a species' most surveyed grid and does not locate all of its records.

## Support and uncertainty

79/94 versus 6/64 candidates have more than 100 contributing sites. Standardize the two groups to common cells of site-count band and island-fraction band. A cell with n and m candidates receives weight nm/(n+m) in both groups, normalized over cells. Within a cell, average each candidate's original matched contrast equally. Eleven cells retain 55 and 42 candidates, respectively. Effective candidate counts from the weights alone are 30.2 and 24.3. Standardized mean contrasts are +0.659 and +0.135. The >9 comparison is particularly sparse, with no >9 candidate among the 42 retained outside the two grids.

For each weighting scheme compare the observed difference against 39,999 permutations of species indicators within the original 49 strata, keeping group sizes fixed. Subtract a hypothesized common additive shift from candidate values before reassignment. The contrast between groups cancels a common shift. Using the observed +0.592 as a plug-in shift gives two-sided tail fractions .233 and .444 before and after joint standardization. This diagnostic assumes exchangeable residuals under a common shift. Only two grids form the larger-sample group. Geographic dependence, taxonomy and candidate selection limit inference.

The separate class diagnostic permutes labels under a stronger global null of no candidate association anywhere. The maximum standardized statistic across three related class contrasts gives .0398 for >9. It does not test equal nonzero effects across regions. Class inspection was exploratory, after seeing the data. No confirmatory regional interaction is claimed. No environmental covariate refit was possible. All estimates use the original matched cohort.

## Reproduction

Save as geography.py alongside the two inputs and run with Python, NumPy and pandas.

```python
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).parent
f=pd.read_csv(root/'moisture_evidence.csv.gz')
c=pd.read_csv(root/'cohort.csv')
assert len(f)==3901 and len(c)==283 and set(c.sp)==set(f.loc[f.candidate,'sp'])
keys=['site_region','island_band','site_band']
f=f.dropna(subset=['indicator',*keys])
g=f.groupby(keys).candidate
f=f[g.transform('min')!=g.transform('max')].copy()
f['stratum']=f.groupby(keys).ngroup()
f['ref']=f.indicator.where(~f.candidate).groupby(f.stratum).transform('mean')
f['contrast']=f.indicator-f.ref
a=f[f.candidate].merge(c[['sp','sites','family']],on='sp',validate='1:1')
assert len(a)==158 and len(f)==1577 and a.stratum.nunique()==49
assert np.isclose(a.contrast.mean(),.5922104455502863)
top=a.site_region.value_counts().nlargest(2).index
a['major']=a.site_region.isin(top)
print('sites >100',pd.crosstab(a.major,a.sites>100).values.tolist())
p=a.major.mean()
m=a.loc[a.major,'contrast'].mean()
o=a.loc[~a.major,'contrast'].mean()
b=a.contrast.mean()
print('major n share, signed share, excess, absolute excess',np.round([p,p*m/b,p*m/b-p,p*(m-b)],5))
assert np.isclose(p*m/b-p,p*(1-p)*(m-o)/b)
print('components if all species had outside contrast, then increment',o,p*(m-o))
def weights(keys,minimum):
    idx=a.groupby(keys,sort=True).ngroup() if keys else np.zeros(len(a),int)
    w=np.zeros(len(a))
    used=0
    for k in np.unique(idx):
        ii=(idx==k)&a.major
        jj=(idx==k)&~a.major
        n,l=ii.sum(),jj.sum()
        if min(n,l)<minimum:
            continue
        used+=1
        w[ii]=l/(n+l)
        w[jj]=-n/(n+l)
    w/=w[w>0].sum()
    assert np.isclose(w.sum(),0)
    print('support',keys,minimum,used)
    for sign in (1,-1):
        v=sign*w
        sel=v>0
        print('major' if sign==1 else 'other',sel.sum(),'ESS, contrast',np.round([1/(v[sel]@v[sel]),v[sel]@a.contrast[sel]],4))
    print('gap',round(w@a.contrast,5))
    return w
W=np.stack([weights([],1),weights(['site_band'],1)]+[weights(['site_band','island_band'],k) for k in [1,2,3]])
# Approximate conditional diagnostic under a common additive location shift.
# Draw the same subsets for each shift and weighting.
rng=np.random.default_rng(20261218)
B=39999
base=np.zeros((B,len(W)))
offset=np.zeros_like(base)
for s,d in f.groupby('stratum'):
    ix=a.index[a.stratum==s].to_numpy()
    weight=W[:,ix].sum(axis=1)
    y=d.indicator.to_numpy()
    c0=d.candidate.to_numpy(dtype=float)
    n=len(ix)
    assert n==int(c0.sum())
    for start in range(0,B,1000):
        sl=slice(start,min(start+1000,B))
        j=rng.random((sl.stop-start,len(d))).argpartition(n-1,axis=1)[:,:n]
        for out,v in [(base,y),(offset,c0)]:
            z=v[j].sum(axis=1)
            out[sl]+=(z/n-(v.sum()-z)/(len(d)-n))[:,None]*weight
obs=W@a.contrast
for shift in [0,b,1]:
    null=base-shift*offset
    print('shift, two-sided tail fraction',round(shift,4),((1+(abs(null)>=abs(obs)-1e-10).sum(axis=0))/(B+1)).round(5))
for threshold in (7,9):
    z=(f.indicator>threshold).astype(float)
    r=z[~f.candidate].groupby(f.stratum).mean()
    y=(a.indicator>threshold).astype(float)
    ref=a.stratum.map(r)
    print('indicator above',threshold,'candidate, standardized reference, excess')
    for label,w in [('all',np.ones(len(a))/len(a)),('major',W[0].clip(min=0)),('other',(-W[0]).clip(min=0)),('major matched',W[2].clip(min=0)),('other matched',(-W[2]).clip(min=0))]:
        print(label,np.round([w@y,w@ref,w@(y-ref)],5))
# Three descriptive class contrasts with no candidate shift under the permutation null.
rng=np.random.default_rng(20261218)
sim=np.zeros((B,3))
obs=np.zeros(3)
for s,d in f.groupby('stratum'):
    ww=W[0,a.stratum==s].sum()
    y=d.indicator.to_numpy()
    v=np.column_stack([y>7,(y>7)&(y<=9),y>9]).astype(float)
    c=d.candidate.to_numpy()
    n=c.sum()
    obs+=ww*(v[c].mean(0)-v[~c].mean(0))
    for start in range(0,B,1000):
        sl=slice(start,min(start+1000,B))
        j=rng.random((sl.stop-start,len(d))).argpartition(n-1,axis=1)[:,:n]
        z=v[j].sum(axis=1)
        sim[sl]+=ww*(z/n-(v.sum(axis=0)-z)/(len(d)-n))
assert np.isclose(obs[0],sum(obs[1:]))
mx=(abs(sim)/sim.std(0)).max(1)
print('class gaps >7, (7,9], >9',obs.round(6))
print('global-null max test',((1+(mx[:,None]>=abs(obs)/sim.std(0)-1e-10).sum(0))/(B+1)).round(6))
for name,d in a.groupby('major'):
    print('major',name,'N 7-9, >9',sum((d.indicator>7)&(d.indicator<=9)),sum(d.indicator>9))
for k,d in a.groupby('site_region'):
    s=f[(f.site_region==k)&~f.candidate]
    q=(s.indicator>9).groupby(s.stratum).mean()
    print('grid >9',k,len(d),int(sum(d.indicator>9)),round(((d.indicator>9).astype(float)-d.stratum.map(q)).mean(),4))
```

```text
sites >100 [[58, 6], [15, 79]]
major n share, signed share, excess, absolute excess [0.59494 0.77109 0.17615 0.10432]
components if all species had outside contrast, then increment 0.33466950403872014 0.2575409415115655
support [] 1 1
major 94 ESS, contrast [94.      0.7676]
other 64 ESS, contrast [64.      0.3347]
gap 0.43289
support ['site_band'] 1 5
major 60 ESS, contrast [30.1255  0.8813]
other 64 ESS, contrast [31.5246  0.174 ]
gap 0.7073
support ['site_band', 'island_band'] 1 11
major 55 ESS, contrast [30.1807  0.659 ]
other 42 ESS, contrast [24.263   0.1346]
gap 0.52439
support ['site_band', 'island_band'] 2 5
major 26 ESS, contrast [15.5858  0.244 ]
other 36 ESS, contrast [20.4892 -0.5671]
gap 0.81112
support ['site_band', 'island_band'] 3 2
major 7 ESS, contrast [6.8336 0.267 ]
other 12 ESS, contrast [11.3767 -1.313 ]
gap 1.58002
shift, two-sided tail fraction 0 [0.23695 0.28778 0.46568 0.28492 0.21065]
shift, two-sided tail fraction 0.5922 [0.23278 0.27122 0.44392 0.29495 0.2229 ]
shift, two-sided tail fraction 1 [0.23182 0.26365 0.43475 0.30475 0.2339 ]
indicator above 7 candidate, standardized reference, excess
all [0.35443 0.22259 0.13184]
major [0.41489 0.24711 0.16778]
other [0.26562 0.18658 0.07905]
major matched [0.30801 0.22215 0.08586]
other matched [0.3638  0.32359 0.04021]
indicator above 9 candidate, standardized reference, excess
all [0.12658 0.09424 0.03234]
major [0.18085 0.10229 0.07856]
other [ 0.04687  0.08241 -0.03554]
major matched [0.16934 0.09219 0.07716]
other matched [ 0.       0.18751 -0.18751]
class gaps >7, (7,9], >9 [ 0.088735 -0.025361  0.114096]
global-null max test [0.426975 0.912875 0.0398  ]
major False N 7-9, >9 14 3
major True N 7-9, >9 22 17
grid >9 1525 1 0 0.0
grid >9 3429 3 0 -0.5417
grid >9 3525 13 0 -0.0046
grid >9 3528 52 11 0.1245
grid >9 3529 2 0 -0.0714
grid >9 3626 12 0 0.0
grid >9 3628 42 6 0.0216
grid >9 3728 5 0 -0.3186
grid >9 3827 13 0 -0.0128
grid >9 3829 1 0 0.0
grid >9 4030 12 3 0.1094
grid >9 4125 2 0 0.0
```
