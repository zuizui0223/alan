# Geographic and family concentration of the matched moisture contrast

Run with Python 3, NumPy, pandas and SciPy alongside [moisture data](moisture_evidence.csv.gz) and [candidate coverage](cohort.csv). Follow-up to [single-species checks](moisture_influence_20261218.md).

The matched difference of +0.5922 is reproduced both by averaging stratum-centered candidate values and by weighted regression with stratum effects. Each candidate has equal weight. The 49 strata match the main survey grid, island coverage band and number of sites band. Results below use the frozen row of [environment.csv](../wet_environment/environment.csv).

|Groups removed|Combinations|Smallest difference|Largest difference|
|---|---:|---:|---:|
|One primary grid|12|0.456|0.686|
|Two primary grids|66|0.325|0.725|
|Three primary grids|220|0.071|0.764|
|One candidate family|58|0.489|0.684|
|Two candidate families|1,653|0.418|0.763|
|Three candidate families|30,856|0.367|0.844|

The two largest primary grids (3528 and 3628, 50–55°N across 5°W–5°E) contain 94/158 candidates and account for 77.1% of the signed sum of contrasts. Their mean is +0.768. Among the other 64 candidates the difference is +0.335 (approximate regional jackknife interval −0.417 to +1.087), with positive means in five of ten grids. The minimum across three-grid exclusions occurs for 3528, 3628 and 4030. A species is assigned to its most sampled 5° grid. Removing a grid excludes species assigned there, without rebuilding their histories across sites. See [assignment code](../../../scripts/analysis/alan_rf_decline_traits.py).

Family deletions address concentration among candidates only. All eligible references remain in each occupied stratum. The minimum three-family result omits Apiaceae, Cyperaceae and Juncaceae. Removing those candidates outside the two largest grids leaves 54 candidates and a difference of +0.095 (−0.615 to +0.806). This combination was selected after inspecting results. Intervals omit selection and taxonomic dependence. Overlapping deletions cannot be counted as independent evidence.

The fully adjusted estimate +0.534 remains an archived result. Site-level environmental inputs are missing. The optional command argument is the original all_species_rf_sites.parquet. The code requires reproduction of the archived coefficient before environmental deletion checks. Only the matched mode was run. The environmental mode assumes identical matched membership and uses unscaled covariates, which preserve the candidate coefficient in this additive model.

```python
from scipy.stats import t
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
from itertools import combinations
from math import comb
assert a.family.notna().all()
def deletions(key,k):
    grouped=a.groupby(key).contrast.agg(['sum','size'])
    values=[]
    for idx in combinations(grouped.index,k):
        n=len(a)-sum(grouped.at[x,'size'] for x in idx)
        est=(a.contrast.sum()-sum(grouped.at[x,'sum'] for x in idx))/n
        values.append((est,idx,n))
    assert len(values)==comb(len(grouped),k)
    v,idx,n=min(values)
    assert np.isclose(a.loc[~a[key].isin(idx),'contrast'].mean(),v)
    print(key,k,len(values),'nonpositive',sum(x[0]<=0 for x in values),
          'range',round(v,5),round(max(values)[0],5),'min deletion',idx,'remaining',n)
def summary(label,d):
    gr=d.groupby('site_region').contrast.agg(['sum','size'])
    n=len(gr)
    z=(d.contrast.sum()-gr['sum'])/(len(d)-gr['size'])
    half=t.ppf(.975,n-1)*np.sqrt((n-1)/n*((z-z.mean())**2).sum())
    print(label,len(d),n,'estimate low high',np.round([d.contrast.mean(),d.contrast.mean()-half,d.contrast.mean()+half],5))
for key in ['site_region','family']:
    for k in [1,2,3]:
        deletions(key,k)
    print('equal group weight',key,a.groupby(key).contrast.mean().mean())
for k in [1,2]:
    top=a.site_region.value_counts().head(k).index
    print('largest by sample size',list(top))
    summary('omit',a[~a.site_region.isin(top)])
    summary('omit and <=1000',a[~a.site_region.isin(top)&(a.sites<=1000)])
top=a.site_region.value_counts().head(2).index
print('share of signed sum',a.loc[a.site_region.isin(top),'contrast'].sum()/a.contrast.sum())
print('candidate family count',a.family.nunique())
outside=a[~a.site_region.isin(top)]
summary('two largest only',a[a.site_region.isin(top)])
summary('outside two, omit three influential families',
        outside[~outside.family.isin(['Apiaceae','Cyperaceae','Juncaceae'])])
print('outside two: positive regions',sum(outside.groupby('site_region').contrast.mean()>0))
# Optional run with the original site table. Check matched estimates first.
import sys
def refit(frame,cols):
    block=frame.groupby('stratum').candidate
    nc=block.transform('sum')
    nr=block.transform('size')-nc
    b=frame[(nc>0)&(nr>0)].copy()
    weights=pd.Series(np.where(b.candidate,1.,nc[b.index]/nr[b.index]),index=b.index)
    v=b[['candidate',*cols,'indicator']].astype(float)
    mu=v.mul(weights,axis=0).groupby(b.stratum).transform('sum').div(weights.groupby(b.stratum).transform('sum'),axis=0)
    v=(v-mu).mul(weights**.5,axis=0).values
    coef,_,rank,_=np.linalg.lstsq(v[:,:-1],v[:,-1],rcond=None)
    assert rank==len(cols)+1
    return coef[0]
def run(frame,cols):
    base=refit(frame,cols)
    assert np.isclose(base,.5338399813053877 if cols else .5922104455502863,atol=1e-8,rtol=0)
    print('model',cols,'base',base)
    for subset in [a.nlargest(20,'sites'),a[a.sites>1000],a[a.site_region.isin(top)]]:
        print('omit',len(subset),refit(frame[~frame.sp.isin(subset.sp)],cols))
    if cols:
        vals=[refit(frame.drop(ix),cols) for ix in frame.index]
        print('adjusted single species range',min(vals),max(vals))
run(f,[])
if len(sys.argv)>1:
    cols=['light','temperature','precipitation','built']
    raw=pd.read_parquet(sys.argv[1],columns=['sp','unit_id',*cols])
    assert not raw.duplicated(['sp','unit_id']).any()
    frame=f.join(raw.groupby('sp')[cols].median(),on='sp')
    assert frame[cols].notna().all().all()
    run(frame,cols)
else:
    print('Environmental refit skipped: no original site table supplied')
```

## Observed output

```text
site_region 1 12 nonpositive 0 range 0.45609 0.68586 min deletion (3528,) remaining 106
site_region 2 66 nonpositive 0 range 0.32546 0.72486 min deletion (3528, 4030) remaining 94
site_region 3 220 nonpositive 0 range 0.07051 0.76352 min deletion (3528, 3628, 4030) remaining 52
equal group weight site_region 0.5027607250687676
family 1 58 nonpositive 0 range 0.48925 0.68435 min deletion ('Cyperaceae',) remaining 151
family 2 1653 nonpositive 0 range 0.41793 0.7629 min deletion ('Cyperaceae', 'Juncaceae') remaining 146
family 3 30856 nonpositive 0 range 0.36742 0.84438 min deletion ('Apiaceae', 'Cyperaceae', 'Juncaceae') remaining 141
equal group weight family 0.7716606584033486
largest by sample size [3528]
omit 106 11 estimate low high [ 0.45609 -0.0343   0.94648]
omit and <=1000 96 11 estimate low high [ 0.4438  -0.07653  0.96412]
largest by sample size [3528, 3628]
omit 64 10 estimate low high [ 0.33467 -0.41729  1.08663]
omit and <=1000 64 10 estimate low high [ 0.33467 -0.41729  1.08663]
share of signed sum 0.7710909495628772
candidate family count 58
two largest only 94 2 estimate low high [ 0.76756 -0.68464  2.21976]
outside two, omit three influential families 54 10 estimate low high [ 0.09539 -0.61538  0.80617]
outside two: positive regions 5
model [] base 0.5922104455502855
omit 20 0.5507794354004121
omit 34 0.6089725367160428
omit 94 0.3346695040387199
Environmental refit skipped: no original site table supplied
```
