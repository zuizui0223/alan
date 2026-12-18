# Where does the moisture excess occur?

[Matched geographic analysis](moisture_geography_20261218.md) · [Indicator data](moisture_evidence.csv.gz) · [Candidate list](cohort.csv)

## Findings

The 7–9 excess is concentrated toward its upper end. Among 158 candidates compared with 1,419 references within 49 strata, 18 species from 14 families and seven primary grids scored above 8.5 through 9. They represented 11.39% of candidates and 3.03% of standardized references. Their excess accounts for 84.0% of the 7–9 excess and 63.4% of the entire excess above 7. The same 18 species cannot account for the entire mean difference. Excluding this band from both groups and recomputing support leaves a mean contrast of +0.400.

|Range|Candidates|Reference share standardized to candidate strata|Excess in percentage points|Two largest grids|Other ten grids|
|---|---:|---:|---:|---:|---:|
|(7,8.5]|18|9.80%|+1.59|+3.19|−0.76|
|(8.5,9]|18|3.03%|+8.36|+5.73|+12.22|
|(9,12]|20|9.42%|+3.23|+7.86|−3.55|

The last two columns are group-specific excesses. The two largest grids are fixed by candidate counts in the full matched cohort. These are descriptive comparisons of species assigned to primary survey grids. They do not establish independent regional replication.

## Exclusion sensitivity

Drop both candidate and reference species above the cap and drop strata without both groups. Recompute reference weights. At cap 9, 137 candidates and 1,303 references remain in 47 strata. One additional candidate loses reference support after exclusion of the 20 candidates above 9. The mean difference is +0.475 (approximate regional jackknife 95% interval +0.121 to +0.829). For the proportion above 7 the excess is 11.19 percentage points. At cap 8.5 the corresponding contrasts shrink to +0.186 and 3.85 points.

First script below uses 49,999 random assignments within retained strata, preserving candidate counts. Holm correction covers three caps by three region sets by four outcomes. The second analysis retains the original cohort for the class comparisons. It convolves hypergeometric probabilities across strata to test total candidate counts under exchangeable labels. Two-sided tails use absolute distance from the null mean. The expected count (7.94 for the focal class) pools labels within strata and differs from the descriptive standardized reference benchmark. The focal exact p is 0.0001252, Bonferroni p=0.01390 over 111 half-point windows stepping by 0.1. Neighboring windows overlap. This analysis followed inspection of the caps. Correction covers the stated windows only. No biological threshold, light causation, or distinct habitat mechanism follows from this exploratory comparison. Shared sites, phylogeny and candidate selection are unmodeled. These checks do not refit the environmental model.

## Replay

Run the two Python scripts separately in this directory with pandas, NumPy and SciPy. Samples report candidates, references, strata and regions. Proportions are fractions in the logs.

### limits.py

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
top=a.site_region.value_counts().nlargest(2).index
assert set(top)=={3528,3628}
B=49999
rng=np.random.default_rng(20261218)
tests=[]
for cap in [8.5,9,9.5]:
    d=f[f.indicator<=cap].copy()
    d=d[d.groupby('stratum').candidate.transform('nunique')==2]
    d['major']=d.site_region.isin(top)
    for group,e in [('all',d),('major',d[d.major]),('other',d[~d.major])]:
        N=int(e.candidate.sum())
        cuts=[6.5,7,7.5]
        actual=np.zeros(4)
        expected=np.zeros(4)
        null=np.zeros((B,4))
        byregion={}
        for _,s in e.groupby('stratum'):
            y=s.indicator.to_numpy()
            v=np.column_stack([y]+[y>cut for cut in cuts])
            label=s.candidate.to_numpy()
            n=int(label.sum())
            m=len(y)-n
            actual+=v[label].sum(0)
            expected+=n*v[~label].mean(0)
            region=int(s.site_region.iloc[0])
            byregion.setdefault(region,[]).extend(v[label]-v[~label].mean(0))
            for begin in range(0,B,2000):
                sl=slice(begin,min(begin+2000,B))
                ix=rng.random((sl.stop-begin,len(y))).argpartition(n-1,axis=1)[:,:n]
                z=v[ix].sum(axis=1)
                null[sl]+=z-n*(v.sum(0)-z)/m
        obs=actual-expected
        ps=(1+(np.abs(null)>=np.abs(obs)-1e-9).sum(axis=0))/(B+1)
        jack=np.array([(obs-np.sum(rr,axis=0))/(N-len(rr)) for rr in byregion.values()])
        nr=len(jack)
        h=t.ppf(.975,nr-1)*jack.std(0)*np.sqrt(nr-1)
        if cap==9:
            print('sample',group,N,len(e)-N,e.stratum.nunique(),nr)
            print('candidate, reference, gap (mean and >7)')
            for j in [0,2]:
                print(np.round(np.array([actual[j],expected[j],obs[j]])/N,6),
                      'grid deletion range',np.round([jack[:,j].min(),jack[:,j].max()],5))
                if group=='all':
                    print('approximate region interval',np.round(obs[j]/N+np.array([-1,1])*h[j],5))
        for j,term in enumerate(['mean','>6.5','>7','>7.5']):
            tests.append([cap,group,term,obs[j]/N,ps[j]])
p=np.array([r[-1] for r in tests])
order=p.argsort()
adj=np.minimum(1,np.maximum.accumulate(p[order]*np.arange(len(p),0,-1)))[order.argsort()]
print('cap group measure difference p Holm36')
for (cap,group,term,b,prob),q in zip(tests,adj):
    print(cap,group,term,round(b,5),round(prob,5),round(q,5))
```

```text
sample all 137 1303 47 12
candidate, reference, gap (mean and >7)
[5.488321 5.013318 0.475003] grid deletion range [0.40509 0.56899]
approximate region interval [0.12078 0.82923]
[0.262774 0.150885 0.111888] grid deletion range [0.08822 0.12838]
approximate region interval [0.02109 0.20269]
sample major 77 578 18 2
candidate, reference, gap (mean and >7)
[5.774026 5.301269 0.472757] grid deletion range [0.29856 0.67114]
[0.285714 0.161196 0.124518] grid deletion range [0.07729 0.17831]
sample other 60 725 29 10
candidate, reference, gap (mean and >7)
[5.121667 4.64378  0.477886] grid deletion range [0.32122 0.72664]
[0.233333 0.137653 0.09568 ] grid deletion range [0.0395  0.13457]
cap group measure difference p Holm36
8.5 all mean 0.18597 0.18678 1.0
8.5 all >6.5 0.032 0.3647 1.0
8.5 all >7 0.03845 0.22332 1.0
8.5 all >7.5 0.01865 0.45904 1.0
8.5 major mean 0.24576 0.19464 1.0
8.5 major >6.5 0.06045 0.2408 1.0
8.5 major >7 0.06902 0.13634 1.0
8.5 major >7.5 0.00446 0.95822 1.0
8.5 other mean 0.10177 0.62502 1.0
8.5 other >6.5 -0.00807 0.84854 1.0
8.5 other >7 -0.0046 0.8631 1.0
8.5 other >7.5 0.03864 0.10016 1.0
9 all mean 0.475 0.0016 0.0448
9 all >6.5 0.0993 0.00742 0.1855
9 all >7 0.11189 0.00104 0.03224
9 all >7.5 0.09998 0.00114 0.0342
9 major mean 0.47276 0.01772 0.38984
9 major >6.5 0.11334 0.03074 0.586
9 major >7 0.12452 0.01038 0.23874
9 major >7.5 0.07118 0.10588 1.0
9 other mean 0.47789 0.03924 0.66708
9 other >6.5 0.08128 0.1044 1.0
9 other >7 0.09568 0.04148 0.66708
9 other >7.5 0.13694 0.00072 0.02304
9.5 all mean 0.56065 0.00016 0.00576
9.5 all >6.5 0.1156 0.0014 0.0406
9.5 all >7 0.12947 0.00018 0.00612
9.5 all >7.5 0.11875 0.00016 0.00576
9.5 major mean 0.60596 0.00324 0.08424
9.5 major >6.5 0.13755 0.00936 0.22464
9.5 major >7 0.15044 0.00212 0.05724
9.5 major >7.5 0.10188 0.02258 0.47418
9.5 other mean 0.49973 0.03232 0.586
9.5 other >6.5 0.08609 0.09084 1.0
9.5 other >7 0.10127 0.0293 0.586
9.5 other >7.5 0.14144 0.0006 0.0198
```

### bins.py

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
top=a.site_region.value_counts().nlargest(2).index
from scipy.stats import hypergeom
def compare(d):
    v=d.groupby('stratum').candidate.transform('nunique')
    x=d[v==2].copy()
    c=x[x.candidate]
    r=x[~x.candidate].groupby('stratum').indicator.mean()
    return len(c),(c.indicator-c.stratum.map(r)).mean()
for lo,hi in [(7,8.5),(8.5,9),(9,12)]:
    p=np.array([1.])
    target=0
    for _,d in f.groupby('stratum'):
        n=int(d.candidate.sum())
        v=(d.indicator>lo)&(d.indicator<=hi)
        target+=int((d.candidate&v).sum())
        p=np.convolve(p,hypergeom.pmf(np.arange(n+1),len(d),v.sum(),n))
    assert np.isclose(p.sum(),1)
    mu=p@np.arange(len(p))
    pv=p[np.abs(np.arange(len(p))-mu)>=abs(target-mu)-1e-8].sum()
    print('bin',lo,hi,'observed, null mean, exact p, Bonferroni3',target,*np.round([mu,pv,min(1,3*pv)],6))
    for name,s in [('all',f),('major',f[f.site_region.isin(top)]),('other',f[~f.site_region.isin(top)])]:
        v=(s.indicator>lo)&(s.indicator<=hi)
        c=s[s.candidate]
        ref=v[~s.candidate].groupby(s.stratum).mean()
        print(name,int(v[s.candidate].sum()),np.round([v[s.candidate].mean(),c.stratum.map(ref).mean(),v[s.candidate].mean()-c.stratum.map(ref).mean()],6))
b=a[(a.indicator>8.5)&(a.indicator<=9)]
print('families and grids',b.family.nunique(),b.site_region.nunique())
print(b[['species','family','indicator','site_region']].to_string(index=False))
print('omit band only',compare(f[~((f.indicator>8.5)&(f.indicator<=9))]))
print('omit exactly 9',compare(f[f.indicator!=9]))
print('omit exactly 9 and above',compare(f[f.indicator<9]))
assert f.indicator.min()>=1 and f.indicator.max()<=12
# Scan all half-point intervals including the leftmost class.
def scan():
    groups=[(np.rint(d.indicator.to_numpy()*10).astype(int),d.candidate.to_numpy()) for _,d in f.groupby('stratum')]
    for right in range(10,121):
        p=np.array([1.])
        obs=0
        for y,z in groups:
            v=(y>right-5)&(y<=right)
            if not v.any():
                continue
            obs+=int(v[z].sum())
            n=z.sum()
            p=np.convolve(p,hypergeom.pmf(np.arange(n+1),len(v),v.sum(),n))
        mu=p@np.arange(len(p))
        prob=p[np.abs(np.arange(len(p))-mu)>=abs(obs-mu)-1e-8].sum()
        yield (prob,right,obs,mu)
scans=list(scan())
for prob,right,obs,mu in sorted(scans)[:5]:
    print('window upper, observed, expected, raw p, Bonferroni111',right/10,obs,round(mu,3),round(prob,7),round(min(1.,prob*len(scans)),6))
print('8.5-9 adjusted',round(min(1.,scans[80][0]*len(scans)),6))
```

```text
bin 7 8.5 observed, null mean, exact p, Bonferroni3 18 16.099148 0.661826 1.0
all 18 [0.113924 0.098029 0.015895]
major 14 [0.148936 0.117023 0.031913]
other 4 [ 0.0625    0.070131 -0.007631]
bin 8.5 9 observed, null mean, exact p, Bonferroni3 18 7.938668 0.000125 0.000376
all 18 [0.113924 0.03032  0.083605]
major 8 [0.085106 0.027792 0.057314]
other 10 [0.15625  0.034031 0.122219]
bin 9 12 observed, null mean, exact p, Bonferroni3 20 15.024039 0.15926 0.477781
all 20 [0.126582 0.094241 0.032342]
major 17 [0.180851 0.102293 0.078558]
other 3 [ 0.046875  0.082413 -0.035538]
families and grids 14 7
                species        family  indicator  site_region
   Eriophorum vaginatum    Cyperaceae        9.0         3429
Calamagrostis canescens       Poaceae        9.0         3628
           Carex dioica    Cyperaceae        8.7         3429
      Solanum dulcamara    Solanaceae        8.6         3528
    Vaccinium oxycoccos     Ericaceae        8.8         3829
          Bidens cernua    Asteraceae        8.6         3628
  Ranunculus sceleratus Ranunculaceae        8.8         3628
      Rorippa palustris  Brassicaceae        8.6         3628
       Carex davalliana    Cyperaceae        8.8         3827
         Viola epipsila     Violaceae        8.6         4030
  Vaccinium microcarpum     Ericaceae        8.6         4030
         Juncus stygius     Juncaceae        9.0         4030
       Elatine triandra   Elatinaceae        9.0         3728
           Carex livida    Cyperaceae        9.0         4030
      Lythrum salicaria    Lythraceae        8.6         3628
        Mentha aquatica     Lamiaceae        8.8         3528
    Dryopteris cristata Polypodiaceae        8.6         3628
   Thysselinum palustre      Apiaceae        8.8         3728
omit band only (140, np.float64(0.4000690063592471))
omit exactly 9 (153, np.float64(0.5770348920677045))
omit exactly 9 and above (131, np.float64(0.454532897233684))
window upper, observed, expected, raw p, Bonferroni111 9.0 18 7.939 0.0001252 0.013902
window upper, observed, expected, raw p, Bonferroni111 8.9 15 6.075 0.0001414 0.015691
window upper, observed, expected, raw p, Bonferroni111 8.8 15 6.665 0.0005779 0.064151
window upper, observed, expected, raw p, Bonferroni111 9.7 7 2.467 0.0060457 0.671069
window upper, observed, expected, raw p, Bonferroni111 8.7 11 5.477 0.0117169 1.0
8.5-9 adjusted 0.013902
```
