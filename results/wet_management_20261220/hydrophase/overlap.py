"""Exposure overlap: weighted, within original species/block/light strata, delete-block inference."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'full_context'))
from fit import join,balance
import numpy as np,pandas as pd
from scipy.stats import t
P=Path(__file__).resolve().parent
rows=[];deletions=[]
for grazing in [True,False]:
    for metric in ['hydro','persist','onset']:
        samples={}
        for c in ['UK','BE']:
            x=join(c)
            if grazing:x=x.query('grass10n>=2')
            z=pd.read_csv(P/f'{c}_phenology.csv').query("variant=='main'").drop(columns=['country','variant'])
            x=x.merge(z,on='j',validate='m:1')
            keep=(x.baseline_pixels>0)&(x.common_pixels>=.5*x.baseline_pixels)&x[metric+'0'].notna()&x[metric+'1'].notna()
            if metric=='onset':keep&=x.onset_pixels>=.25*x.baseline_pixels
            samples[c]=balance(x[keep])
        while True:
            common=set.intersection(*(set(x.sp) for x in samples.values()))
            samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
            if all(set(x.sp)==common for x in samples.values()):break
        for kind in ['months','fraction_shortening']:
            z={}
            for c,x in samples.items():
                d=x[metric+'0']-x[metric+'1']
                y=d if kind=='months' else d.gt(0).astype(float)
                x=x.assign(value=y,weighted=y*x.w)
                def diff(v):
                    h=v.groupby('up')[['weighted','w']].sum()
                    if len(h)<2:return np.nan
                    q=h.weighted/h.w;return q.loc[1]-q.loc[0]
                vals=np.array([diff(x)]+[diff(x[x.block!=b]) for b in x.block.unique()])
                n=len(vals)-1;z[c]=(vals[0],(n-1)*np.var(vals[1:]),n-1)
                deletions.extend([[grazing,metric,kind,c,i,a] for i,a in enumerate(vals)])
            a,v,n=z['UK'];b,w,k=z['BE'];df=(v+w)**2/(v*v/n+w*w/k)
            for c,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df)]:
                h=t.ppf(.975,degrees)*np.sqrt(var);p=2*t.sf(abs(est)/np.sqrt(var),degrees)
                rows.append([grazing,metric,kind,c,est,est-h,est+h,p])
pd.DataFrame(rows,columns='grazing metric kind contrast estimate lo hi p'.split()).to_csv(P/'overlap.csv',index=False)
pd.DataFrame(deletions,columns='grazing metric kind country deletion estimate'.split()).to_csv(P/'overlap_deletions.csv',index=False)
