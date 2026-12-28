from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import t
P=Path(__file__).resolve().parent
m=pd.read_csv(P/'moments.csv')
s=pd.read_csv(P/'support.csv')
assert not m.duplicated(['sample','light','country','deletion','term']).any()
rows=[]
for (sample,light,term),g in m.groupby(['sample','light','term']):
    result={}
    for c,h in g.groupby('country'):
        n=int(s.loc[(s['sample']==sample)&(s.country==c),'blocks'].iloc[0])
        h=h.sort_values('deletion')
        assert h.deletion.tolist()==list(range(n+1))
        b=(h.xy/h.xx).to_numpy()
        v=(n-1)*np.var(b[1:])
        result[c]=(b[0],v,n-1)
    a,v,n=result['UK'];b,w,k=result['BE']
    df=(v+w)**2/(v*v/n+w*w/k)
    for name,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('mean',(a+b)/2,(v+w)/4,df),('UK-BE',a-b,v+w,df)]:
        if var>0 and np.isfinite(est):
            h=t.ppf(.975,degrees)*np.sqrt(var)
            p=2*t.sf(abs(est)/np.sqrt(var),degrees)
        else:h=p=np.nan
        rows.append([sample,light,term,name,est,est-h,est+h,p])
z=pd.DataFrame(rows,columns='sample light term contrast estimate lo hi p'.split())
# Four preselected dose specifications: loss and drying fractions, averaged
# across countries, under each light definition. Other rows are sensitivity results.
z['holm_primary']=np.nan
for term in ['spread_overlap','F_overlap']:
    h=z[(z.term==term)&(z.contrast=='mean')&z['sample'].isin(['loss_fraction','dry_fraction'])].dropna(subset=['p']).sort_values('p')
    z.loc[h.index,'holm_primary']=np.minimum(1,np.maximum.accumulate(h.p.values*np.arange(len(h),0,-1)))
z['holm_area_gap']=np.nan
for term in ['spread_overlap','F_overlap']:
    h=z[(z.term==term)&(z.contrast=='UK-BE')&z['sample'].isin(['loss_area','dry_area'])].dropna(subset=['p']).sort_values('p')
    z.loc[h.index,'holm_area_gap']=np.minimum(1,np.maximum.accumulate(h.p.values*np.arange(len(h),0,-1)))
o=pd.read_csv(P/'omit.csv')
assert not o.duplicated(['sample','light','country','omitted']).any()
o['estimate']=o.xy/o.xx
p=o.pivot(index=['sample','light','omitted'],columns='country',values='estimate').reset_index()
p['gap']=p.UK-p.BE
p['mean']=(p.UK+p.BE)/2
p.columns.name=None
for filename,table in [('results',z),('species_omission',p)]:
    if '--check' in sys.argv:
        pd.testing.assert_frame_equal(pd.read_csv(P/(filename+'.csv')),table,atol=1e-7,rtol=1e-7)
    else:
        table.to_csv(P/(filename+'.csv'),index=False)
print(z[(z.term=='spread_overlap') & (z.contrast.isin(['UK','BE','mean']))].round(3).to_string(index=False))
print('Dose-response contrasts passed',len(z))
