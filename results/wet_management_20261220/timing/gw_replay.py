"""Replay groundwater affinity comparisons from anonymous FWL deletion moments."""
from pathlib import Path
import sys,numpy as np,pandas as pd
from scipy.stats import t
P=Path(__file__).resolve().parent
m=pd.read_csv(P/'gw_moments.csv');s=pd.read_csv(P/'gw_support.csv')
assert not m.duplicated(['sample','model','metric','country','deletion']).any()
for name,q in s.groupby('sample'):
 a=q[q.model=='baseline'].sort_values('country');b=q[q.model=='adjusted'].sort_values('country')
 np.testing.assert_array_equal(a[['species','obligate','sites','series','blocks']],b[['species','obligate','sites','series','blocks']])
rows=[]
for (spec,model,metric),q in m.groupby(['sample','model','metric']):
 z={}
 for c in ['UK','BE']:
  h=q[q.country==c].sort_values('deletion');n=len(h)-1
  assert h.deletion.tolist()==list(range(n+1))
  assert n==int(s[(s['sample']==spec)&(s.model==model)&(s.country==c)].blocks.iloc[0])
  v=(h.xy/h.xx).to_numpy();z[c]=(v[0],(n-1)*np.var(v[1:]),n-1)
 a,v,n=z['UK'];b,w,k=z['BE'];df=(v+w)**2/(v*v/n+w*w/k) if n and k and v+w>0 else np.nan
 for c,est,var,degrees in [('UK',a,v,n),('BE',b,w,k),('UK-BE',a-b,v+w,df)]:
  if np.isfinite(var) and var>0 and degrees>0:
   h=t.ppf(.975,degrees)*np.sqrt(var);p=2*t.sf(abs(est)/np.sqrt(var),degrees)
  else:h=p=np.nan
  rows.append([spec,model,metric,c,est,est-h,est+h,p])
q=pd.DataFrame(rows,columns='sample model metric contrast estimate lo hi p'.split())
if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(P/'gw_results.csv'),q,rtol=1e-6,atol=1e-7)
else:q.to_csv(P/'gw_results.csv',index=False)
print(q[(q.contrast=='UK-BE')&(q['sample'].str.startswith('exclude_H'))&(q['metric'].str.endswith('timing'))].round(4).to_string(index=False))
