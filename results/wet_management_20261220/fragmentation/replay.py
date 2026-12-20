import pandas as pd,numpy as np
from scipy.stats import t
from pathlib import Path
import sys
p=Path(__file__).resolve().parent
rows=[]
for sample,g in pd.read_csv(p/'moments.csv').groupby('sample'):
 results={}
 for c,h in g.groupby('country'):
  h=h.sort_values('deletion');b=(h.xy/h.xx).values
  n=len(b)-1;v=(n-1)*np.var(b[1:]);results[c]=(b[0],v,n-1)
 a,v,m=results['UK'];b,w,n=results['BE'];df=(v+w)**2/(v*v/m+w*w/n)
 for label,mu,var,d in [('UK',a,v,m),('BE',b,w,n),('mean',(a+b)/2,(v+w)/4,df),('UK-BE',a-b,v+w,df)]:
  err=t.ppf(.975,d)*np.sqrt(var)
  rows.append([sample,label,mu,mu-err,mu+err,2*t.sf(abs(mu)/np.sqrt(var),d)])
z=pd.DataFrame(rows,columns='sample contrast estimate lo hi p'.split())
if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(p/'results.csv'),z)
else:z.to_csv(p/'results.csv',index=False)
print(z.round(3).to_string(index=False))
