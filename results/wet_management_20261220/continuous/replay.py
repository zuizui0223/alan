from pathlib import Path
import sys,pandas as pd,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
def side(b):
    n=len(b)-1
    v=(n-1)*np.var(b[1:])
    h=t.ppf(.975,n-1)*np.sqrt(v)
    return [b[0],b[0]-h,b[0]+h],n,v
def diff(x,y):
    a,m,v=side(x);b,n,w=side(y)
    se=(v+w)**.5
    df=(v+w)**2/(v*v/(m-1)+w*w/(n-1))
    delta=y[0]-x[0];h=t.ppf(.975,df)*se
    left=np.r_[y[0]-x[1:],y[1:]-x[0]]
    return [*a,*b,delta,delta-h,delta+h,2*t.sf(abs(delta/se),df),left.min(),left.max()]
rows=[]
from scipy.stats import chi2
q=pd.read_csv(p/'coeff.csv')
s=pd.read_csv(p/'support.csv')
o=pd.read_csv(p/'omit.csv')
traits=['offspring','spread','height']
tests=[];influence=[]
for tag,g in q.groupby('sample',sort=False):
    D=[]
    for c in ['BE','UK']:
        h=g[g.country==c].sort_values('deletion').copy()
        n=int(s[(s['sample']==tag)&(s.country==c)].blocks.iloc[0])
        assert h.deletion.tolist()==list(range(n+1))
        h['change']=h.adjusted-h.baseline
        h['continuous']=h.adjusted-h['flags']
        D.append(h)
    for k in ['baseline','flags','adjusted','change','continuous']+traits:
        x,y=[h[k].values for h in D]
        r=diff(x,y)
        mean=diff(-x/2,y/2)[6:10]
        rows.append([tag,k,*r,*mean])
        if tag in ['all','rh_only','rhizome'] and k in traits+['adjusted']:
            a=o[o['sample']==tag].pivot(index='sp',columns='country',values=k)
            assert len(a)==(29 if tag=='rhizome' else 61)
            influence.extend([[tag,k,sp,row.UK-row.BE,(row.UK+row.BE)/2] for sp,row in a.iterrows()])
    x,y=[h[traits].values for h in D]
    V=sum((len(b)-2)*np.cov(b[1:].T,ddof=0) for b in [x,y])
    d=y[0]-x[0];W=d@np.linalg.solve(V,d)
    tests.append([tag,W,chi2.sf(W,3)])
z=pd.DataFrame(rows,columns='sample term BE BE_lo BE_hi UK UK_lo UK_hi gap lo hi p drop_min drop_max mean mean_lo mean_hi mean_p'.split())
j=pd.DataFrame(tests,columns=['sample','Wald','asymptotic_p'])
l=pd.DataFrame(influence,columns=['sample','term','omitted','gap','mean'])
for tag in ["all","rh_only","rhizome"]:
  for col in ["p","mean_p"]:
    h=z[(z["sample"]==tag)&z.term.isin(traits)].sort_values(col)
    z.loc[h.index,"holm_"+col]=np.minimum(1,np.maximum.accumulate(h[col].values*[3,2,1]))
assert len(l)==604 and len(s)==22
for name,a in [('effects',z),('joint',j),('influence',l)]:
 if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(p/(name+'.csv')),a,atol=1e-7,rtol=1e-7)
 else:a.to_csv(p/(name+'.csv'),index=False)
print(z.query("sample=='all' or term=='spread'").round(3).to_string(index=False))
print(j.round(3))
print(l.groupby(['sample','term'])[['gap','mean']].agg(['min','max']))
print('Continuous trait tests passed',len(z))
