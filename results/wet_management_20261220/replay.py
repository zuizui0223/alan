from pathlib import Path
import sys,pandas as pd,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
q=pd.read_csv(p/'moments.csv')
assert not q.duplicated(['sample','country','model','deletion']).any()
assert (q.xx>0).all()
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
for sample,f in q.groupby('sample',sort=False):
    D={}
    for (model,c),g in f.groupby(['model','country'],sort=False):
        g=g.sort_values('deletion')
        if len(g)!=1+g.regions.iloc[0]:continue
        D[model,c]=(g.xy/g.xx).values
    for model in f.model.unique():
        if not all((model,c) in D for c in ['BE','UK']):continue
        rows.append([sample,model,'level',*diff(D[model,'BE'],D[model,'UK'])])
        for ref in ['base','water']:
            if model in ['base','water'] or (model=='alone' and ref=='water'):continue
            rows.append([sample,model,'vs_'+ref,*diff(*[D[model,c]-D[ref,c] for c in ['BE','UK']])])
z=pd.DataFrame(rows,columns='sample model comparison BE BE_lo BE_hi UK UK_lo UK_hi gap lo hi p drop_min drop_max'.split())
assert abs(z.query("sample=='vegetation' and model=='base'").iloc[0].gap+2.02052933147)<1.e-6
if '--check' in sys.argv:
    pd.testing.assert_frame_equal(pd.read_csv(p/'effects.csv'),z,atol=1e-7,rtol=1e-7)
    print('Recomputed coefficients and paired regional jackknife contrasts passed:',len(z))
else:z.to_csv(p/'effects.csv',index=False)
print(z[z['sample'].isin(['vegetation','gw5','all5','joint5all5']) & (z.comparison!='vs_base')][['sample','model','comparison','gap','lo','hi','p']].round(4).to_string(index=False))
