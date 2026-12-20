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
tr=pd.read_csv(p/'traits.csv')
s=pd.read_csv(p/'support.csv')
for sample,g in s.groupby('sample'):
    names=set(tr.loc[tr[sample.split('_')[1]],'sp'])
    assert all(set(a.split('|'))==names for a in g.taxa)
    for model in ['base','full']:
        d={}
        for c in ['BE','UK']:
            h=q[(q['sample']==sample)&(q.country==c)&(q.model==model)].sort_values('deletion')
            n=int(g.loc[g.country==c,'blocks'].iloc[0])
            if h.deletion.tolist()==list(range(n+1)):d[c]=(h.xy/h.xx).values
        if len(d)==2:rows.append([sample,model,*diff(d['BE'],d['UK'])])
z=pd.DataFrame(rows,columns='sample model BE BE_lo BE_hi UK UK_lo UK_hi gap lo hi p drop_min drop_max'.split())
o=pd.read_csv(p/'omit.csv')
o['retained']=o.xx/o.country.map(q.query("sample=='grass10_sedge' and model=='full' and deletion==0").set_index('country').xx)
a=o.pivot(index='omitted',columns='country',values='beta')
a.columns.name=None
a['gap']=a.UK-a.BE
a['UK_retained']=o[o.country=='UK'].set_index('omitted').retained
assert len(a)==6 and len(z.query("sample=='grass10_sedge' and model=='full'"))==1
for name,x in [('effects',z),('influence',a.reset_index())]:
 if '--check' in sys.argv:pd.testing.assert_frame_equal(pd.read_csv(p/(name+'.csv')),x,atol=1e-7,rtol=1e-7)
 else:x.to_csv(p/(name+'.csv'),index=False)
print(z[z.model=='full'].round(3).to_string(index=False))
print(a)
print('Matched habitat contrasts passed',len(z))
