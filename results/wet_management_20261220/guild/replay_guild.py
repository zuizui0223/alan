from pathlib import Path
import sys,pandas as pd,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
q=pd.read_csv(p/'moments.csv')
assert not q.duplicated(['sample','guild','country','model','deletion']).any()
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
support=pd.read_csv(p/'support.csv')
for sample,f in q.groupby('sample',sort=False):
    for m,g in f.groupby('model',sort=False):
        D={}
        for (group,c),h in g.groupby(['guild','country']):
            h=h.set_index('deletion').sort_index()
            if len(h)!=1+h.regions.iloc[0] or 0 not in h.index:
                assert (sample,group,c)==("all5","wind","UK")
                continue
            D[group,c]=h.xy/h.xx
        for group in ['insect','wind']:
            if all((group,c) in D for c in ['BE','UK']):
                rows.append([sample,m,group,*diff(*[D[group,c].values for c in ['BE','UK']])])
        if len(D)==4:
            pair=[]
            for c in ['BE','UK']:
                a,b=D['insect',c],D['wind',c]
                idx=a.index.union(b.index)
                pair.append((a.reindex(idx,fill_value=a[0])-b.reindex(idx,fill_value=b[0])).values)
            rows.append([sample,m,'insect_minus_wind',*diff(*pair)])
z=pd.DataFrame(rows,columns='sample model guild BE BE_lo BE_hi UK UK_lo UK_hi gap lo hi p drop_min drop_max'.split())
assert np.allclose(z.gap,z.UK-z.BE)
pr=z.query("sample=='grass10' and model=='full' and guild!='insect_minus_wind'").sort_values('p')
assert len(pr)==2
z.loc[pr.index,'holm']=np.minimum(1,np.maximum.accumulate(pr.p.values*[2,1]))
o=pd.read_csv(p/'omit.csv').pivot(index=['guild','omitted'],columns='country',values='beta')
o['gap']=o.UK-o.BE
assert len(o)==support.query("sample=='grass10' and country=='UK'").species.sum()
print(o.groupby(level=0).gap.agg(['count','min','max']))
if '--check' in sys.argv:
    pd.testing.assert_frame_equal(pd.read_csv(p/'effects.csv'),z,atol=1e-7,rtol=1e-7)
    print('Guild regional contrasts passed',len(z))
else:z.to_csv(p/'effects.csv',index=False)
print(z.query("model=='full' or sample=='grass10'").round(4).to_string(index=False))
