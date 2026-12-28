import numpy as np,pandas as pd
from scipy.ndimage import label
from pixels import read,x,R
early,late=read(2000),read(2020)
rows=[]
for r in x.itertuples():
    dx=111320*.00025*np.cos(np.radians(r.lat))
    dy=111320*.00025
    off=np.arange(-R,R+1)
    mask=(abs(dx*off[None,:])<=500)&(abs(dy*off[:,None])<=500)
    ha=dx*dy/10000
    a,b=early[r.Index],late[r.Index]
    def measure(lo,hi):
        source=(a>=lo)&(a<=hi); end=(b>=lo)&(b<=hi)
        u,nu=label(source,np.ones((3,3))); v,nv=label(end,np.ones((3,3)))
        split=0
        for i in np.unique(u[mask & source]):
            inside=(u==i)&mask
            counts=np.bincount(v[inside],minlength=nv+1)[1:]
            split+=int((counts>=2).sum()>=2)
        return [(source&mask).sum()*ha,(source&~end&mask).sum()*ha,(~source&end&mask).sum()*ha,split]
    rows.append([r.c,r.j,*measure(112,148),*measure(100,148)])
pd.DataFrame(rows,columns='country j veg0 vegloss veggain split wide0 wideloss widegain widesplit'.split()).to_csv('fragment_'+'_'.join(x.c.unique())+'.csv',index=False)
