import numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
import sys
controls='temp rain temp0 rain0 built built0 effort days start span years spring summer autumn'.split()
def read(c):
    a=pd.read_csv('UK_/'+c+'_exact.csv')
    b=pd.read_csv('UK_/'+c.lower()+'_rates.csv')
    x=a.merge(b[['j','sp']+controls],on=['j','sp'],validate='1:1').merge(pd.read_csv(c+'_water.csv'),on='j',validate='m:1')
    assert len(x)==len(a) and x.valid.min()>=0
    return x
def ci(theta,loo):
    n=len(loo)
    v=(n-1)*np.var(loo)
    h=t.ppf(.975,n-1)*v**.5
    return [theta,theta-h,theta+h,2*t.sf(abs(theta)/max(v**.5,1e-15),n-1),n,v]
def fit(x,features,models,store,tag,c):
    u=x.up.values
    cov=controls+(['light0'] if x.groupby('cell').light0.nunique().max()>1 else [])
    A=np.column_stack([x.change.values,(x.F.values[:,None]-7)*np.column_stack([u,x[cov].values,*features.values()])])
    keys=['y','up',*cov,*features]
    w=x.w.values
    ids=[pd.factorize(x[k])[0] for k in ['cell','j']]
    for step in range(4000):
        mx=0
        for ix in ids:
            n=np.bincount(ix,weights=w)
            for col in A.T:
                shift=np.bincount(ix,weights=col*w)/n
                mx=max(mx,abs(shift).max())
                col-=shift[ix]
        if mx<1.e-9:break
    assert mx<1.e-9
    B=x.block.values
    A*=np.sqrt(w[:,None])
    mats=np.array([A[B==b].T@A[B==b] for b in np.unique(B)])
    allm=mats.sum(0)
    def solve(M,k):
        D=M[np.ix_(k,k)]
        d=np.sqrt(np.maximum(D.diagonal(),1e-14))
        R=D/np.outer(d,d)
        if np.linalg.matrix_rank(R)<len(d):return np.full(len(d),np.nan)
        return np.linalg.solve(R,M[k,0]/d)/d
    out={}
    for label,extra in models.items():
        cols=['up',*cov,*extra]
        k=[keys.index(col) for col in cols]
        z=np.array([solve(allm,k)]+[solve(allm-m,k) for m in mats])
        for deletion,M in enumerate([allm]+[allm-m for m in mats]):
            u=k[0];v=k[1:]
            if not np.isfinite(z[deletion,0]):continue
            b=np.linalg.solve(M[np.ix_(v,v)],M[v,u])
            xx=M[u,u]-b@M[v,u]
            xy=M[u,0]-b@M[v,0]
            assert xx>0 and abs(xy/xx-z[deletion,0])<1e-5
            store.append([tag,c,label,deletion,xx,xy,len(mats)])
        out[label]=z[:,0]
        for var in extra:out[label+'_'+var]=z[:,cols.index(var)]
    return out
def reweight(x):
    x=x[x.groupby('cell').up.transform('nunique')==2].copy()
    n=x.groupby(['cell','up']).j.transform('size')
    x['w']=n.groupby(x.cell).transform('min')/n
    return x
def common(cond):
    a,b=[reweight(read(c).query(cond)) for c in ['BE','UK']]
    names=set(a.sp)&set(b.sp)
    return [s[s.sp.isin(names)].copy() for s in (a,b)]
