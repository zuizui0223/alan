"""Seasonal water timing, on the exact pre-existing seasonal-water pixel pool.
Monthly open-water detection is a hydrological proxy, not soil moisture or clonal activity."""
from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
R=44
d=pd.read_csv(P/'site_index.csv')
years=[*range(1999,2006),*range(2017,2024)]
v=np.arange(-R,R+1);side=len(v)
def make_array():
    A=np.lib.format.open_memmap(P/'annual.npy',mode='w+',dtype='uint8',shape=(len(d),14,side,side))
    M=np.lib.format.open_memmap(P/'monthly.npy',mode='w+',dtype='uint8',shape=(len(d),14,6,side,side))
    for yi,y in enumerate(years):
        for m in [0,4,5,6,7,8,9]:
            tgt=A[:,yi] if m==0 else M[:,yi,m-4]
            tgt[:]=255
            for t in ['000E','010W']:
                f=P/'layers'/(f'{t}_{y}'+(f'_{m:02}' if m else '')+'.npz')
                z=np.load(f);i=z['idx'];a=z['values']
                tgt[i]=np.minimum(tgt[i],a)
        print('assembled',y,flush=True)
    return A,M
def avg(a):
    return np.where(a<=100,a,0).sum(0)/np.maximum((a<=100).sum(0),1)
def seasonal(a,m,mask):
    valid=((a[:7]<=100).sum(0)>=5)&((a[7:]<=100).sum(0)>=5)
    start,end=avg(a[:7]),avg(a[7:])
    m=m.copy().reshape(2,7,6,side,side)
    use=(m[:,:,:,mask]<=100).mean(-1)>=.8;m[~use]=255
    wet=(m>=50)&(m<=100);dry=m<50
    rep=(wet[0].any(1)&dry[0].any(1)).sum(0)>=2
    mw=wet.sum((1,2));mn=(wet|dry).sum((1,2))
    repeated=((wet[0].sum(0)>=2)&((wet[1]|dry[1]).sum(0)>=2)).any(0)
    ok=valid&(mn.min(0)>=8)
    s=(start>=10)&(start<90)&ok&rep&repeated&mask
    allwater=(start>=10)&ok&mask
    return m,s,allwater,ok[mask].mean(),use[0].sum(),use[1].sum(),((s)&(start-end>=20)).sum(),((s)&(end<5)&(mw[1]==0)).sum()
def longest(w):
    run=np.zeros(w.shape[1:],np.int16);best=run.copy()
    for i in range(w.shape[0]):
        run=(run+1)*w[i];best=np.maximum(best,run)
    return best
def onset(w):
    # Month of first dry classification following Apr/May wet;
    # a right-censored wet run at window end is assigned the next boundary.
    n=w.shape[0];first=np.argmax(w,axis=0);eligible=w[:2].any(0)
    after=(np.arange(n)[:,None]>first[None,:])&~w
    k=np.where(after.any(0),after.argmax(0),n)
    return k+4,eligible
# Primary thresholds: >=1 observations per calendar month each era, all six months,
# >50% of baseline seasonal pixels at site. Other definitions fixed before model fit.
SPECS=[('main',6,1,50,'seasonal'),('two_years',6,2,50,'seasonal'),('apr_aug',5,1,50,'seasonal'),
       ('threshold25',6,1,25,'seasonal'),('threshold75',6,1,75,'seasonal'),('all_water',6,1,50,'allwater'),('partial_months',6,1,50,'seasonal')]
def calc(m,h,n,minimum,thr,partial=False):
    # fixed baseline water pixels, same area in both periods; no missing month interpolation.
    part=m[:,:,:n,h].astype(float)
    valid=part<=100;den=valid.sum(1)
    common=(den>=minimum).all(0)
    if partial:
        good=common.sum(0)>=4
        if not good.any():return [0,0]+[np.nan]*8
        p=((part>=thr)&valid).sum(1)[:,:,good]/np.maximum(den[:,:,good],1)
        use=common[:,good];hp=((p*use).sum(1)*n/use.sum(0)).mean(1)
        return [good.sum(),0,*hp,*[np.nan]*6]
    good=(den>=minimum).all((0,1))
    if not good.any():return [0,0]+[np.nan]*8
    p=((part>=thr)&valid).sum(1)[:,:,good]/den[:,:,good]
    w=p>=.5
    hp=p.sum(1).mean(1);long=np.array([longest(w[k]).mean() for k in [0,1]])
    o=[onset(w[k]) for k in [0,1]]
    both=o[0][1]&o[1][1]
    early=np.array([o[k][0][both].mean() if both.any() else np.nan for k in [0,1]])
    # spring-wet bias: presence in early era but not late, report separately
    return [good.sum(),both.sum(),*hp,*long,*early,((o[0][1])&~o[1][1]).mean(),float((w[0].any(0)&~w[1].any(0)).mean())]
def main():
    import sys
    A,M=(np.load(P/'annual.npy',mmap_mode='r'),np.load(P/'monthly.npy',mmap_mode='r')) if '--reuse' in sys.argv else make_array()
    prev={c:pd.read_csv(c+'_water.csv').set_index('j') for c in ['UK','BE']}
    rows=[]
    for r in d.itertuples():
        dx=r.dx;dy=r.dy;ha=dx*dy/1e4
        mask=(abs(v[None,:]*dx)<=500)&(abs(v[:,None]*dy)<=500)
        m,s,allwater,valid,ma,mb,sdry,sloss=seasonal(A[r.Index],M[r.Index],mask)
        pr=prev[r.country].loc[r.j]
        assert np.allclose([s.sum()*ha,sdry*ha,sloss*ha,valid,ma,mb],[pr.s0,pr.sdry,pr.sloss,pr.valid,pr.months_a,pr.months_b]),(r.country,r.j)
        for name,n,minimum,thr,typ in SPECS:
            h=s if typ=='seasonal' else allwater
            vals=calc(m,h,n,minimum,thr,partial=name=='partial_months') if h.any() else [0,0]+[np.nan]*8
            rows.append([r.country,r.j,name,int(h.sum()),ha,*vals])
    cols='country j variant baseline_pixels pixel_ha common_pixels onset_pixels hydro0 hydro1 persist0 persist1 onset0 onset1 lost_spring lost_all'.split()
    z=pd.DataFrame(rows,columns=cols)
    for c,g in z.groupby('country'):
        g.to_csv(P/f'{c}_phenology.csv',index=False)
        print(c,len(g),'prior s0/sdry/sloss/coverage matched exactly',flush=True)
    # Independent analytic examples: complete wet summer and first dry in June.
    w=np.array([[1,1],[1,1],[0,1],[0,1],[0,1],[0,1]],bool)
    assert longest(w).tolist()==[2,6] and onset(w)[0].tolist()==[6,10]
if __name__=='__main__':main()
