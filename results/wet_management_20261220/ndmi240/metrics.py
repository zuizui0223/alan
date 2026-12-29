"""Summarize fixed baseline local pixels from locally extracted NDMI COG windows.
No coordinate transfer. 30m grid in EPSG:3035, code 0..250 -> -1..1.
"""
from pathlib import Path
import numpy as np,pandas as pd
from rasterio.warp import transform
P=Path(__file__).resolve().parent
R=17;SIDE=35;GRID=30
def make_masks():
    p=pd.concat([pd.read_csv(c+'_private.csv').assign(country=c) for c in ['UK','BE']],ignore_index=True)
    idx=pd.read_csv(P/'site_index.csv');assert idx.equals(p[['country','j']])
    x,y=transform('EPSG:4326','EPSG:3035',p.lon.tolist(),p.lat.tolist());x=np.array(x);y=np.array(y)
    rr=np.floor((5501000-y)/30).astype(int);cc=np.floor((x-900000)/30).astype(int)
    rows=rr[:,None,None]+np.arange(-R,R+1)[None,:,None];cols=cc[:,None,None]+np.arange(-R,R+1)[None,None,:]
    X,Y=np.broadcast_arrays(900000+30*(cols+.5),5501000-30*(rows+.5))
    loc=(abs(X-x[:,None,None])<=500)&(abs(Y-y[:,None,None])<=500)
    lon,lat=transform('EPSG:3035','EPSG:4326',X.ravel().tolist(),Y.ravel().tolist())
    lon=np.array(lon).reshape(X.shape);lat=np.array(lat).reshape(Y.shape)
    dr=np.floor((60-lat)*4000).astype(int)-np.floor((60-p.lat.to_numpy())*4000).astype(int)[:,None,None]
    dc=np.floor(lon*4000).astype(int)-np.floor(p.lon.to_numpy()*4000).astype(int)[:,None,None]
    wet0=np.zeros(loc.shape,bool);wet1=wet0.copy();dry=wet0.copy()
    for c,g in p.groupby('country'):
        z=np.load('ctx/patch_mask_'+c+'.npz');side=int(z['side']);lookup={j:i for i,j in enumerate(z['j'])}
        i=np.array([lookup[j] for j in g.j]);a=dr[g.index]+side//2;b=dc[g.index]+side//2
        within=(a>=0)&(a<side)&(b>=0)&(b<side)
        a=np.clip(a,0,side-1);b=np.clip(b,0,side-1)
        for name,out in [('main0',wet0),('main1',wet1)]:
            U=np.unpackbits(z[name][i],axis=1,count=side*side).reshape(-1,side,side)
            out[g.index]=U[np.arange(len(g))[:,None,None],a,b].astype(bool)&within
    # fixed baseline mask excluding initial permanent water (annual mean >=90 over valid years).
    h=pd.read_csv('hydrophase/site_index.csv');lookup={(c,j):i for i,(c,j) in enumerate(zip(h.country,h.j))}
    A=np.load('hydrophase/annual.npy',mmap_mode='r');q=A.shape[-1]//2
    for i,r in enumerate(p.itertuples()):
        a=dr[i]+q;b=dc[i]+q;within=(a>=0)&(a<2*q+1)&(b>=0)&(b<2*q+1);v=A[lookup[(r.country,r.j)],:7][:,np.clip(a,0,2*q),np.clip(b,0,2*q)]
        good=v<=100;count=good.sum(0);mean=np.divide(np.where(good,v,0).sum(0),count,out=np.full(count.shape,np.nan),where=count>0)
        dry[i]=(count>=5)&(mean<90)&within
    return {'local':loc,'nonperm':loc&dry,'wetveg':loc&dry&wet0,'persistent':loc&dry&wet0&wet1}
def read_layers(index):
    fs=sorted(P.glob(index+'_[0-9][0-9][0-9][0-9]_[0-9][0-9].npz'))
    layers={}
    for f in fs:
        z=np.load(f);v=z['values'];assert v.shape==(3059,SIDE,SIDE)
        layers[int(z['year']),int(z['month'])]=v
    return layers
def main():
    import sys
    p=pd.read_csv(P/'site_index.csv')
    masks=make_masks()
    data=read_layers('ndwi.gao')
    specs={'matched5':([2000,2001,2003,2004,2005],[2017,2018,2020,2021,2022]),'endpoint':([2000],[2022])}
    rows=[];source=[]
    for name,(early,late) in specs.items():
        if not all((y,m) in data for y in early+late for m in [3,5,7]):
            print('incomplete',name,flush=True);continue
        for mask,M in masks.items():
            for season,months in [('spring',[3]),('mayjun',[5]),('julaug',[7]),('summer',[5,7]),('full',[3,5,7])]:
                arr=[];ns=[]
                for years in [early,late]:
                    vs=np.stack([data[y,m] for y in years for m in months])
                    ok=(vs<=250)&M[None,:,:,:]
                    k=ok.sum(0)
                    mean=np.divide(np.where(ok,vs,0).sum(0),k,out=np.full(k.shape,np.nan),where=k>0)
                    arr.append((mean.astype(np.float32)-125)/125)
                    ns.append(k>=int(np.ceil(len(years)*len(months)/2)))
                common=ns[0]&ns[1]&M
                n=common.sum((1,2));nbase=M.sum((1,2))
                z=[]
                for a in arr:
                    z.append(np.divide(np.where(common,a,0).sum((1,2)),n,out=np.full(len(n),np.nan),where=n>0))
                for i,r in enumerate(p.itertuples()):rows.append([r.country,r.j,name,mask,season,nbase[i],n[i],z[0][i],z[1][i]])
    pd.DataFrame(rows,columns='country j period mask season base_pixels common_pixels ndmi0 ndmi1'.split()).to_csv(P/'site_metrics.csv',index=False)
if __name__=='__main__':main()
