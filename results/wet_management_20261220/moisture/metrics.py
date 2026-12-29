"""TerraClimate v1.1 monthly soil water balance + GLAD surface-water; regional proxy, not root-zone moisture observations."""
from pathlib import Path
import sys
import numpy as np,pandas as pd,rasterio
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'hydrophase'))
from metrics import seasonal,years,d,v,side
def climate():
    loc=pd.concat([pd.read_csv(f'{c}_private.csv').assign(country=c) for c in ['UK','BE']])
    p=d.merge(loc[['country','j','lat','lon']],on=['country','j'],validate='1:1')
    assert len(p)==len(d)
    data={}
    for var in ['soil','tmin','tmax']:
        a=[]
        for y in years:
            with rasterio.open(P/f'{var}_{y}.nc') as f:
                tags=f.tags();assert tags['NC_GLOBAL#version']=='v1.1' and f.count==12
                row,col=rasterio.transform.rowcol(f.transform,p.lon,p.lat)
                assert min(row)>=0 and max(row)<f.height and min(col)>=0 and max(col)<f.width
                arr=f.read(masked=True).astype(float).filled(np.nan)*np.array(f.scales)[:,None,None]+np.array(f.offsets)[:,None,None]
                a.append(arr[:,row,col].T)
        data[var]=np.stack(a,axis=1)
    np.savez_compressed(P/'climate_anonymous.npz',**data)
    data['grid']=np.array(row)*f.width+np.array(col)
    np.save(P/'grid.npy',data['grid'])
    return data
def common_metrics(m,h,soil,temp,threshold,T,thermal=True,minyear=1):
    # Same pixels with paired Apr–Sep calendar-month support as preceding analysis.
    a=m[:,:,:,h].astype(float); valid=a<=100; den=valid.sum(1)
    good=(den>=minyear).all((0,1))
    if not good.any():return [0]+[np.nan]*8
    valid=valid[:,:,:,good]; a=a[:,:,:,good]; den=den[:,:,good]
    wet=(a>=50)&valid
    moist=(soil>=threshold).reshape(2,7,6,1)
    warm=(temp>=T).reshape(2,7,6,1) if thermal else np.ones((2,7,6,1),bool)
    # Months expected to be thermally and hydrologically suitable; soil-only, surface-only,
    # union and conditional soil-moist proportion after May in observed dry pixel-months.
    union=((wet|moist)&warm&valid).sum(1)/den
    surface=(wet&warm).sum(1)/den
    dry=valid&~wet
    # dry conditional ratio averaged by era; same paired pixel pool; not a duration.
    # Exclude pixels lacking any spring wet evidence in BOTH eras.
    spring=wet[:,:,:2].any((1,2)).all(0)
    dr=dry[:,:,2:,spring]; mm=(moist&warm)[:,:,2:,:]
    count=dr.sum((1,2,3)); retain=(dr&mm).sum((1,2,3))
    frac=np.divide(retain,count,out=np.full(2,np.nan),where=count>0)
    return [good.sum(),*union.sum(1).mean(1),*surface.sum(1).mean(1),*frac,*count]
def main():
    z=np.load(P/'climate_anonymous.npz') if '--reuse-climate' in sys.argv else climate();A=np.load('hydrophase/annual.npy',mmap_mode='r');M=np.load('hydrophase/monthly.npy',mmap_mode='r')
    rows=[];soil=z['soil'];temp=(z['tmin']+z['tmax'])/2
    specs=[('main',.7,5,True,1),('soil50',.5,5,True,1),('soil85',.85,5,True,1),('temp10',.7,10,True,1),('no_temp',.7,5,False,1),('two_years',.7,5,True,2)]
    for i,r in enumerate(d.itertuples()):
        mask=(abs(v[None,:]*r.dx)<=500)&(abs(v[:,None]*r.dy)<=500)
        s0=soil[i];t0=temp[i]; ref=np.median(s0[:7,:3])
        m,h,*_=seasonal(A[i],M[i],mask)
        for name,f,T,thermal,minyear in specs:
            if not(np.isfinite(s0).all() and np.isfinite(t0).all() and ref>0):
                rows.append([r.country,r.j,name,len(h[h]),0,*[np.nan]*14]);continue
            s=s0[:,3:9];t=t0[:,3:9]
            moist=s>=ref*f; warm=t>=T if thermal else np.ones(t.shape,bool)
            w=(moist&warm).reshape(2,7,6)
            soilmonths=w.sum(2).mean(1);early=w[:,:,:3].sum(2).mean(1);late=w[:,:,3:].sum(2).mean(1)
            vals=common_metrics(m,h,s,t,ref*f,T,thermal,minyear) if h.any() else [0]+[np.nan]*8
            rows.append([r.country,r.j,name,int(h.sum()),*vals,*soilmonths,*early,*late])
    cols='country j variant baseline_pixels common_pixels union0 union1 surface0 surface1 retain0 retain1 dry_count0 dry_count1 soil0 soil1 earlysoil0 earlysoil1 latesoil0 latesoil1'.split()
    a=pd.DataFrame(rows,columns=cols)
    for c,g in a.groupby('country'):g.to_csv(P/f'{c}_moisture.csv',index=False)
    print(a.groupby(['country','variant']).agg(n=('soil0','count'),union=('union0','count'),retain=('retain0','count')).to_string())
if __name__=='__main__':main()
