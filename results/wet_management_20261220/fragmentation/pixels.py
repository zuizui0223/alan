import sys
import numpy as np,pandas as pd,rasterio as rio
x=pd.concat([pd.read_csv('../'+c+'_private.csv').assign(c=c) for c in (sys.argv[1:] or ['UK','BE'])]).sort_values('lat').reset_index(drop=True)
x['i']=np.floor((60-x.lat)*4000).astype(int)
x['q']=np.floor(x.lon*4000).astype(int)
R=40
def read(y):
 a=np.full((len(x),2*R+1,2*R+1),255,np.uint8)
 for off,t in [(-40000,'010W'),(0,'000E')]:
    with rio.open(f'raw/{t}_{y}.tif') as f:
        for r in x[(x.q>=off-R)&(x.q<off+40000+R)].itertuples():
            j=r.q-off
            l=max(j-R,0);h=min(j+R+1,40000)
            a[r.Index,:,l-j+R:h-j+R]=f.read(1,window=((r.i-R,r.i+R+1),(l,h)))
 assert a.max()<255
 return a
if __name__=='__main__':
 for y in range(2000,2021,5):
    a=read(y);np.savez_compressed('raw/pix%d.npz'%y,z=a);print(y,flush=True)
