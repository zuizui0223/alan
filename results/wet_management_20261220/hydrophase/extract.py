"""Retrieve pinned GLAD annual/monthly rasters, extract local windows, discard raw tiles."""
import sys,hashlib,subprocess,os
from pathlib import Path
import numpy as np,pandas as pd,rasterio as rio
from concurrent.futures import ThreadPoolExecutor,as_completed
P=Path(__file__).resolve().parent
R=44
d=pd.concat([pd.read_csv(c+'_private.csv').assign(country=c) for c in ['UK','BE']],ignore_index=True)
d['i']=np.floor((60-d.lat)*4000).astype(int);d['x']=np.floor(d.lon*4000).astype(int)
d=d.sort_values(['i','x','country','j']).reset_index(drop=True)
sha={k:v for v,k in [line.split() for line in open('rasters.sha256')]}
def one(item):
    t,y,m=item;name=f'{t}_{y}'+(f'_{m:02}' if m else '')
    out=P/'layers'/f'{name}.npz'
    if out.exists():return name
    offset=-40000 if t=='010W' else 0
    sub=d[(d.x>=offset-R)&(d.x<offset+40000+R)]
    if m:
        path=f'months/{name}.tif';url=f'https://storage.googleapis.com/earthenginepartners-hansen/waterC2/individualMonthMaps/10deg/60N_{t}/{y}_{m:02}_percent.tif'
    else:
        path=f'raw/{name}.tif';url=f'https://storage.googleapis.com/earthenginepartners-hansen/waterC2/60N_{t}/{y}_percent.tif'
    raw=P/'raw'/f'{name}.tif'
    if not raw.exists():
        subprocess.run(['curl','-fsSL','--retry','4','--retry-delay','2',url,'-o',str(raw)+'.tmp'],check=True)
        os.replace(str(raw)+'.tmp',raw)
    with raw.open('rb') as f: actual=hashlib.file_digest(f,'sha256').hexdigest()
    assert actual==sha[path],(name,actual,sha[path])
    arr=np.full((len(sub),2*R+1,2*R+1),255,np.uint8)
    with rio.Env(GDAL_CACHEMAX=32*1024*1024):
        with rio.open(raw) as ds:
            assert ds.shape==(40000,40000) and ds.bounds.left==offset/4000 and ds.bounds.top==60
            for k,r in enumerate(sub.itertuples()):
                j=r.x-offset;l=max(j-R,0);h=min(j+R+1,40000)
                arr[k,:,l-j+R:h-j+R]=ds.read(1,window=((r.i-R,r.i+R+1),(l,h)))
    np.savez_compressed(str(out)+'.tmp.npz',idx=sub.index.to_numpy(),values=arr)
    os.replace(str(out)+'.tmp.npz',out);raw.unlink()
    return name
if __name__=='__main__':
    d[['country','j']].assign(dx=111320*.00025*np.cos(np.radians(d.lat)),dy=111320*.00025).to_csv(P/'site_index.csv',index=False)
    items=[(t,y,m) for y in [*range(1999,2006),*range(2017,2024)] for m in [0,4,5,6,7,8,9] for t in ['000E','010W']]
    errors=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        fs={pool.submit(one,i):i for i in items}
        for n,f in enumerate(as_completed(fs),1):
            try:print(n,len(items),f.result(),flush=True)
            except Exception as e: print('FAIL',fs[f],repr(e),flush=True);errors.append(fs[f])
    if errors: raise RuntimeError(errors)
