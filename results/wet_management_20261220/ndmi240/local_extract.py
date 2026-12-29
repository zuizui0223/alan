"""Local join ONLY. Never connects to an external server."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from rasterio.warp import transform
P=Path(__file__).resolve().parent
p=pd.concat([pd.read_csv(c+'_private.csv').assign(country=c) for c in ['UK','BE']],ignore_index=True)
p[['country','j']].to_csv(P/'site_index.csv',index=False)
x,y=transform('EPSG:4326','EPSG:3035',p.lon.tolist(),p.lat.tolist());x=np.array(x);y=np.array(y)
rr=np.floor((5501000-y)/30).astype(int);cc=np.floor((x-900000)/30).astype(int)
rows=rr[:,None,None]+np.arange(-17,18)[None,:,None];cols=cc[:,None,None]+np.arange(-17,18)[None,None,:]
X,Y=np.broadcast_arrays(900000+30*(cols+.5),5501000-30*(rows+.5))
for f in sorted((P/'public' if (P/'public').exists() else P.parent/'ndmi/public').glob('ndmi_public_*.npz')):
    if '.tmp.' in f.name:continue
    z=np.load(f);y=int(z['year']);m=int(z['month']);out=P/f'ndwi.gao_{y}_{m:02}.npz'
    if out.exists():continue
    v=np.full(X.shape,255,np.uint8);gcol=np.floor((X-900000)/float(z['dx'])).astype(int);grow=np.floor((5501000-Y)/float(z['dy'])).astype(int)
    for c,g in p.groupby('country'):
        a=z[c];r0,r1,c0,c1=z[c+'_bounds'];i=grow[g.index]-r0*1024;j=gcol[g.index]-c0*1024
        assert i.min()>=0 and j.min()>=0 and i.max()<a.shape[0] and j.max()<a.shape[1]
        v[g.index]=a[i,j]
    np.savez_compressed(out,values=v,year=y,month=m,source=str(z['source']),source_checksum=str(z['source_checksum']),sha256=hashlib.sha256(v.tobytes()).hexdigest(),source_scale=float(z['dx']))
    print(out.name,int((v!=255).sum()),flush=True)
