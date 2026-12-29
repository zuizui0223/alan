"""Read a previously completed public archive locally; no network functionality."""
from pathlib import Path
import sys,json,zlib,zipfile,hashlib,os
import numpy as np,pandas as pd
from rasterio.warp import transform
P=Path(__file__).resolve().parent;B=1024;NC=(216700+B-1)//B
p=pd.concat([pd.read_csv(c+'_private.csv').assign(country=c) for c in ['UK','BE']],ignore_index=True)
tmp=P/f'site_index.{os.getpid()}.tmp';p[['country','j']].to_csv(tmp,index=False);os.replace(tmp,P/'site_index.csv')
x,y=transform('EPSG:4326','EPSG:3035',p.lon.tolist(),p.lat.tolist())
rr=np.floor((5501000-np.array(y))/30).astype(int);cc=np.floor((np.array(x)-900000)/30).astype(int)
rows,cols=np.broadcast_arrays(rr[:,None,None]+np.arange(-17,18)[None,:,None],cc[:,None,None]+np.arange(-17,18)[None,None,:])
tiles=rows//B*NC+cols//B
with zipfile.ZipFile(sys.argv[1]) as z:
    meta=json.loads(z.read('metadata.json')); names=set(z.namelist());v=np.full(rows.shape,255,np.uint8);covered=0
    for k in np.unique(tiles):
        if str(k) not in names:continue
        i=np.where(tiles==k);d=np.frombuffer(zlib.decompress(z.read(str(k))),np.uint8).reshape(B,B)
        v[i]=d[rows[i]%B,cols[i]%B];covered+=len(i[0])
    assert covered==v.size,('public boundary coverage',covered,v.size)
    v[(v>250)&(v<255)]=255
    out=P/f"ndwi.gao_{meta['year']}_{meta['month']:02}.npz"
    tmp=out.with_suffix(".tmp.npz");np.savez_compressed(tmp,values=v,sha256=hashlib.sha256(v.tobytes()).hexdigest(),**meta);os.replace(tmp,out)
    print('LOCAL COMPLETE',out.name,covered,int((v<=250).sum()),flush=True)
