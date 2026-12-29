"""Download pre-defined PUBLIC UK and Belgium geographic rectangles only.
This program never opens user/site data. Every range is independent of site locations.
Reads a native COG overview (approximately 240 m), retaining all pixels of these rectangles.
"""
from pathlib import Path
import json,struct,threading,time,hashlib,zlib,os,concurrent.futures as cf
import requests,numpy as np
from rasterio.warp import transform_bounds
P=Path(__file__).resolve().parent;O=P/'public';O.mkdir(exist_ok=True)
BASE='https://s3.ecodatacube.eu/arco/stac/'
# Public geographic envelopes include mainland and islands, with generous padding.
REGIONS={'UK':(-9,49,2.5,62),'BE':(2,49,7,52)}
B=1024;level=3;scale=30*2**level;local=threading.local()
def session():
    if not hasattr(local,'s'):local.s=requests.Session()
    return local.s
def fetch(u,a,b):
    for i in range(3):
        try:
            with session().get(u,headers={'Range':f'bytes={a}-{b}'},timeout=(20,90),stream=True) as r:
                assert r.status_code==206 and r.headers.get('Content-Range','').startswith(f'bytes {a}-{b}/'),(r.status_code,r.headers.get('Content-Range'))
                d=r.content
            assert len(d)==b-a+1
            return d
        except Exception:
            if i==2:raise
            time.sleep(2+i*2)
def header(u):
    data=fetch(u,0,520000)
    assert data[:8]==b'II+\x00\x08\x00\x00\x00'
    off=struct.unpack_from('<Q',data,8)[0]
    for k in range(level+1):
        n=struct.unpack_from('<Q',data,off)[0];tags={}
        for i in range(n):
            t,ty,c,v=struct.unpack_from('<HHQQ',data,off+8+20*i);tags[t]=(ty,c,v)
        off=struct.unpack_from('<Q',data,off+8+n*20)[0]
    w,h=tags[256][2],tags[257][2];assert w==27087 and h==19175
    assert [tags[t][2] for t in [258,259,277,322,323,339]]==[8,8,1,B,B,1]
    assert tags.get(317,(3,1,1))[2]==1
    assert int(struct.pack('<Q',tags[42113][2])[:tags[42113][1]].rstrip(b'\x00'))==255
    def many(t,fmt):
        ty,c,v=tags[t];dt=np.dtype(fmt);end=v+c*dt.itemsize
        return np.frombuffer(data[v:end] if end<=len(data) else fetch(u,v,end-1),dtype=dt,count=c)
    return many(324,'<u8'),many(325,'<u4'),w,h
def public_blocks(w,h):
    NC=(w+B-1)//B;tile={}
    bounds={}
    # Overview pixel size inferred from exact COG bounds/dimensions.
    dx=6501000/w;dy=4602000/h
    for c,b in REGIONS.items():
        x0,y0,x1,y1=transform_bounds('EPSG:4326','EPSG:3035',*b,densify_pts=21)
        r0=int((5501000-y1)/dy)//B;r1=int((5501000-y0)/dy)//B
        c0=int((x0-900000)/dx)//B;c1=int((x1-900000)/dx)//B
        bounds[c]=(r0,r1,c0,c1)
        for r in range(r0,r1+1):
            for s in range(c0,c1+1):tile.setdefault(r*NC+s,[]).append((c,r-r0,s-c0))
    return tile,bounds,dx,dy
def jobs():
    col='ndwi.gao_glad.landsat.ard2.seasconv';j=json.load(open(P/(col+'.json')));d=[]
    for e in j['links']:
        if e['rel']!='item':continue
        date=e['href'].split('_')[-2];yr=int(date[:4]);month=int(date[4:6])
        if yr in [*range(2000,2006),*range(2017,2023)] and month in [3,5,7]:d.append((yr,month,BASE+col+'/'+e['href'][2:]))
    return sorted(d,key=lambda z:(z[0] not in [2000,2022],z[0],z[1]))
def one(z):
    y,m,stac=z;name=f'ndmi_public_{y}_{m:02}';out=O/(name+'.npz')
    if out.exists():return
    r=session().get(stac,timeout=30);r.raise_for_status();a=next(a for a in r.json()['assets'].values() if a.get('main'));u=a['href']
    ofs,cnt,w,h=header(u);tile,bd,dx,dy=public_blocks(w,h)
    arrays={c:np.full(((v[1]-v[0]+1)*B,(v[3]-v[2]+1)*B),255,np.uint8) for c,v in bd.items()};groups=[]
    for start,length,k in sorted((int(ofs[k]),int(cnt[k]),k) for k in tile):
        end=start+length
        assert length>0
        if not groups or start-groups[-1][1]>300000 or end-groups[-1][0]>8_000_000:groups.append([start,end,[(start,length,k)]])
        else:groups[-1][1]=end;groups[-1][2].append((start,length,k))
    def group(g):
        start,end,ks=g;blob=fetch(u,start,end-1)
        for a,n,k in ks:
            data=np.frombuffer(zlib.decompress(blob[a-start:a-start+n]),np.uint8).reshape(B,B)
            for c,i,j in tile[k]:arrays[c][i*B:(i+1)*B,j*B:(j+1)*B]=data
        return len(blob)
    with cf.ThreadPoolExecutor(3) as pool:sizes=list(pool.map(group,groups))
    for v in arrays.values():
        # Out-of-physical-range reconstructed codes 251..254 are missing, not clipped.
        v[(v>250)&(v<255)]=255
    temp=O/(name+'.tmp.npz')
    np.savez_compressed(temp,**arrays,UK_bounds=bd['UK'],BE_bounds=bd['BE'],dx=dx,dy=dy,source=u,source_checksum=a.get('file:checksum',''),year=y,month=m,shaUK=hashlib.sha256(arrays['UK'].tobytes()).hexdigest(),shaBE=hashlib.sha256(arrays['BE'].tobytes()).hexdigest())
    os.replace(temp,out)
    print(name,'public blocks',len(tile),'ranges',len(groups),'bytes',sum(sizes),flush=True)
if __name__=='__main__':
    with cf.ThreadPoolExecutor(4) as pool:
        fs={pool.submit(one,z):z for z in jobs()}
        for f in cf.as_completed(fs):
            try:f.result()
            except Exception as e:print('FAILED',fs[f],repr(e),flush=True)
