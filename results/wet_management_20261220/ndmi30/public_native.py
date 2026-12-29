"""Acquire all native COG tiles for public UK/Belgium boundaries plus one full tile halo.
No occurrence table, location, mask, or study-dependent information is read here.
Zip stores original compressed TIFF tile payloads; separate offline extraction follows."""
from pathlib import Path
import json,struct,threading,time,hashlib,zlib,os,concurrent.futures as cf,sys,zipfile
import requests,numpy as np
from rasterio.warp import transform_geom
from rasterio.features import rasterize
from rasterio.transform import from_origin
from scipy.ndimage import binary_dilation
P=Path(__file__).resolve().parent
# Share only public network helpers, not site extraction code.
sys.path.insert(0,str(P.parent/'ndmi240'))
from public_regions import fetch,session,jobs
B=1024;W=216700;H=153400;NC=(W+B-1)//B;NR=(H+B-1)//B
def public_tiles():
    geoms=json.load(open(P/'public_countries.geojson'))['features']
    shapes=[(transform_geom('EPSG:4326','EPSG:3035',f['geometry']),1) for f in geoms]
    mask=rasterize(shapes,out_shape=(NR,NC),transform=from_origin(900000,5501000,B*30,B*30),all_touched=True)
    return np.flatnonzero(binary_dilation(mask,structure=np.ones((3,3))).ravel())
def header(u):
    data=fetch(u,0,520000)
    assert data[:8]==b'II+\x00\x08\x00\x00\x00'
    off=struct.unpack_from('<Q',data,8)[0];n=struct.unpack_from('<Q',data,off)[0]
    tags={t:(ty,c,v) for t,ty,c,v in [struct.unpack_from('<HHQQ',data,off+8+20*i) for i in range(n)]}
    assert [tags[t][2] for t in [256,257,258,259,277,322,323,339]]==[W,H,8,8,1,B,B,1]
    assert tags.get(317,(3,1,1))[2]==1
    assert tags[324][:2]==(16,NC*NR) and tags[325][:2]==(4,NC*NR)
    assert int(struct.pack('<Q',tags[42113][2])[:tags[42113][1]].rstrip(b'\x00'))==255
    def many(t,fmt):
        ty,c,v=tags[t];dt=np.dtype(fmt);end=v+c*dt.itemsize
        return np.frombuffer(data[v:end] if end<=len(data) else fetch(u,v,end-1),dtype=dt,count=c)
    return many(324,'<u8'),many(325,'<u4')
def one(y,m,stac,out):
    r=session().get(stac,timeout=30);r.raise_for_status();a=next(a for a in r.json()['assets'].values() if a.get('main'));u=a['href']
    ofs,cnt=header(u);tiles=public_tiles();groups=[]
    for start,length,k in sorted((int(ofs[k]),int(cnt[k]),int(k)) for k in tiles):
        end=start+length;assert length>0
        if not groups or start-groups[-1][1]>150000 or end-groups[-1][0]>12_000_000:groups.append([start,end,[(start,length,k)]])
        else:groups[-1][1]=end;groups[-1][2].append((start,length,k))
    def group(g):
        start,end,ks=g;blob=fetch(u,start,end-1);out=[]
        for a,n,k in ks:
            data=blob[a-start:a-start+n]
            assert len(zlib.decompress(data))==B*B
            out.append((k,data))
        return out,len(blob)
    metadata={'year':y,'month':m,'stac':stac,'source':u,'source_checksum':a.get('file:checksum',''),'source_scale':30,'tile_count':len(tiles),'public_boundary_sha256':hashlib.sha256((P/'public_countries.geojson').read_bytes()).hexdigest()}
    temp=out.with_suffix('.tmp')
    with zipfile.ZipFile(temp,'w',compression=zipfile.ZIP_STORED) as z,cf.ThreadPoolExecutor(6) as pool:
        fs=[pool.submit(group,g) for g in groups];total=0;count=0
        for f in cf.as_completed(fs):
            items,n=f.result();total+=n
            for k,data in items:z.writestr(str(k),data);count+=1
            if count//100!=(count-len(items))//100:print(y,m,count,len(tiles),total,flush=True)
        assert count==len(tiles)
        metadata['range_bytes']=total;z.writestr('metadata.json',json.dumps(metadata))
    os.replace(temp,out)
    print('COMPLETE',metadata,flush=True)
if __name__=='__main__':
    y,m=int(sys.argv[1]),int(sys.argv[2]);out=Path(sys.argv[3])
    one(*next(z for z in jobs() if z[:2]==(y,m)),out)
