#!/usr/bin/env python3
"""Actual herb-layer cover change in repeated German vegetation plots.
Published rounded coordinates only; no location reconstruction.
Baseline roster, equal-area same-plot pairs, 2000–2020 >=10 years.
"""
import io,json,hashlib,sys,zipfile,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
from scipy.stats import t
import alan_florabank_moisture_replay_20261130 as old

WORK,OUT=old.WORK,old.OUT
INNER='43c8a825242390581709c756622745c47dca63c1309bc4dc4ebb13cf9aeaa027'
OUTCOMES=['wet','ref','difference']
BASE=['initial_wet','initial_ref','nw','nr','span','early','log_area']
FROZEN='72ee46c92794d4bb70069b043e0afd3f349c09d4'

def source():
    with zipfile.ZipFile('/tmp/alan-resurveygermany.zip') as z:
        payload=z.read('ReSurveyGermany.zip')
    assert hashlib.sha256(payload).hexdigest()==INNER
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        def read(name):
            b=z.read(name)
            for enc in ['utf-8-sig','cp1252','latin1']:
                try:return pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding=enc)
                except (UnicodeError,ValueError):continue
            raise ValueError(name)
        a=read('Header_ReSurveyGermany.csv');v=read('ReSurveyGermany.csv')
    assert len(a)==23641 and len(v)==610313
    assert a.PROJECT_ID_RELEVE_NR.is_unique
    v=v.rename(columns={'PROJECT_ID_RELEVE_NR':'oid','TaxonName':'species','Cover_Perc':'cover'})
    v['layer']=pd.to_numeric(v.LAYER,errors='coerce')
    v['cover']=pd.to_numeric(v.cover.astype(str).str.replace(',','.',regex=False),errors='coerce')
    a=a.rename(columns={'PROJECT_ID_RELEVE_NR':'oid','YEAR':'year','LONGITUDE':'lon','LATITUDE':'lat','SURF_AREA':'area'})
    for k in ['year','lon','lat','area']:a[k]=pd.to_numeric(a[k],errors='coerce')
    b=old.TRAIT.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==FROZEN
    f=pd.read_csv(old.TRAIT,usecols=['species','indicator']).dropna()
    f=f[~f.species.duplicated(False)]
    traits=dict(zip(f.species,f.indicator))
    return a,v,traits

def pairs(a,start):
    keys=['RS_PROJECT','RS_SITE','RS_PLOT']
    q=a.dropna(subset=keys+['oid','year','lon','lat','area'])
    q=q[q.year.between(start,2020)].copy()
    rs=[]
    for _,g in q.groupby(keys):
        g=g.sort_values('year')
        if len(g)<2 or g.year.duplicated().any():continue
        if g.area.nunique()!=1 or g.lon.nunique()!=1 or g.lat.nunique()!=1:continue
        if g.area.iloc[0]<=0 or g.MANIPULATE.astype(str).str.upper().eq('Y').any():continue
        e,l=g.iloc[0],g.iloc[-1]
        if l.year-e.year<10:continue
        if not (5<=e.lon<=16 and 47<=e.lat<=56):continue
        methods=pd.to_numeric(g.LOC_METHOD,errors='coerce')
        rs.append(dict(project=str(e.RS_PROJECT),early_id=e.oid,late_id=l.oid,early=int(e.year),late=int(l.year),
            span=int(l.year-e.year),lon=float(e.lon),lat=float(e.lat),area=float(e.area),
            permanent=bool(methods.isin([1,2]).all())))
    return pd.DataFrame(rs)

def make_cover(p,v,traits,layer,refmax,minsp):
    x=v[v.layer.eq(layer)].copy()
    x=x[x.oid.isin(set(p.early_id)|set(p.late_id))]
    # Never sum duplicate values for the same species in a single vegetation layer.
    group=x.groupby(['oid','species']).cover
    val=group.first();bad=(group.nunique(dropna=False)>1)|~val.between(0,100)
    lookup={}
    for (oid,sp),c in val.items():lookup.setdefault(oid,{})[sp]=None if bad.loc[(oid,sp)] else float(c)
    rows=[];rejected={'missing_layer':0,'invalid_cover':0,'insufficient_traits':0}
    for r in p.to_dict('records'):
        a=lookup.get(r['early_id']);b=lookup.get(r['late_id'])
        if not a or not b:rejected['missing_layer']+=1;continue
        wet=[s for s in a if s in traits and traits[s]>7]
        ref=[s for s in a if s in traits and traits[s]<=refmax]
        if min(len(wet),len(ref))<minsp:rejected['insufficient_traits']+=1;continue
        if any(a[s] is None or b.get(s,0.) is None for s in wet+ref):
            rejected['invalid_cover']+=1;continue
        z=dict(r);z['nw']=len(wet);z['nr']=len(ref)
        for k,spp in [('wet',wet),('ref',ref)]:
            z['initial_'+k]=float(np.mean([a[s] for s in spp]))
            z['late_'+k]=float(np.mean([b.get(s,0.) for s in spp]))
            z[k]=10*(z['late_'+k]-z['initial_'+k])/r['span']
            z[k+'_lost']=float(np.mean([s not in b for s in spp]))
        z['difference']=z['wet']-z['ref'];z['log_area']=float(np.log(z['area']))
        rows.append(z)
    return pd.DataFrame(rows),rejected

def summarize(g):
    if g.empty:return {'plots':0}
    return {'plots':len(g),'projects':int(g.project.nunique()),'published_coordinates':int(g[['lat','lon']].drop_duplicates().shape[0]),
        'permanent':int(g.permanent.sum()),'span_median':float(g.span.median()),
        'mean':{k:float(g[k].mean()) for k in OUTCOMES+['initial_wet','initial_ref','wet_lost','ref_lost']},
        'project_equal':{k:float(g.groupby('project')[k].mean().mean()) for k in OUTCOMES}}

def prepare():
    a,v,f=source();rs={};cohorts={}
    for start in [1992,2000]:
        p=pairs(a,start)
        rs[str(start)]={'metadata_pairs':len(p),'projects':int(p.project.nunique()),'permanent':int(p.permanent.sum()),'cover':{}}
        for layer in [6,0]:
            for ref,n in [(7,1),(7,3),(5,1),(5,3)]:
                k=f'L{layer}_Fle{ref}_min{n}';g,rej=make_cover(p,v,f,layer,ref,n)
                rs[str(start)]['cover'][k]={'summary':summarize(g),'reject':rej}
                if start==2000 and not g.empty:
                    cohorts[k]=g
    (OUT/'cover_support.json').write_text(json.dumps({'source_inner_sha':INNER,'results':rs},indent=2,allow_nan=False))
    print('GERMAN_COVER='+json.dumps(rs,separators=(',',':'),allow_nan=False),flush=True)
    for k,g in cohorts.items():g.to_csv(WORK/(k+'.csv'),index=False)

def get_cohorts():
    return {p.stem:pd.read_csv(p) for p in WORK.glob('L*_Fle*_min*.csv')}

def endpoints(cohorts):
    z=pd.concat([g[['lat','lon','early','late']] for g in cohorts.values()],ignore_index=True).drop_duplicates()
    return pd.concat([z[['lat','lon',c]].rename(columns={c:'year'}) for c in ['early','late']],ignore_index=True).drop_duplicates().reset_index(drop=True)

def light(ep):
    files=requests.get(old.FIG,timeout=45).json()['files']
    def one(item):
        year,g=item;year=int(year)
        files0=[f for f in files if re.search(r'(?<!\d)'+str(year)+r'(?!\d)',f['name']) and f['name'].startswith('Harmonized_DN_NTL_') and f['name'].lower().endswith('.tif')]
        assert len(files0)==1,(year,[f['name'] for f in files0])
        f=files0[0];p=WORK/f['name'];m=old.download(f['download_url'],p,f.get('supplied_md5') or f.get('computed_md5'))
        vals=[]
        with rasterio.open(p) as ds:
            assert ds.crs.to_epsg()==4326
            for r in g.itertuples():
                rr,cc=ds.index(r.lon,r.lat)
                if rr<1 or cc<1 or rr+1>=ds.height or cc+1>=ds.width:
                    vals.append(np.nan);continue
                a=ds.read(1,window=Window(cc-1,rr-1,3,3),masked=True)
                z=a.compressed();z=z[(z>=0)&(z<=63)]
                vals.append(float(z.mean()) if len(z)>=8 else np.nan)
        p.unlink();m.update(year=year,id=f['id'])
        return pd.Series(vals,index=g.index),m
    ep=ep.copy();ep['light']=np.nan;manifest=[]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for v,m in ex.map(one,ep.groupby('year')):
            ep.loc[v.index,'light']=v;manifest.append(m)
    return ep,manifest

def water(ep):
    ep=ep.copy();ep['west']=np.floor(ep.lon/10).astype(int)*10;ep['north']=(np.floor(ep.lat/10).astype(int)+1)*10
    def one(item):
        (west,north,year),g=item;year=int(year)
        tile=f'{north:02}N_{west:03}E';url=f'https://storage.googleapis.com/earthenginepartners-hansen/waterC2/{tile}/{year}_percent.tif'
        p=WORK/f'{tile}_{year}.tif'
        try:m=old.download(url,p)
        except requests.RequestException as e:
            return pd.DataFrame({'area':np.nan,'freq':np.nan},index=g.index),{'url':url,'error':str(e)}
        rows=[]
        with rasterio.open(p) as ds:
            assert ds.nodata==255 and abs(ds.transform.c-west)<1e-6 and abs(ds.transform.f-north)<1e-6
            for r in g.itertuples():
                rr,cc=ds.index(r.lon,r.lat)
                # 2-km approximate landscape window around published rounded location.
                ry=round(1/(111.32*abs(ds.transform.e)));rx=round(1/(111.32*np.cos(np.deg2rad(r.lat))*ds.transform.a))
                if rr-ry<0 or cc-rx<0 or rr+ry>=ds.height or cc+rx>=ds.width:
                    rows.append((np.nan,np.nan));continue
                a=ds.read(1,window=Window(cc-rx,rr-ry,2*rx+1,2*ry+1));v=a[a<=100]
                rows.append((float(100*(v>=50).mean()),float(v.mean())) if len(v)/a.size>=.8 else (np.nan,np.nan))
        p.unlink();m.update(year=year,tile=tile)
        return pd.DataFrame(rows,columns=['area','freq'],index=g.index),m
    ep['area']=np.nan;ep['freq']=np.nan;manifest=[]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for a,m in ex.map(one,ep.groupby(['west','north','year'])):
            ep.loc[a.index,['area','freq']]=a;manifest.append(m)
    return ep,manifest

def joined(g,ep,withwater):
    fields=['light']+(['area','freq'] if withwater else [])
    for p in ['early','late']:
        e=ep[['lat','lon','year']+fields].rename(columns={'year':p,**{k:k+'_'+p for k in fields}})
        g=g.merge(e,on=['lat','lon',p],validate='m:1')
    g=g.dropna(subset=[k+'_'+p for k in fields for p in ['early','late']])
    # Preserve same-project/site/year-pair cohorts; aggregate identical rounded coordinate exposures.
    g['delta']=g.light_late-g.light_early;g['light0']=g.light_early
    if withwater:
        g['water_area_delta']=g.area_late-g.area_early;g['water_freq_delta']=g.freq_late-g.freq_early
    return g

def fit(g,block_km,mod=None,withwater=False):
    if g.empty:return None
    cols=BASE+['light0']
    if withwater:cols+=['area_early','freq_early','water_area_delta','water_freq_delta']
    keys=['project','lat','lon','early','late']
    # Equal weight for each distinct project-location-time pair, not each vegetation plot.
    q=g.groupby(keys,as_index=False)[list(dict.fromkeys(cols+OUTCOMES+['delta']))].mean()
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(q.lon.to_numpy(),q.lat.to_numpy())
    q['block']=np.floor(x/(1000*block_km)).astype('int64')*100000+np.floor(y/(1000*block_km)).astype('int64')
    q['x']=q.delta/10;targets=['x']
    if mod:
        # Interaction per 1 pp water change, no region-specific scaling.
        q['xz']=q.x*q[mod];targets.append('xz')
    # Project and spatial block fixed effects; ensure both have multiple observations.
    for _ in range(3):
        q=q.groupby('project').filter(lambda v:len(v)>1).groupby('block').filter(lambda v:len(v)>1)
    n=len(q);B=q.block.nunique();P=q.project.nunique()
    if B<5 or P<5 or n<=B+P+len(cols)+len(targets):return None
    # Direct SVD of common design; exact rank handles cross-nesting and redundant indicators.
    C=np.column_stack([np.ones(n),pd.get_dummies(q.project,dtype=float),pd.get_dummies(q.block,dtype=float),q[cols].to_numpy()])
    norm=np.linalg.norm(C,axis=0);C=C[:,norm>1e-10]/norm[norm>1e-10]
    U,s,_=np.linalg.svd(C,full_matrices=False);rank=int((s>1e-9*s[0]).sum());U=U[:,:rank]
    X=q[targets].to_numpy();X=X-U@(U.T@X);df=n-rank-len(targets)
    if df<=0 or np.linalg.matrix_rank(X)<len(targets):return None
    iv=np.linalg.inv(X.T@X);tc=t.ppf(.975,B-1)
    info=X[:,-1] if len(targets)==1 else X[:,1]-X[:,0]*(X[:,0]@X[:,1])/(X[:,0]@X[:,0])
    if info@info<1e-9:return None
    s0=pd.Series(info**2,index=q.index).groupby(q.block).sum()
    out={'units':n,'blocks':B,'projects':P,'df':df,'effective_blocks':float(s0.sum()**2/(s0@s0)),
         'max_block_information_share':float(s0.max()/s0.sum()),'coefficients':{}}
    for k in OUTCOMES:
        Y=q[k].to_numpy();Y=Y-U@(U.T@Y);b=iv@(X.T@Y);e=Y-X@b
        score=pd.DataFrame(X*e[:,None],index=q.index).groupby(q.block).sum().to_numpy()
        V=B/(B-1)*(n-1)/df*iv@(score.T@score)@iv
        se=np.sqrt(np.maximum(0,np.diag(V)))
        out['coefficients'][k]={z:{'beta':float(b[i]),'ci':[float(b[i]-tc*se[i]),float(b[i]+tc*se[i])]} for i,z in enumerate(targets)}
    assert all(abs(out['coefficients']['wet'][z]['beta']-out['coefficients']['ref'][z]['beta']-out['coefficients']['difference'][z]['beta'])<1e-8 for z in targets)
    return out

def analyze(mode):
    cohorts=get_cohorts()
    if not cohorts:raise ValueError('no cohorts')
    ep=endpoints(cohorts)
    if mode=='light':
        ep,manifest=light(ep);ep.to_csv(WORK/'endpoint_light.csv',index=False)
    else:
        ep=pd.read_csv(WORK/'endpoint_light.csv');ep,manifest=water(ep)
    withwater=mode=='water';rs={}
    for k,g in cohorts.items():
        q=joined(g,ep,withwater)
        data={'original':summarize(g),'complete':summarize(q),'models':{}}
        if not q.empty:
            for block in [25,50,100]:
                spec={'survey_light':fit(q,block)}
                if withwater:
                    spec.update(adjusted=fit(q,block,withwater=True),area=fit(q,block,mod='water_area_delta',withwater=True),
                                freq=fit(q,block,mod='water_freq_delta',withwater=True))
                data['models'][str(block)]=spec
            data['permanent_only']={'support':summarize(q[q.permanent]),'model':fit(q[q.permanent],50,withwater=withwater)}
        rs[k]=data
        print('GERMAN_'+mode.upper()+'_'+k+'='+json.dumps(data,separators=(',',':'),allow_nan=False),flush=True)
    (OUT/(mode+'_results.json')).write_text(json.dumps({'inner_sha':INNER,'source_manifest':manifest,'results':rs},indent=2,allow_nan=False))

if __name__=='__main__':
    if sys.argv[3]=='prepare':prepare()
    else:analyze(sys.argv[3])
