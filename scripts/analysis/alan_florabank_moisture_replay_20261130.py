#!/usr/bin/env python3
"""Candidate-free regional reconstruction from Florabank1 DwCA and harmonized NTL.
Version-specific source; this is not the original GBIF backbone-normalized snapshot.
"""
import csv, hashlib, io, json, math, re, sys, zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import duckdb
import requests
import rasterio
from pyproj import Transformer
from scipy.stats import t

WORK=Path(sys.argv[1]); OUT=Path(sys.argv[2])
WORK.mkdir(parents=True,exist_ok=True); OUT.mkdir(parents=True,exist_ok=True)
TRAIT=Path('results/all_species_forest/decline_traits/moisture_evidence.csv.gz')
TRAIT_SHA='72ee46c92794d4bb70069b043e0afd3f349c09d4'
URL='https://ipt.inbo.be/archive.do?r=florabank1-occurrences&v=45.48'
FIG='https://api.figshare.com/v2/articles/9828827/versions/10'
YEARS=[2004,2005,2006,2022,2023,2024]
def sha256(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def download(url,dest,md5=None):
    with requests.get(url,stream=True,timeout=(20,120),headers={'User-Agent':'ALAN research replay'}) as r:
        r.raise_for_status()
        with open(dest,'wb') as f:
            for b in r.iter_content(2**20):f.write(b)
    if md5:
        h=hashlib.md5()
        with open(dest,'rb') as f:
            for b in iter(lambda:f.read(2**20),b''):h.update(b)
        assert h.hexdigest()==md5,(dest.name,'MD5 mismatch')
    return {'url':url,'bytes':dest.stat().st_size,'sha256':sha256(dest)}
def term(s):return s.rsplit('/',1)[-1].rsplit('#',1)[-1]
def local(e):return e.tag.split('}')[-1]
def source():
    p=WORK/'florabank.zip'; manifest=download(URL,p)
    with zipfile.ZipFile(p) as z:
        meta=ET.fromstring(z.read('meta.xml')); core=next(e for e in meta if local(e)=='core')
        files=next(e for e in core if local(e)=='files')
        name=next(e.text for e in files if local(e)=='location')
        fields={term(e.attrib['term']):int(e.attrib['index']) for e in core if local(e)=='field' and 'index' in e.attrib}
        print('FLORABANK_SCHEMA='+json.dumps({'core':name,'fields':fields,'attributes':core.attrib,'manifest':manifest}),flush=True)
        needed=['decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','basisOfRecord','scientificName','eventDate']
        assert set(needed)<=set(fields),set(needed)-set(fields)
        optional=['genus','specificEpithet','taxonRank','year','month','day','occurrenceStatus']
        use=needed+[k for k in optional if k in fields]
        sep=core.attrib.get('fieldsTerminatedBy','\\t').replace('\\t','\t')
        quote=core.attrib.get('fieldsEnclosedBy','"')
        quote=quote if len(quote)==1 else None
        ids=sorted(fields[k] for k in use);cols={fields[k]:k for k in use}
        archive_rows=0;valid_rows=0; basis_counts={}
        db=duckdb.connect(str(WORK/'source.duckdb'));db.execute("SET threads=2")
        db.execute('CREATE TABLE obs (lat DOUBLE,lon DOUBLE,basis VARCHAR,y INT,m INT,d INT,species VARCHAR)')
        with z.open(name) as f:
            kwargs=dict(sep=sep,header=None,skiprows=int(core.attrib.get('ignoreHeaderLines','0')),dtype=str,usecols=ids,chunksize=250000,encoding=core.attrib.get('encoding','UTF-8'),keep_default_na=False)
            if quote:kwargs['quotechar']=quote
            else:kwargs['quoting']=csv.QUOTE_NONE
            for raw in pd.read_csv(f,**kwargs):
                raw=raw.rename(columns=cols);archive_rows+=len(raw)
                lat=pd.to_numeric(raw.decimalLatitude,errors='coerce');lon=pd.to_numeric(raw.decimalLongitude,errors='coerce');unc=pd.to_numeric(raw.coordinateUncertaintyInMeters,errors='coerce')
                basis=raw.basisOfRecord.str.upper().str.replace(r'[^A-Z]','',regex=True)
                # Only exact ISO dates with known day; do not impute incomplete dates.
                date=raw.eventDate.str.extract(r'^(\d{4})-(\d{2})-(\d{2})(?:$|T)')
                y,m,d=[pd.to_numeric(date[i],errors='coerce') for i in range(3)]
                if all(k in raw for k in ['year','month','day']):
                    yy,mm,dd=[pd.to_numeric(raw[k],errors='coerce') for k in ['year','month','day']]
                    # Crosscheck explicit dates where both exist; allow complete separate fields if no ISO date.
                    agrees=(y.isna()|yy.isna()|y.eq(yy))&(m.isna()|mm.isna()|m.eq(mm))&(d.isna()|dd.isna()|d.eq(dd))
                    y,m,d=y.fillna(yy),m.fillna(mm),d.fillna(dd)
                else:agrees=pd.Series(True,index=raw.index)
                if 'genus' in raw and 'specificEpithet' in raw:
                    names=raw.genus.str.strip()+' '+raw.specificEpithet.str.strip()
                    fallback=raw.scientificName.str.extract(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)\b')[0]
                    names=names.where(raw.genus.ne('')&raw.specificEpithet.ne(''),fallback)
                else:names=raw.scientificName.str.extract(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)\b')[0]
                ok=agrees&lat.between(50,52)&lon.between(2,7)&unc.between(0,1000)&y.between(1992,2024)&m.between(1,12)&d.between(1,31)&~(m.eq(1)&d.eq(1))&basis.isin(['HUMANOBSERVATION','OBSERVATION','PRESERVEDSPECIMEN'])&names.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)
                if 'occurrenceStatus' in raw:ok &= raw.occurrenceStatus.str.upper().isin(['','PRESENT'])
                q=pd.DataFrame({'lat':lat,'lon':lon,'basis':basis,'y':y,'m':m,'d':d,'species':names}).loc[ok]
                valid_rows+=len(q);db.register('chunk',q);db.execute('INSERT INTO obs SELECT * FROM chunk');db.unregister('chunk')
        manifest.update(archive_rows=archive_rows,valid_rows=valid_rows)
        print('FLORABANK_SOURCE='+json.dumps(manifest),flush=True)
    return db,manifest
def roster(db):
    b=TRAIT.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==TRAIT_SHA
    f=pd.read_csv(TRAIT,usecols=['species','indicator']).dropna()
    # Exact binomial join, ambiguous source labels withheld.
    f=f.loc[~f.species.duplicated(False)].rename(columns={'indicator':'f'})
    assert f.f.between(1,12).all()
    assert len(f)>1800
    assert db.sql('SELECT count(*) FROM obs').fetchall()[0][0]>0
    db.register('traits',f)
    db.execute("""CREATE TABLE detections AS SELECT DISTINCT lat,lon,basis,y,m,d,species FROM obs;
    CREATE TABLE days AS SELECT lat,lon,basis,y,m,d,count(*) richness FROM detections GROUP BY ALL HAVING count(*)>=5;
    CREATE TABLE years AS SELECT lat,lon,basis,y,count(*) visits,avg(richness) richness,
      avg(CASE WHEN m BETWEEN 3 AND 5 THEN 1. ELSE 0. END) spring,
      avg(CASE WHEN m BETWEEN 6 AND 8 THEN 1. ELSE 0. END) summer,
      avg(CASE WHEN m BETWEEN 9 AND 11 THEN 1. ELSE 0. END) autumn
      FROM days GROUP BY ALL;
    CREATE TABLE hit AS SELECT lat,lon,basis,y,species,count(*) hits FROM detections SEMI JOIN days USING(lat,lon,basis,y,m,d) GROUP BY ALL;
    CREATE TABLE eligible AS SELECT lat,lon,basis FROM years GROUP BY ALL
      HAVING max(y)-min(y)>=20 AND count(*) FILTER(WHERE y<=2004)>=2
      AND count(*) FILTER(WHERE y>=2005)>=5 AND max(y) FILTER(WHERE y>=2005)-min(y) FILTER(WHERE y>=2005)>=10;
    CREATE TABLE initial AS SELECT DISTINCT h.lat,h.lon,h.basis,h.species,t.f FROM hit h JOIN traits t USING(species)
      SEMI JOIN eligible USING(lat,lon,basis) WHERE y<=2004;
    """)
    audit={k:db.sql('SELECT count(*) FROM '+k).fetchall()[0][0] for k in ['obs','detections','days','years','eligible','initial']}
    audit['trait_species_joined']=db.sql('SELECT count(DISTINCT species) FROM initial').fetchall()[0][0]
    print('FLORABANK_SUPPORT='+json.dumps(audit),flush=True)
    return audit
def lights(pts):
    files=requests.get(FIG,timeout=45).json()['files']
    def one(y):
        matches=[f for f in files if re.search(r'(?<!\d)'+str(y)+r'(?!\d)',f['name']) and ('tif' in f['name'].lower() or 'zip' in f['name'].lower())]
        assert len(matches)==1,(y,[x['name'] for x in matches])
        f=matches[0]; p=WORK/f['name']; rec=download(f['download_url'],p,f.get('supplied_md5') or f.get('computed_md5'))
        if zipfile.is_zipfile(p):
            with zipfile.ZipFile(p) as z:
                tif=[x for x in z.namelist() if x.lower().endswith('.tif')]
                assert len(tif)==1; q=WORK/('light'+str(y)+'.tif')
                with z.open(tif[0]) as src,open(q,'wb') as out:
                    import shutil;shutil.copyfileobj(src,out)
        else:q=p
        with rasterio.open(q) as ds:
            assert ds.crs and ds.crs.to_epsg()==4326,(ds.crs,y)
            vals=np.array([float(a[0]) if not np.ma.getmaskarray(a)[0] else np.nan for a in ds.sample(pts[['lon','lat']].to_numpy(),masked=True)])
        vals[(vals<0)|(vals>63)]=np.nan
        rec.update(year=y,figshare_id=f['id'],name=f['name'],md5=f.get('supplied_md5'))
        print('LIGHT_SOURCE='+json.dumps(rec),flush=True)
        return y,vals,rec
    rec=[]
    with ThreadPoolExecutor(max_workers=3) as ex:
        for y,v,m in ex.map(one,YEARS):pts[str(y)]=v;rec.append(m)
    pts['light0']=pts[['2004','2005','2006']].mean(axis=1,skipna=False)
    pts['light1']=pts[['2022','2023','2024']].mean(axis=1,skipna=False)
    pts['delta']=pts.light1-pts.light0
    pts['delta_single']=pts['2024']-pts['2005']
    return pts,rec
def panel(db,refmax,minsp):
    return db.sql(f"""WITH r AS (SELECT *,CASE WHEN f>7 THEN 'wet' ELSE 'ref' END AS grp FROM initial WHERE f>7 OR f<={refmax}),
    sizes AS (SELECT lat,lon,basis,count(*) FILTER(WHERE grp='wet') nw,count(*) FILTER(WHERE grp='ref') nr FROM r GROUP BY ALL HAVING nw>={minsp} AND nr>={minsp}),
    counts AS (SELECT h.lat,h.lon,h.basis,h.y,sum(hits) FILTER(WHERE grp='wet') hw,sum(hits) FILTER(WHERE grp='ref') hr FROM hit h JOIN r USING(lat,lon,basis,species) GROUP BY ALL)
    SELECT y.*,s.nw,s.nr,100.*coalesce(c.hw,0)/(s.nw*y.visits) wet,100.*coalesce(c.hr,0)/(s.nr*y.visits) ref FROM years y JOIN sizes s USING(lat,lon,basis) LEFT JOIN counts c USING(lat,lon,basis,y)
    """).df()
def sl(y,v):
    x=np.asarray(y,float);v=np.asarray(v,float);x=x-x.mean()
    return 10*float(x@v/(x@x))
def coords(a,light):
    rows=[]
    for key,g in a.groupby(['lat','lon','basis']):
        b=g[g.y<=2004];p=g[g.y>=2005]
        if len(b)<2 or len(p)<5 or p.y.max()-p.y.min()<10:continue
        assert p.wet.between(0,100).all() and p.ref.between(0,100).all()
        r=dict(lat=key[0],lon=key[1],basis=key[2],wet=sl(p.y,p.wet),ref=sl(p.y,p.ref),initial_wet=b.wet.mean(),initial_ref=b.ref.mean(),nw=p.nw.iloc[0],nr=p.nr.iloc[0],effort=sl(p.y,np.log(p.richness)),days=sl(p.y,np.log(p.visits)),span=p.y.max()-p.y.min(),years=len(p),spring=sl(p.y,p.spring),summer=sl(p.y,p.summer),autumn=sl(p.y,p.autumn))
        rows.append(r)
    if not rows:return pd.DataFrame()
    g=pd.DataFrame(rows).drop(columns='basis').groupby(['lat','lon'],as_index=False).mean().merge(light,on=['lat','lon'],validate='1:1')
    g=g.dropna(subset=['delta','delta_single','light0']);g['difference']=g.wet-g.ref
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(g.lon.to_numpy(),g.lat.to_numpy())
    for size in [25000,50000,100000]:g['block'+str(size)]=(np.floor(x/size).astype(int)*100000+np.floor(y/size).astype(int))
    return g
def contrast(g,delta='delta',block='block25000'):
    if g.empty:return None
    g=g.copy();g['state']=np.select([g[delta]>=1,g[delta]<=-1],['bright','dark'],default='stable')
    means={}
    for state,v in g.groupby('state'):
        means[state]={'n':len(v),'blocks':v[block].nunique(),**{k:float(v[k].mean()) for k in ['wet','ref','difference','light0']}}
    # Bright minus stable and dark minus stable, with equal weight for comparable blocks.
    contrasts={}
    for state in ['bright','dark']:
        ds=[]
        for _,v in g.groupby(block):
            a=v[v.state==state];b=v[v.state=='stable']
            if len(a) and len(b):
                ds.append({k:float(a[k].mean()-b[k].mean()) for k in ['wet','ref','difference','light0']})
        if ds:
            d=pd.DataFrame(ds);n=len(d)
            contrasts[state]={'blocks':n,**{k:{'difference':float(d[k].mean()),'ci':(list(d[k].mean()+np.array([-1,1])*t.ppf(.975,n-1)*d[k].std(ddof=1)/np.sqrt(n)) if n>=5 else None)} for k in d}}
    # Continuous association with endpoint light change, within blocks, baseline light + survey history.
    controls=['light0','effort','days','span','years','spring','summer','autumn','nw','nr','initial_wet','initial_ref']
    q=g.dropna(subset=[delta,*controls,'wet','ref','difference'])
    q=q.groupby(block).filter(lambda x:len(x)>1 and x[delta].max()-x[delta].min()>1e-8)
    result=None;n=len(q);nb=q[block].nunique()
    if nb>=5 and n>nb+len(controls)+1:
        cols=[delta,*controls,'wet','ref','difference'];z=q[cols]-q.groupby(block)[cols].transform('mean')
        x=z[delta].to_numpy()/10; c=z[controls].to_numpy();norm=np.linalg.norm(c,axis=0);c=c[:,norm>1e-8]/norm[norm>1e-8]
        u,s,_=np.linalg.svd(c,full_matrices=False);rank=int((s>1e-9*s[0]).sum()) if len(s) else 0;u=u[:,:rank]
        x=x-u@(u.T@x);xx=float(x@x);df=n-nb-rank-1
        if xx>1e-8 and df>0:
            result={'n':n,'blocks':nb,'estimates':{}}
            for k in ['wet','ref','difference']:
                y=z[k].to_numpy();y=y-u@(u.T@y);b=float(x@y/xx);e=y-b*x;scores=pd.Series(x*e,index=q.index).groupby(q[block]).sum()
                se=float(np.sqrt(nb/(nb-1)*(n-1)/df*np.sum(scores**2))/xx)
                result['estimates'][k]={'beta':b,'ci':list(b+np.array([-1,1])*t.ppf(.975,nb-1)*se)}
            assert abs(result['estimates']['wet']['beta']-result['estimates']['ref']['beta']-result['estimates']['difference']['beta'])<1e-8
    return {'groups':means,'block_matched_unadjusted':contrasts,'adjusted_continuous':result}
def main():
    db,manifest=source();support=roster(db)
    pts=db.sql('SELECT DISTINCT lat,lon FROM eligible').df()
    if not len(pts):raise ValueError('No eligible source sites')
    pts,light_manifest=lights(pts)
    res={}
    for refmax in (7,5):
        for minsp in (1,3):
            a=panel(db,refmax,minsp);g=coords(a,pts)
            res[f'Fle{refmax}_min{minsp}']={'source_site_years':len(a),'coordinates':len(g),'specifications':{f'{exposure}_{size}':contrast(g,exposure,'block'+str(size)) for exposure in ('delta','delta_single') for size in (25000,50000,100000)}}
    o={'source':manifest,'source_support':support,'light_sources':light_manifest,'trait_blob':TRAIT_SHA,'candidate_labels_used':False,'results':res}
    (OUT/'results.json').write_text(json.dumps(o,indent=2,allow_nan=False))
    print('FLORABANK_RESULT='+json.dumps({k:{'coordinates':v['coordinates'],'primary':v['specifications']['delta_25000']} for k,v in res.items()},separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
