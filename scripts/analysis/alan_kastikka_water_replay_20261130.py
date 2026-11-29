#!/usr/bin/env python3
"""Kastikka archival flora, fixed early roster, observed recording rates.
A separate provider from Florabank, not independent of the historical global GBIF analysis.
Day eligibility uses >=5 distinct frozen evaluated vascular species (not all Plantae).
"""
import csv,json,sys,zipfile,math,hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import duckdb
import rasterio
from rasterio.windows import Window
import alan_florabank_moisture_replay_20261130 as old
import alan_florabank_environment_20261130 as env
import alan_florabank_water_interaction_audit_20261130 as audit

WORK,OUT=old.WORK,old.OUT
URL='https://gbif.laji.fi/archive/HR.3931'
SHA='7587708f72811239549926ce6ac3e4256add53c42b641c68b864d8730d99ed31'
YEARS=[2004,2005,2006,2021,2022,2023]
def source():
    p=WORK/'kastikka.zip';m=old.download(URL,p)
    assert m['sha256']==SHA,('source version changed',m)
    b=old.TRAIT.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==old.TRAIT_SHA
    traits=pd.read_csv(old.TRAIT,usecols=['species','indicator'])
    assert len(traits)==3901
    traits=traits[~traits.species.duplicated(False)]
    names=set(traits.species)
    db=duckdb.connect(str(WORK/'kastikka.duckdb'));db.execute('SET threads=2')
    db.execute('CREATE TABLE obs(lat DOUBLE,lon DOUBLE,basis VARCHAR,y INT,m INT,d INT,species VARCHAR)')
    from xml.etree import ElementTree as ET
    with zipfile.ZipFile(p) as z:
        core=next(e for e in ET.fromstring(z.read('meta.xml')) if old.local(e)=='core')
        fields={old.term(e.attrib['term']):int(e.attrib['index']) for e in core if old.local(e)=='field' and 'index' in e.attrib}
        needed=['decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','basisOfRecord','scientificName','taxonRank','kingdom','occurrenceStatus','eventDate','year','month','day']
        assert set(needed)<=set(fields)
        ids=sorted(fields[k] for k in needed);cols={fields[k]:k for k in needed}
        name=next(e.text for e in next(e for e in core if old.local(e)=='files') if old.local(e)=='location')
        sep=core.attrib.get('fieldsTerminatedBy','\\t').replace('\\t','\t')
        qchar=core.attrib.get('fieldsEnclosedBy','')
        kw=dict(sep=sep,header=None,skiprows=int(core.attrib.get('ignoreHeaderLines',0)),dtype=str,usecols=ids,chunksize=250000,encoding=core.attrib.get('encoding','UTF-8'),keep_default_na=False)
        if len(qchar)==1:kw['quotechar']=qchar
        else:kw['quoting']=csv.QUOTE_NONE
        n=0;kept=0;matched=0
        with z.open(name) as f:
            for raw in pd.read_csv(f,**kw):
                raw=raw.rename(columns=cols);n+=len(raw)
                lat=pd.to_numeric(raw.decimalLatitude,errors='coerce');lon=pd.to_numeric(raw.decimalLongitude,errors='coerce');unc=pd.to_numeric(raw.coordinateUncertaintyInMeters,errors='coerce')
                basis=raw.basisOfRecord.str.upper().str.replace(r'[^A-Z]','',regex=True)
                date=raw.eventDate.str.extract(r'^(\d{4})-(\d{2})-(\d{2})(?:$|T)')
                y,mn,d=[pd.to_numeric(date[i],errors='coerce') for i in range(3)]
                yy,mm,dd=[pd.to_numeric(raw[k],errors='coerce') for k in ['year','month','day']]
                agree=(yy.isna()|y.eq(yy))&(mm.isna()|mn.eq(mm))&(dd.isna()|d.eq(dd))
                name=raw.scientificName.str.extract(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)\b')[0]
                ok=agree&y.between(1992,2024)&mn.between(1,12)&d.between(1,31)&~(mn.eq(1)&d.eq(1))&unc.between(0,1000)&lat.between(54,71)&lon.between(12,33)&basis.isin(['HUMANOBSERVATION','OBSERVATION','PRESERVEDSPECIMEN'])&raw.occurrenceStatus.str.lower().eq('present')&raw.kingdom.eq('Plantae')&raw.taxonRank.str.lower().eq('species')
                kept+=int(ok.sum());ok &= name.isin(names);matched+=int(ok.sum())
                q=pd.DataFrame({'lat':lat,'lon':lon,'basis':basis,'y':y,'m':mn,'d':d,'species':name}).loc[ok]
                db.register('chunk',q);db.execute('INSERT INTO obs SELECT * FROM chunk');db.unregister('chunk')
    assert n==6278899
    m.update(archive_rows=n,quality_rows=kept,evaluated_vascular_name_rows=matched,denominator='>=5 distinct frozen evaluated vascular species; independent of F and candidate labels')
    print('KASTIKKA_SOURCE='+json.dumps(m),flush=True)
    return db,m

def water(pts):
    # Identical 1-km approximate geographic windows, retain missing and tile-edge exclusions.
    q=pts.copy();q['west']=(np.floor(q.lon/10)*10).astype(int);q['north']=((np.floor(q.lat/10)+1)*10).astype(int)
    def one(item):
        (west,north),year,group=item
        tile=f'{north:02}N_{west:03}E';url=f'https://storage.googleapis.com/earthenginepartners-hansen/waterC2/{tile}/{year}_percent.tif'
        p=WORK/f'{tile}_{year}.tif';m=old.download(url,p)
        rows=[]
        with rasterio.open(p) as ds:
            assert ds.nodata==255 and abs(ds.transform.c-west)<1e-6 and abs(ds.transform.f-north)<1e-6
            for i,r in group.iterrows():
                rr,cc=ds.index(r.lon,r.lat);ry=round(.5/(111.32*abs(ds.transform.e)));rx=round(.5/(111.32*np.cos(np.deg2rad(r.lat))*ds.transform.a))
                if rr-ry<0 or cc-rx<0 or rr+ry>=ds.height or cc+rx>=ds.width:
                    rows.append((i,np.nan,np.nan));continue
                a=ds.read(1,window=Window(cc-rx,rr-ry,2*rx+1,2*ry+1));v=a[a<=100];ok=len(v)/a.size>=.8
                rows.append((i,100*(v>=50).mean() if ok else np.nan,v.mean() if ok else np.nan))
        p.unlink()
        return year,pd.DataFrame(rows,columns=['i','area','freq']).set_index('i'),dict(m,year=year,tile=tile)
    tasks=[(key,yr,g) for key,g in q.groupby(['west','north']) for yr in YEARS]
    records=[]
    for y in YEARS:
        q[f'area{y}']=np.nan;q[f'freq{y}']=np.nan
    with ThreadPoolExecutor(max_workers=3) as ex:
        for y,d,m in ex.map(one,tasks):
            q.loc[d.index,f'area{y}']=d.area;q.loc[d.index,f'freq{y}']=d.freq;records.append(m)
            print('KASTIKKA_WATER='+json.dumps(m),flush=True)
    for k in ['area','freq']:
        q[f'water_{k}0']=q[[f'{k}{y}' for y in YEARS[:3]]].mean(axis=1,skipna=False)
        q[f'water_{k}1']=q[[f'{k}{y}' for y in YEARS[3:]]].mean(axis=1,skipna=False)
        q[f'water_{k}_delta']=q[f'water_{k}1']-q[f'water_{k}0']
    return q,records

def summarize(g):
    out={}
    for block in ['block25000','block50000','block100000']:
        r={'base':env.fit(g,env.CONTROLS,block=block),'built_water':env.fit(g,env.CONTROLS+env.BUILT+env.WATER,block=block),
           'water_area':audit.compact(audit.fit(g,'water_area_delta',block=block)),'water_freq':audit.compact(audit.fit(g,'water_freq_delta',block=block))}
        out[block]=r
    out['overlap']={k:{str(c):{j:v for j,v in audit.overlap(g,k,c).items() if j!='fit_common'} for c in (.5,1.)} for k in ['water_area_delta','water_freq_delta']}
    return out

def main():
    db,m=source();support=old.roster(db)
    print('KASTIKKA_SUPPORT='+json.dumps(support),flush=True)
    pts=db.sql('SELECT DISTINCT lat,lon FROM eligible').df()
    if len(pts)==0:return
    pts,light=old.lights(pts)
    # Save base results before external environment downloads.
    cohorts={f'Fle{ref}_min{n}':old.coords(old.panel(db,ref,n),pts) for ref,n in [(7,1),(7,3),(5,1),(5,3)]}
    bare={k:{'n':len(g),'base':old.contrast(g) if len(g) else None} for k,g in cohorts.items()}
    (OUT/'kastikka_base.json').write_text(json.dumps({'source':m,'support':support,'light':light,'results':bare},indent=2,allow_nan=False))
    print('KASTIKKA_BASE='+json.dumps(bare,separators=(',',':'),allow_nan=False),flush=True)
    eligible=pd.concat([g[['lat','lon']] for g in cohorts.values() if len(g)]).drop_duplicates().reset_index(drop=True)
    if eligible.empty:return
    pts,b=env.built(eligible);pts,w=water(pts)
    result={}
    for k,g in cohorts.items():
        if g.empty:continue
        q=g.merge(pts,on=['lat','lon'],validate='1:1').dropna(subset=env.BUILT+env.WATER)
        result[k]={'original_coordinates':len(g),'complete_coordinates':len(q),'results':summarize(q) if len(q) else None}
    out={'source':m,'support':support,'built':b,'water':w,'candidate_labels_used':False,'results':result}
    (OUT/'kastikka_environment.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    for k,v in result.items():
        print('KASTIKKA_RESULT_'+k+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
