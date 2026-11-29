#!/usr/bin/env python3
"""Danish government monitoring: early roster and water-light modification.
Uses the same evaluated-vascular-name day threshold as Kastikka for comparison.
Also in the historical global GBIF provider list; not independent of that dataset.
"""
import csv,hashlib,json,zipfile
import numpy as np
import pandas as pd
import duckdb
import alan_kastikka_water_replay_20261130 as common
import alan_florabank_moisture_replay_20261130 as old
import alan_florabank_environment_20261130 as env
WORK,OUT=old.WORK,old.OUT
URL='https://b0401prodmediasto.blob.core.windows.net/gbifoccurrences/dwcarchive.zip'
SHA='db9d1a96d25bf366ff16e3d64a59abc5cbf94d5c63e2f80a2be9df612b92ac10'

def source():
    p=WORK/'dk.zip';manifest=old.download(URL,p)
    assert manifest['sha256']==SHA,('source version changed',manifest)
    b=old.TRAIT.read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==old.TRAIT_SHA
    traits=pd.read_csv(old.TRAIT,usecols=['species','indicator']);assert len(traits)==3901
    names=set(traits.loc[~traits.species.duplicated(False),'species'])
    db=duckdb.connect(str(WORK/'dk.duckdb'));db.execute('SET threads=2')
    db.execute('CREATE TABLE obs(lat DOUBLE,lon DOUBLE,basis VARCHAR,y INT,m INT,d INT,species VARCHAR)')
    from xml.etree import ElementTree as ET
    with zipfile.ZipFile(p) as z:
        core=next(e for e in ET.fromstring(z.read('meta.xml')) if old.local(e)=='core')
        fields={old.term(e.attrib['term']):int(e.attrib['index']) for e in core if old.local(e)=='field' and 'index' in e.attrib}
        needed=['decimalLatitude','decimalLongitude','coordinateUncertaintyInMeters','basisOfRecord','scientificName','taxonRank','phylum','eventDate','countryCode']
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
                names0=raw.scientificName.str.extract(r'^([A-Z][a-zA-Z-]+ [a-z][a-z-]+)\b')[0]
                ok=y.between(1992,2024)&mn.between(1,12)&d.between(1,31)&~(mn.eq(1)&d.eq(1))&unc.between(0,1000)&lat.between(54,58.5)&lon.between(7,16)&basis.eq('HUMANOBSERVATION')&raw.phylum.eq('Tracheophyta')&raw.taxonRank.str.upper().eq('SPECIES')&raw.countryCode.str.upper().eq('DK')
                kept+=int(ok.sum());ok &= names0.isin(names);matched+=int(ok.sum())
                q=pd.DataFrame({'lat':lat,'lon':lon,'basis':basis,'y':y,'m':mn,'d':d,'species':names0}).loc[ok]
                db.register('chunk',q);db.execute('INSERT INTO obs SELECT * FROM chunk');db.unregister('chunk')
    assert n==12362473
    manifest.update(archive_rows=n,quality_rows=kept,evaluated_vascular_name_rows=matched,denominator='>=5 distinct frozen evaluated vascular species; independent of F and candidate labels',occurrence_status_field_absent=True)
    print('DK_SOURCE='+json.dumps(manifest),flush=True)
    return db,manifest

def main():
    db,m=source();support=old.roster(db)
    print('DK_SUPPORT='+json.dumps(support),flush=True)
    pts=db.sql('SELECT DISTINCT lat,lon FROM eligible').df()
    if pts.empty:
        (OUT/'dk_support.json').write_text(json.dumps({'source':m,'support':support},indent=2));return
    pts,light=old.lights(pts)
    cohorts={f'Fle{ref}_min{n}':old.coords(old.panel(db,ref,n),pts) for ref,n in [(7,1),(7,3),(5,1),(5,3)]}
    bare={k:{'n':len(g),'base':old.contrast(g) if len(g) else None} for k,g in cohorts.items()}
    (OUT/'dk_base.json').write_text(json.dumps({'source':m,'support':support,'light':light,'results':bare},indent=2,allow_nan=False))
    print('DK_BASE='+json.dumps(bare,separators=(',',':'),allow_nan=False),flush=True)
    nonempty=[g[['lat','lon']] for g in cohorts.values() if len(g)]
    if not nonempty:return
    eligible=pd.concat(nonempty).drop_duplicates().reset_index(drop=True)
    pts,b=env.built(eligible);pts,w=common.water(pts)
    result={}
    for k,g in cohorts.items():
        if g.empty:continue
        q=g.merge(pts,on=['lat','lon'],validate='1:1').dropna(subset=env.BUILT+env.WATER)
        result[k]={'original_coordinates':len(g),'complete_coordinates':len(q),'results':common.summarize(q) if len(q) else None}
    (OUT/'dk_environment.json').write_text(json.dumps({'source':m,'support':support,'built':b,'water':w,'candidate_labels_used':False,'results':result},indent=2,allow_nan=False))
    for k,v in result.items():print('DK_RESULT_'+k+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
