#!/usr/bin/env python3
"""Fixed landscape grid reconstruction; exact coordinate-day denominator retained.
Not repeat visits to permanent plots. Primary 1km EPSG:6933; 2/5km support only.
"""
import json
import numpy as np
import pandas as pd
from pyproj import Transformer
import alan_danish_monitoring_water_replay_20261130 as dk
import alan_florabank_moisture_replay_20261130 as old
import alan_florabank_environment_20261130 as env
import alan_kastikka_water_replay_20261130 as common
import alan_florabank_water_interaction_audit_20261130 as audit
WORK,OUT=old.WORK,old.OUT
def scalar(db,q):return db.execute(q).fetchone()[0]
def prepare(db):
    db.execute("""CREATE TABLE detections AS SELECT DISTINCT lat,lon,basis,y,m,d,species FROM obs;
    CREATE TABLE days0 AS SELECT lat,lon,basis,y,m,d,count(*) richness FROM detections GROUP BY ALL HAVING count(*)>=5;""")
    assert scalar(db,'SELECT count(*) FROM days0')==520825
    xy=db.sql('SELECT DISTINCT lat,lon FROM days0').df()
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(xy.lon.to_numpy(),xy.lat.to_numpy())
    xy['sx']=np.floor(x/250).astype('int64');xy['sy']=np.floor(y/250).astype('int64')
    db.register('xy',xy)
    db.execute('CREATE TABLE daygrid AS SELECT d.*,x.sx,x.sy FROM days0 d JOIN xy x USING(lat,lon)')
    db.execute("""CREATE TABLE footprint AS SELECT DISTINCT sx,sy FROM daygrid WHERE y<=2004;
    CREATE TABLE hits0 AS SELECT d.*,v.sx,v.sy FROM detections d JOIN daygrid v USING(lat,lon,basis,y,m,d)""")
    f=pd.read_csv(old.TRAIT,usecols=['species','indicator']).dropna()
    f=f[~f.species.duplicated(False)].rename(columns={'indicator':'f'})
    db.register('traits',f)
    return dict(exact_coordinate_days=scalar(db,'SELECT count(*) FROM days0'),distinct_coordinates=len(xy),qualifying_species_days=scalar(db,'SELECT count(*) FROM hits0'),early_250m_cells=scalar(db,'SELECT count(*) FROM footprint'))

def build(db,km,anchor):
    # Aggregate the counts of real qualifying coordinate-days, never merge distinct
    # locations into a single fictitious species list for a grid-day.
    step=km*4;foot='SEMI JOIN footprint USING(sx,sy)' if anchor else ''
    for table in ['dg','gy','eligible_g','gh','initial_g']:db.execute('DROP TABLE IF EXISTS '+table)
    db.execute(f"""CREATE TEMP TABLE dg AS SELECT *,floor(sx/{step})::BIGINT gx,floor(sy/{step})::BIGINT gy FROM daygrid {foot};
    CREATE TEMP TABLE gy AS SELECT gx,gy,basis,y,count(*) visits,avg(richness) richness,
       avg(CASE WHEN m BETWEEN 3 AND 5 THEN 1. ELSE 0. END) spring,
       avg(CASE WHEN m BETWEEN 6 AND 8 THEN 1. ELSE 0. END) summer,
       avg(CASE WHEN m BETWEEN 9 AND 11 THEN 1. ELSE 0. END) autumn,
       count(DISTINCT (sx,sy)) subcells
       FROM dg GROUP BY ALL;
    CREATE TEMP TABLE eligible_g AS SELECT gx,gy,basis FROM gy GROUP BY ALL
       HAVING max(y)-min(y)>=20 AND count(*) FILTER(WHERE y<=2004)>=2
       AND count(*) FILTER(WHERE y>=2005)>=5
       AND max(y) FILTER(WHERE y>=2005)-min(y) FILTER(WHERE y>=2005)>=10;
    CREATE TEMP TABLE gh AS SELECT v.gx,v.gy,v.basis,v.y,h.species,count(*) hits
       FROM hits0 h JOIN dg v USING(lat,lon,basis,y,m,d) SEMI JOIN eligible_g USING(gx,gy,basis) GROUP BY ALL;
    CREATE TEMP TABLE initial_g AS SELECT DISTINCT h.gx,h.gy,h.basis,h.species,t.f
       FROM gh h JOIN traits t USING(species) WHERE y<=2004;""")
    eligible=scalar(db,'SELECT count(*) FROM eligible_g')
    counts={'grid_km':km,'early_footprint_only':anchor,'eligible_grid_basis':eligible,
       'eligible_grid_cells':scalar(db,'SELECT count(DISTINCT (gx,gy)) FROM eligible_g'),
       'scored_species':scalar(db,'SELECT count(DISTINCT species) FROM initial_g'),
       'eligible_years':scalar(db,'SELECT count(*) FROM gy SEMI JOIN eligible_g USING(gx,gy,basis)'),
       'eligible_coordinate_days':scalar(db,'SELECT coalesce(sum(visits),0) FROM gy SEMI JOIN eligible_g USING(gx,gy,basis)')}
    for r in (7,5):
        for k in (1,3):
            counts[f'Fle{r}_min{k}']=scalar(db,f"""SELECT count(DISTINCT (gx,gy)) FROM
              (SELECT gx,gy,basis FROM initial_g GROUP BY ALL
              HAVING count(*) FILTER(WHERE f>7)>={k} AND count(*) FILTER(WHERE f<={r})>={k})""")
    return counts

def panel(db,ref,minsp):
    return db.sql(f"""WITH r AS (SELECT *,CASE WHEN f>7 THEN 'wet' ELSE 'ref' END grp FROM initial_g WHERE f>7 OR f<={ref}),
       sizes AS (SELECT gx,gy,basis,count(*) FILTER(WHERE grp='wet') nw,count(*) FILTER(WHERE grp='ref') nr FROM r GROUP BY ALL HAVING nw>={minsp} AND nr>={minsp}),
       counts AS (SELECT h.gx,h.gy,h.basis,h.y,sum(hits) FILTER(WHERE grp='wet') hw,sum(hits) FILTER(WHERE grp='ref') hr FROM gh h JOIN r USING(gx,gy,basis,species) GROUP BY ALL)
       SELECT y.*,s.nw,s.nr,100.*coalesce(c.hw,0)/(s.nw*y.visits) wet,100.*coalesce(c.hr,0)/(s.nr*y.visits) ref
       FROM gy y JOIN sizes s USING(gx,gy,basis) LEFT JOIN counts c USING(gx,gy,basis,y)""").df()

def centers(p):
    out=p[['gx','gy']].drop_duplicates().copy()
    out['lon'],out['lat']=Transformer.from_crs(6933,4326,always_xy=True).transform((out.gx.to_numpy()+.5)*1000,(out.gy.to_numpy()+.5)*1000)
    return out

def main():
    db,manifest=dk.source();prep=prepare(db)
    support=[]
    # All six input-only support counts regardless of resulting effect.
    for km in (1,2,5):
        for anchor in (False,True):
            s=build(db,km,anchor);support.append(s)
            print('GRID_SUPPORT='+json.dumps(s,separators=(',',':')),flush=True)
    (OUT/'grid_support.json').write_text(json.dumps({'source':manifest,'prepare':prep,'support':support},indent=2,allow_nan=False))
    cohorts={}
    for anchor in (False,True):
        build(db,1,anchor)
        for ref,minsp in [(7,1),(7,3),(5,1),(5,3)]:
            p=panel(db,ref,minsp)
            if p.empty:continue
            p=p.merge(centers(p),on=['gx','gy'],validate='m:1')
            cohorts[f'{"anchor" if anchor else "all"}_Fle{ref}_min{minsp}']=p
    if not cohorts:return
    pts=pd.concat([p[['lat','lon']] for p in cohorts.values()]).drop_duplicates().reset_index(drop=True)
    pts,light=old.lights(pts)
    coords={k:old.coords(p,pts) for k,p in cohorts.items()}
    bare={k:{'n':len(g),'base':old.contrast(g) if len(g) else None} for k,g in coords.items()}
    (OUT/'grid_base.json').write_text(json.dumps({'support':support,'light':light,'results':bare},indent=2,allow_nan=False))
    for k,v in bare.items():print('GRID_BASE_'+k+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)
    ep=pd.concat([p[['lat','lon']] for p in coords.values() if len(p)]).drop_duplicates().reset_index(drop=True)
    if ep.empty:return
    ep,b=env.built(ep);ep,w=common.water(ep)
    result={}
    for k,g in coords.items():
        if g.empty:continue
        q=g.merge(ep,on=['lat','lon'],validate='1:1').dropna(subset=env.BUILT+env.WATER)
        z={'n_original':len(g),'n_complete':len(q),'specs':{}}
        for block in ['block25000','block50000','block100000']:
            z['specs'][block]={'base':env.fit(q,env.CONTROLS,block=block),'adjusted':env.fit(q,env.CONTROLS+env.BUILT+env.WATER,block=block),
               'area':audit.compact(audit.fit(q,'water_area_delta',block=block)),
               'freq':audit.compact(audit.fit(q,'water_freq_delta',block=block))}
        z['overlap']={}
        for mod in ['water_area_delta','water_freq_delta']:
            z['overlap'][mod]={}
            for cut in (.5,1.):
                ov=audit.overlap(q,mod,cut);z['overlap'][mod][str(cut)]={'all':ov['all_nonexpanding'],'common':ov['common_within_block'],'fit':audit.compact(ov['fit_common'])}
        result[k]=z
        print('GRID_RESULT_'+k+'='+json.dumps(z,separators=(',',':'),allow_nan=False),flush=True)
    (OUT/'grid_environment.json').write_text(json.dumps({'source':manifest,'prepare':prep,'support':support,'built':b,'water':w,'results':result},indent=2,allow_nan=False))
if __name__=='__main__':main()
