#!/usr/bin/env python3
"""Candidate-blind ALAN moisture contrasts on same source-site and survey years.
Run with the original annual.duckdb; --self-test uses SQLite synthetic data only.
Dependencies: numpy, pandas, scipy, duckdb (real runs). No candidate labels read.
"""
import argparse
import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t

TRAIT_BLOB = '72ee46c92794d4bb70069b043e0afd3f349c09d4'
EPS = 1e-8
OUTCOMES = ['wet', 'reference', 'difference', 'common_mean']
BASE = ['light0', 'effort', 'days', 'spring', 'summer', 'autumn',
        'start', 'span', 'years', 'island', 'nw', 'nr']
CLIMATE = ['temp_mean', 'rain_mean', 'temp_trend', 'rain_trend', 'built0', 'built']


def traits(path):
    blob = Path(path).read_bytes()
    assert hashlib.sha1(b'blob ' + str(len(blob)).encode() + b'\0' + blob).hexdigest() == TRAIT_BLOB
    x = pd.read_csv(path, usecols=['sp', 'indicator'], dtype={'sp': str})
    assert len(x) == x.sp.nunique() == 3901
    x['indicator'] = pd.to_numeric(x.indicator, errors='coerce')
    x = x.dropna(subset=['indicator'])
    assert len(x) == 1928 and x.indicator.gt(7).sum() == 363 and x.indicator.le(5).sum() == 1173
    return x


def install_traits(db, x):
    db.execute('CREATE TEMP TABLE trait_roster (sp VARCHAR PRIMARY KEY, f DOUBLE)')
    db.executemany('INSERT INTO trait_roster VALUES (?, ?)', list(x[['sp', 'indicator']].itertuples(index=False, name=None)))


def query(db, sql):
    cur = db.execute(sql)
    return pd.DataFrame(cur.fetchall(), columns=[d[0] for d in cur.description])


def panel(db, mode, reference_max, min_species):
    assert mode in ('full', 'early') and reference_max in (5, 7) and min_species in (1, 3)
    lo, span = (1992, 20) if mode == 'full' else (2005, 10)
    # All comparisons use a shared survey denominator and same actual observation years.
    early_gate = '' if mode == 'full' else 'AND site IN (SELECT site FROM valid_years WHERE y <= 2004 GROUP BY site HAVING COUNT(*) >= 2)'
    roster_window = 's.y BETWEEN 1992 AND 2024' if mode == 'full' else 's.y BETWEEN 1992 AND 2004'
    sql = f'''
    WITH valid_years AS (
      SELECT site, unit_id, block, land_class, y, visits, richness, dn,
        month_fraction_3+month_fraction_4+month_fraction_5 AS spring,
        month_fraction_6+month_fraction_7+month_fraction_8 AS summer,
        month_fraction_9+month_fraction_10+month_fraction_11 AS autumn
      FROM year_surveys WHERE y BETWEEN 1992 AND 2024 AND visits>0 AND richness>0
        AND dn IS NOT NULL AND block IS NOT NULL AND unit_id IS NOT NULL
        AND month_fraction_3 IS NOT NULL AND month_fraction_4 IS NOT NULL
        AND month_fraction_5 IS NOT NULL AND month_fraction_6 IS NOT NULL
        AND month_fraction_7 IS NOT NULL AND month_fraction_8 IS NOT NULL
        AND month_fraction_9 IS NOT NULL AND month_fraction_10 IS NOT NULL
        AND month_fraction_11 IS NOT NULL),
    eligible AS (SELECT site FROM valid_years WHERE y BETWEEN {lo} AND 2024
       {early_gate} GROUP BY site HAVING COUNT(*)>=5 AND MAX(y)-MIN(y)>={span}),
    roster AS (SELECT DISTINCT h.site, h.sp, CASE WHEN t.f>7 THEN 'wet' ELSE 'reference' END AS grp
       FROM year_hits h JOIN trait_roster t ON h.sp=t.sp
       JOIN valid_years s ON h.site=s.site AND h.y=s.y JOIN eligible e ON h.site=e.site
       WHERE ({roster_window}) AND h.hits>0 AND (t.f>7 OR t.f<={reference_max})),
    sizes AS (SELECT site, SUM(CASE WHEN grp='wet' THEN 1 ELSE 0 END) AS nw,
       SUM(CASE WHEN grp='reference' THEN 1 ELSE 0 END) AS nr FROM roster GROUP BY site),
    counts AS (SELECT h.site,h.y,
       SUM(CASE WHEN r.grp='wet' THEN h.hits ELSE 0 END) AS hw,
       SUM(CASE WHEN r.grp='reference' THEN h.hits ELSE 0 END) AS hr
       FROM year_hits h JOIN roster r ON h.site=r.site AND h.sp=r.sp
       WHERE h.y BETWEEN {lo} AND 2024 GROUP BY h.site,h.y)
    SELECT s.*,z.nw,z.nr,COALESCE(c.hw,0) AS hw,COALESCE(c.hr,0) AS hr
       FROM valid_years s JOIN sizes z ON s.site=z.site
       LEFT JOIN counts c ON s.site=c.site AND s.y=c.y
       WHERE s.y BETWEEN {lo} AND 2024 AND z.nw>={min_species} AND z.nr>={min_species}
       ORDER BY s.site,s.y
    '''
    x = query(db, sql)
    if x.empty:
        return x
    assert not x.duplicated(['site', 'y']).any(), 'duplicate survey years'
    assert x.groupby('site').nw.nunique().eq(1).all() and x.groupby('site').nr.nunique().eq(1).all()
    assert x.hw.between(0, x.visits*x.nw).all() and x.hr.between(0, x.visits*x.nr).all()
    assert x[['dn', 'visits', 'richness', 'spring', 'summer', 'autumn']].apply(lambda a: np.isfinite(a).all()).all()
    x['wet'] = 100*x.hw/(x.visits*x.nw)
    x['reference'] = 100*x.hr/(x.visits*x.nr)
    x['difference'] = x.wet-x.reference
    x['common_mean'] = (x.wet+x.reference)/2
    return x


def slope(y, v):
    y, v = np.asarray(y, float), np.asarray(v, float)
    yc = y-y.mean()
    return 10*np.dot(yc, v-v.mean())/np.dot(yc, yc)


def coordinates(x, env=None):
    if x.empty:
        return pd.DataFrame()
    if env is not None:
        x = x.merge(env, on=['unit_id', 'y'], how='left', validate='m:1')
        # Do not silently change the years or the group roster after seeing outcomes.
        good = np.isfinite(x[['air', 'prate', 'built0', 'built']]).all(axis=1)
        x = x[good.groupby(x.site).transform('all')].copy()
    rows = []
    for site, z in x.groupby('site', sort=False):
        z = z.sort_values('y'); y = z.y.to_numpy()
        assert len(y) >= 5 and len(set(y)) == len(y)
        assert z.unit_id.nunique() == z.block.nunique() == z.land_class.nunique() == 1
        d = dict(site=site, unit_id=z.unit_id.iloc[0], block=z.block.iloc[0],
                 island=float(z.land_class.iloc[0]=='island'), light=slope(y,z.dn),
                 light0=float(z.dn.iloc[0]), effort=slope(y,np.log(z.richness)),
                 days=slope(y,np.log(z.visits)), start=int(y[0]), span=int(y[-1]-y[0]),
                 years=len(y), nw=float(z.nw.iloc[0]), nr=float(z.nr.iloc[0]))
        for k in OUTCOMES+['spring','summer','autumn']:
            d[k] = slope(y,z[k])
        if env is not None:
            d.update(temp_mean=z.air.mean(),rain_mean=86400*z.prate.mean(),
                     temp_trend=slope(y,z.air),rain_trend=86400*slope(y,z.prate),
                     built0=z.built0.mean(),built=z.built.mean())
        rows.append(d)
    if not rows:
        return pd.DataFrame()
    s = pd.DataFrame(rows)
    assert s.groupby('unit_id').block.nunique().eq(1).all()
    c = s.drop(columns='site').groupby(['unit_id','block'],as_index=False).mean()
    assert np.allclose(c.wet-c.reference,c.difference,atol=1e-10)
    return c


def fit(c, controls):
    if c.empty:
        return None
    c = c.dropna(subset=['light',*controls,*OUTCOMES]).copy()
    c = c.groupby('block').filter(lambda z: len(z)>1 and z.light.max()-z.light.min()>EPS).copy()
    n, g = len(c), c.block.nunique()
    if g < 5 or n <= g+len(controls)+1:
        return None
    # Within-block common design; residualize nuisance variables by SVD.
    a = c[['light',*controls,*OUTCOMES]] - c.groupby('block')[['light',*controls,*OUTCOMES]].transform('mean')
    x = a.light.to_numpy()/10
    z = a[controls].to_numpy()
    if z.shape[1]:
        norm = np.linalg.norm(z,axis=0); keep=norm>EPS
        z=z[:,keep]/norm[keep]
        u,s,_ = np.linalg.svd(z,full_matrices=False)
        rank=int(np.sum(s>1e-9*s[0])) if len(s) else 0; q=u[:,:rank]
        x=x-q@(q.T@x)
    else:
        rank=0; q=np.empty((n,0))
    xx=float(x@x); df=n-g-rank-1
    if xx<=EPS or df<=0:
        return None
    out={}
    for k in OUTCOMES:
        y=a[k].to_numpy(); y=y-q@(q.T@y)
        beta=float(x@y/xx); err=y-beta*x
        scores=pd.Series(x*err,index=c.index).groupby(c.block).sum()
        se=float(np.sqrt(g/(g-1)*(n-1)/df*np.sum(scores**2))/xx)
        h=float(t.ppf(.975,g-1)*se)
        out[k]={'beta':beta,'se':se,'ci':[beta-h,beta+h]}
    assert np.isclose(out['wet']['beta']-out['reference']['beta'],out['difference']['beta'],atol=1e-9)
    return {'coordinates':n,'blocks':g,'nuisance_rank':rank,'residual_df':df,'outcomes':out}


def summary(c):
    if c.empty:
        return {'coordinates':0}
    d=c[c.difference<-EPS]; wetneg=d.wet<-EPS; refneg=d.reference<-EPS
    return {'coordinates':len(c),'blocks':int(c.block.nunique()),
            'mean_slopes':{k:float(c[k].mean()) for k in OUTCOMES},
            'relative_decline':len(d),'both_decline_candidate_more':int((wetneg&refneg).sum()),
            'wet_declines_reference_nonnegative':int((wetneg&~refneg).sum()),
            'wet_nonnegative_lags_reference':int((~wetneg).sum())}


def self_test():
    db=sqlite3.connect(':memory:')
    cols=', '.join('month_fraction_'+str(i)+' DOUBLE' for i in range(3,12))
    db.execute('CREATE TABLE year_surveys(site INT,unit_id INT,block INT,land_class TEXT,y INT,visits INT,richness INT,dn DOUBLE,'+cols+')')
    db.execute('CREATE TABLE year_hits(site INT,y INT,sp TEXT,hits INT)')
    # Future-only wet plant must not enter early roster; unknown/intermediate must not enter dry contrast.
    install_traits(db,pd.DataFrame({'sp':['W','R','M','FutureW'],'indicator':[8.,4.,6.,9.]}))
    for site in range(12):
        for y in (1992,1998,2005,2010,2015,2020,2024):
            db.execute('INSERT INTO year_surveys VALUES ('+','.join(['?']*17)+')', (site,site,site//2,'mainland',y,10,20,10+(site%2)*(y-1992)/10,*([1/12]*9)))
            for sp,h in [('W',0 if y==2024 else 2),('R',3),('M',1),('Unknown',9),('FutureW',8 if y>=2005 else 0)]:
                if h: db.execute('INSERT INTO year_hits VALUES (?,?,?,?)',(site,y,sp,h))
    full=panel(db,'full',7,1); early=panel(db,'early',5,1)
    assert len(full)==84 and len(early)==60
    assert full.nw.eq(2).all() and full.nr.eq(2).all()
    assert early.nw.eq(1).all() and early.nr.eq(1).all()
    assert early.loc[early.y==2024,'wet'].eq(0).all()
    assert early.reference.eq(30).all() and early.loc[early.y<2024,'wet'].eq(20).all()
    c=coordinates(early); assert len(c)==12 and c.difference.lt(0).all()
    assert fit(c,[]) is not None
    assert panel(db,'early',5,3).empty
    print(json.dumps({'test':'PASS','synthetic_only':True,'full_site_years':len(full),'early_site_years':len(early),'early_coordinates':len(c),'early_summary':summary(c)},indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--db',type=Path);p.add_argument('--traits',type=Path)
    p.add_argument('--out',type=Path);p.add_argument('--environment-csv',type=Path)
    p.add_argument('--self-test',action='store_true');a=p.parse_args()
    if a.self_test: self_test();return
    if not all([a.db,a.traits,a.out]):p.error('--db, --traits and --out required')
    import duckdb
    db=duckdb.connect(str(a.db),read_only=True);install_traits(db,traits(a.traits))
    env=None
    if a.environment_csv:
        env=pd.read_csv(a.environment_csv,usecols=['unit_id','y','air','prate','built0','built'])
        assert not env.duplicated(['unit_id','y']).any()
    a.out.mkdir(parents=True,exist_ok=True);results={}
    for mode in ('full','early'):
        for ref in (7,5):
            for m in (1,3):
                key=f'{mode}_Fle{ref}_min{m}';x=panel(db,mode,ref,m);c=coordinates(x)
                # Save aggregates, not coordinates or individual records.
                rec={'site_years':len(x),'source_sites':int(x.site.nunique()) if len(x) else 0,
                     'unadjusted':summary(c),'block_only':fit(c,[]),'survey_adjusted':fit(c,BASE),
                     'climate_adjusted':None}
                if not c.empty:
                    b=c[c.light>EPS];rec['brightening']=summary(b);rec['brightening_adjusted']=fit(b,BASE)
                if env is not None:
                    ec=coordinates(x,env);rec['environment_common_support']=summary(ec)
                    rec['climate_adjusted']=fit(ec,BASE+CLIMATE)
                    rec['environment_same_support_without_climate']=fit(ec,BASE)
                results[key]=rec
    (a.out/'results.json').write_text(json.dumps({'trait_blob':TRAIT_BLOB,'input_db':a.db.name,'candidate_labels_used':False,'results':results},indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
