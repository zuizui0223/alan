#!/usr/bin/env python3
"""Reconstruct Florabank and compare common-support models of light, built surface and water.
Original source-site roster from 1992–2004, trends 2005–2024. No candidate labels.
"""
import json, hashlib, sys, zipfile, shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import Window
from pyproj import Transformer
from scipy.stats import t
import alan_florabank_moisture_replay_20261130 as old

WORK,OUT=old.WORK,old.OUT
CONTROLS=['light0','effort','days','span','years','spring','summer','autumn','nw','nr','initial_wet','initial_ref']
BUILT=['built0','built_delta']
WATER=['water_area0','water_freq0','water_area_delta','water_freq_delta']
OUTCOMES=['wet','ref','difference']
WYEARS=[2004,2005,2006,2021,2022,2023]
ARCHIVE_SHA='0560cb74a39c755c05df45c7e7321cc69cf83325972f720f3cb546b489b64adf'
LIGHT_SHA={2004:'376af27e6a3cd730876db71f0b89826ca2205eb95338ed7c1af2fb768a9ed9d1',2005:'954b51f8907f173e9691cd7c9ee4806420f42b0f32fa6946d128517db36f8277',2006:'f2d61acbcfdcc82f2a6864333248d93cbf49ee24e0151f17c538bed02aa28e8d',2022:'864f8423b7c192a43e25e9f3fe532fe9ccd4fa099feed3489e9f394781e368dc',2023:'0158178834e45b596e7f21f7a8bb0621270e22444ff5520624be6a53bf9d2cf7',2024:'a7fc013c99a2e4cca4fa0472198b2ce53f97a87d070ab499dbb4c2933bc8a31d'}

def prepare():
    db,manifest=old.source();assert manifest['sha256']==ARCHIVE_SHA
    audit=old.roster(db);assert audit['eligible']==331 and audit['trait_species_joined']==793
    pts=db.sql('SELECT DISTINCT lat,lon FROM eligible').df()
    pts,light=old.lights(pts);assert {x['year']:x['sha256'] for x in light}==LIGHT_SHA
    for refmax,minsp in [(7,1),(7,3),(5,1),(5,3)]:
        g=old.coords(old.panel(db,refmax,minsp),pts)
        assert len(g)=={(7,1):327,(7,3):307,(5,1):318,(5,3):292}[refmax,minsp]
        g.to_csv(WORK/f'cohort_{refmax}_{minsp}.csv',index=False)
    pts[['lat','lon']].to_csv(WORK/'points.csv',index=False)
    (OUT/'source_manifest.json').write_text(json.dumps({'plants':manifest,'support':audit,'light':light},indent=2))
    print('REPLAY_SUPPORT='+json.dumps(audit),flush=True)

def built(pts):
    prefix='https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/GHSL/GHS_BUILT_S_GLOBE_R2023A/'
    sources=[]
    for year in [2000,2020]:
        stem=f'GHS_BUILT_S_E{year}_GLOBE_R2023A_54009_1000'
        url=prefix+stem+'/V1-0/'+stem+'_V1_0.zip'
        p=WORK/f'built{year}.zip'; m=old.download(url,p)
        if year==2020: assert m['sha256']=='d61ce2e88cf7441b062c0fbd9624c98618c682f4f6bee5522663669d4cd11fe0'
        with zipfile.ZipFile(p) as z:
            names=[n for n in z.namelist() if n.lower().endswith('.tif')]
            assert len(names)==1
            q=WORK/f'built{year}.tif'
            with z.open(names[0]) as src,open(q,'wb') as dst:shutil.copyfileobj(src,dst)
        with rasterio.open(q) as ds:
            x,y=Transformer.from_crs(4326,ds.crs,always_xy=True).transform(pts.lon.to_numpy(),pts.lat.to_numpy())
            vals=np.array([float(v[0]) if not np.ma.is_masked(v[0]) else np.nan for v in ds.sample(zip(x,y),masked=True)])
        vals[(vals<0)|(vals>1e6)]=np.nan
        pts[f'built{year}']=vals/1e4 # % of 1 km²
        sources.append(dict(m,year=year))
    pts['built0']=pts.built2000
    pts['built_delta']=pts.built2020-pts.built2000
    return pts,sources

def water(pts):
    # Same GLAD annual percent source and 1 km window convention as historical analysis.
    def one(year):
        p=WORK/f'water{year}.tif';url=f'https://storage.googleapis.com/earthenginepartners-hansen/waterC2/60N_000E/{year}_percent.tif'
        m=old.download(url,p)
        rows=[]
        with rasterio.open(p) as ds:
            assert ds.nodata==255 and abs(ds.transform.c)<1e-6 and abs(ds.transform.f-60)<1e-6
            for i,r in pts.iterrows():
                rr,cc=ds.index(r.lon,r.lat)
                ry=round(.5/(111.32*abs(ds.transform.e)))
                rx=round(.5/(111.32*np.cos(np.deg2rad(r.lat))*ds.transform.a))
                if rr-ry<0 or cc-rx<0 or rr+ry>=ds.height or cc+rx>=ds.width:
                    rows.append((i,np.nan,np.nan));continue
                a=ds.read(1,window=Window(cc-rx,rr-ry,2*rx+1,2*ry+1));v=a[a<=100]
                ok=len(v)/a.size>=.8
                rows.append((i,100*(v>=50).mean() if ok else np.nan,v.mean() if ok else np.nan))
        return year,pd.DataFrame(rows,columns=['i','area','freq']).set_index('i'),dict(m,year=year)
    sources=[];tab=pts.copy()
    with ThreadPoolExecutor(max_workers=2) as ex:
        for y,a,m in ex.map(one,WYEARS):
            tab[f'area{y}']=a.area;tab[f'freq{y}']=a.freq;sources.append(m)
            print('WATER_SOURCE='+json.dumps(m),flush=True)
    for k in ['area','freq']:
        tab[f'water_{k}0']=tab[[f'{k}{y}' for y in WYEARS[:3]]].mean(axis=1,skipna=False)
        tab[f'water_{k}1']=tab[[f'{k}{y}' for y in WYEARS[3:]]].mean(axis=1,skipna=False)
        tab[f'water_{k}_delta']=tab[f'water_{k}1']-tab[f'water_{k}0']
    return tab,sources

def fit(q,cols,exposure='delta',block='block25000',categorical=False,modifier=None):
    q=q.copy()
    if categorical:
        q=q[q.delta>-1].copy()
        q['x']=q.delta.ge(1).astype(float)
    else:q['x']=q[exposure]/10
    targets=['x']
    if modifier:
        # Center at observed sample mean; effect at that mean and per 1 SD modifier.
        m=q[modifier].mean();mod_sd=q[modifier].std()
        if not mod_sd>0:return None
        q['modifier_z']=(q[modifier]-m)/mod_sd
        q['interaction']=q.x*q.modifier_z
        targets.append('interaction')
        cols=list(dict.fromkeys(cols+[modifier]))
    q=q.dropna(subset=targets+cols+OUTCOMES)
    q=q.groupby(block).filter(lambda x:len(x)>1 and x.x.max()-x.x.min()>1e-8).copy()
    n=len(q);nb=q[block].nunique()
    if nb<5 or n<=nb+len(cols)+len(targets):return None
    use=targets+cols+OUTCOMES
    z=q[use]-q.groupby(block)[use].transform('mean')
    X=z[targets].to_numpy();C=z[cols].to_numpy()
    norm=np.linalg.norm(C,axis=0);C=C[:,norm>1e-8]/norm[norm>1e-8]
    u,s,_=np.linalg.svd(C,full_matrices=False);rank=int((s>1e-9*s[0]).sum()) if len(s) else 0;u=u[:,:rank]
    X=X-u@(u.T@X);df=n-nb-rank-len(targets)
    if np.linalg.matrix_rank(X)<len(targets) or df<=0:return None
    inv=np.linalg.inv(X.T@X);result={'n':n,'blocks':nb,'rank':rank,'estimates':{}}
    if modifier:result['modifier']={'name':modifier,'mean':float(m),'sd':float(mod_sd)}
    for k in OUTCOMES:
        Y=z[k].to_numpy();Y=Y-u@(u.T@Y);b=inv@(X.T@Y);e=Y-X@b
        score=pd.DataFrame(X*e[:,None],index=q.index).groupby(q[block]).sum().to_numpy()
        cov=nb/(nb-1)*(n-1)/df*inv@(score.T@score)@inv
        se=np.sqrt(np.maximum(0,np.diag(cov)));half=t.ppf(.975,nb-1)*se
        result['estimates'][k]={name:{'beta':float(b[i]),'ci':[float(b[i]-half[i]),float(b[i]+half[i])]} for i,name in enumerate(targets)}
    for name in targets:assert abs(result['estimates']['wet'][name]['beta']-result['estimates']['ref'][name]['beta']-result['estimates']['difference'][name]['beta'])<1e-8
    return result

def stage(level):
    pts=pd.read_csv(WORK/'points.csv')
    if level=='built':
        pts,src=built(pts);pts.to_csv(WORK/'built.csv',index=False)
    else:
        pts=pd.read_csv(WORK/'built.csv')
        pts,src=water(pts);pts.to_csv(WORK/'water.csv',index=False)
    cov=BUILT+(WATER if level=='water' else [])
    results={}
    for refmax,minsp in [(7,1),(7,3),(5,1),(5,3)]:
        g=pd.read_csv(WORK/f'cohort_{refmax}_{minsp}.csv').merge(pts,on=['lat','lon'],validate='1:1')
        g=g.dropna(subset=cov+CONTROLS+OUTCOMES+['delta','delta_single'])
        rr={'complete_coordinates':len(g),'mean_environment':{k:float(g[k].mean()) for k in cov},'specifications':{}}
        for block in ('block25000','block50000','block100000'):
            for exposure in ('delta','delta_single'):
                key=f'{block}_{exposure}'
                rr['specifications'][key]={'survey_only':fit(g,CONTROLS,exposure,block),'built':fit(g,CONTROLS+BUILT,exposure,block)}
                if level=='water':rr['specifications'][key]['built_water']=fit(g,CONTROLS+BUILT+WATER,exposure,block)
            rr['specifications'][block+'_bright_stable']={'survey_only':fit(g,CONTROLS,block=block,categorical=True),'adjusted':fit(g,CONTROLS+cov,block=block,categorical=True)}
        # Prespecified candidate modifiers, not a search over outcome-selected cutoffs.
        rr['modifiers']={}
        for mod in ['built0','built_delta']+(['water_area0','water_area_delta'] if level=='water' else []):
            rr['modifiers'][mod]=fit(g,CONTROLS+cov,modifier=mod)
        rr['correlation_delta_built']=float(g.delta.corr(g.built_delta))
        results[f'Fle{refmax}_min{minsp}']=rr
    out={'stage':level,'sources':src,'candidate_labels_used':False,'results':results}
    (OUT/(level+'_results.json')).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    compact={k:{'n':v['complete_coordinates'],'environment':v['mean_environment'],'correlation_delta_built':v['correlation_delta_built'],
       'continuous':v['specifications']['block25000_delta'],'bright_stable':v['specifications']['block25000_bright_stable'],'modifiers':v['modifiers']} for k,v in results.items()}
    print('ENV_'+level.upper()+'='+json.dumps(compact,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':
    mode=sys.argv[3]
    if mode=='prepare':prepare()
    else:stage(mode)
