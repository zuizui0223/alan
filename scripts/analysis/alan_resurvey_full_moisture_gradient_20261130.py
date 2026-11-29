#!/usr/bin/env python3
"""Widen trait coverage without changing the original German resurvey result.
Use full original European EIV table only if its published prior hash matches.
Two estimands: fixed initial wet/reference roster cover gap; within-plot continuous F gradient.
1992+ for light, 1999+ for water; >=10 years. No sign-based cohort selection.
"""
import json,hashlib,sys,time
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.stats import t
import alan_resurvey_germany_cover_20261130 as ger
import alan_florabank_moisture_replay_20261130 as old
WORK,OUT=old.WORK,old.OUT
EIV_URL='https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv'
EIV_SHA='ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba'
GBASE=['n_species','f_mean','f_span','initial_mean','initial_f_slope','span','early','log_area']
GBOTH=['gradient','gradient_baseline_adjusted']
CBOTH=['wet','ref','difference']
# Bounded retries for the existing public original inputs.
download0=old.download
def download(url,dest,md5=None):
    for attempt in range(3):
        try:return download0(url,dest,md5)
        except Exception:
            if attempt==2:raise
            time.sleep(2**attempt)
old.download=download

def full_traits(frozen):
    path=WORK/'EIV_Europe.csv'
    rec={'url':EIV_URL,'expected_sha256':EIV_SHA,'used':False}
    try:
        m=download(EIV_URL,path);rec.update(m)
        b=path.read_bytes();rec['sha256']=hashlib.sha256(b).hexdigest()
        if rec['sha256']!=EIV_SHA:raise ValueError('author file differs from frozen historical hash')
        x=pd.read_csv(path,index_col=0,encoding='latin1')
        assert 'MOIST' in x.columns and len(x)>=8000, (len(x), list(x.columns))
        q=pd.to_numeric(x.MOIST,errors='coerce')
        q=q[q.between(1,12)]
        valid={}
        q.index=q.index.map(lambda k:str(k).strip())
        for k,a in q.groupby(level=0):
            if a.nunique()==1:valid[str(k)]=float(a.iloc[0])
        assert len(valid)>5000
        overlap=set(valid)&set(frozen);diff=[k for k in overlap if abs(valid[k]-frozen[k])>1e-8]
        rec.update(used=True,rows=len(x),numeric_valid_names=len(valid),shared_frozen_names=len(overlap),shared_conflicts=len(diff))
        return valid,rec
    except Exception as e:
        rec.update(error=repr(e));return None,rec

def gradients(p,v,traits):
    x=v[v.layer.eq(6)&v.oid.isin(set(p.early_id)|set(p.late_id))]
    group=x.groupby(['oid','species']).cover
    val=group.first();bad=(group.nunique(dropna=False)>1)|~val.between(0,100)
    look={}
    for (oid,sp),c in val.items():look.setdefault(oid,{})[sp]=None if bad.loc[(oid,sp)] else float(c)
    rows=[];reject={'missing_layer':0,'invalid_cover':0,'f_support':0,'baseline_collinear':0}
    for r in p.to_dict('records'):
        a,b=look.get(r['early_id']),look.get(r['late_id'])
        if not a or not b:reject['missing_layer']+=1;continue
        sp=[s for s in a if s in traits]
        f=np.array([traits[s] for s in sp],float)
        if len(f)<5 or np.ptp(f)<2 or len(np.unique(f))<3:reject['f_support']+=1;continue
        if any(a[s] is None or b.get(s,0.) is None for s in sp):reject['invalid_cover']+=1;continue
        c=np.array([a[s] for s in sp],float);d=np.array([b.get(s,0.) for s in sp],float)
        y=10*(d-c)/r['span'];fc=f-f.mean();ff=fc@fc
        beta=float(fc@y/ff);initial_beta=float(fc@c/ff)
        # Baseline cover sensitivity within the plot. Does not imply causal conditioning.
        z=np.log1p(c);z-=z.mean()
        x=fc-z*(z@fc)/(z@z) if z@z>1e-10 else fc
        if x@x<1e-8:reject['baseline_collinear']+=1;continue
        r.update(n_species=len(sp),f_mean=float(f.mean()),f_span=float(np.ptp(f)),initial_mean=float(c.mean()),
                 initial_f_slope=initial_beta,log_area=float(np.log(r['area'])),
                 gradient=beta,gradient_baseline_adjusted=float(x@y/(x@x)))
        rows.append(r)
    return pd.DataFrame(rows),reject

def descript(g,kind):
    if g.empty:return {'plots':0}
    outcomes=GBOTH if kind=='gradient' else CBOTH
    return {'plots':len(g),'projects':int(g.project.nunique()),'coordinates':int(g[['lat','lon']].drop_duplicates().shape[0]),
      'project_coordinate_year_pairs':int(g[['project','lat','lon','early','late']].drop_duplicates().shape[0]),
      'marked_methods_1_2':int(g.permanent.sum()),'median_span':float(g.span.median()),
      'plot_mean':{k:float(g[k].mean()) for k in outcomes},
      'project_equal_mean':{k:float(g.groupby('project')[k].mean().mean()) for k in outcomes}}

def fit(g,kind,block_km,water=False,mod=None,support_only=False):
    if g.empty:return {'status':'empty'}
    outcomes=GBOTH if kind=='gradient' else CBOTH
    cols=(GBASE if kind=='gradient' else ger.BASE)+['light0']
    if water:cols+=['area_early','freq_early','water_area_delta','water_freq_delta']
    keys=['project','lat','lon','early','late']
    q=g.groupby(keys,as_index=False)[list(dict.fromkeys(cols+outcomes+['delta']))].mean()
    q=q.dropna(subset=cols+outcomes+['delta'])
    x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(q.lon.to_numpy(),q.lat.to_numpy())
    q['block']=np.floor(x/(1000*block_km)).astype('int64')*100000+np.floor(y/(1000*block_km)).astype('int64')
    initial={'units':len(q),'blocks':int(q.block.nunique()),'projects':int(q.project.nunique())}
    while len(q):
        n=len(q)
        q=q.groupby('project').filter(lambda v:len(v)>1).groupby('block').filter(lambda v:len(v)>1)
        if len(q)==n:break
    n=len(q);B=q.block.nunique();P=q.project.nunique()
    q['x']=q.delta/10;targets=['x']
    if mod:q['xz']=q.x*q[mod];targets.append('xz')
    out={'before_singletons':initial,'units':n,'blocks':B,'projects':P}
    if B<5 or P<5:
        return dict(out,status='insufficient_groups')
    if n<=B+P+len(cols)+len(targets):
        return dict(out,status='conservative_df_gate')
    C=np.column_stack([np.ones(n),pd.get_dummies(q.project,dtype=float),pd.get_dummies(q.block,dtype=float),q[cols].to_numpy()])
    norm=np.linalg.norm(C,axis=0);C=C[:,norm>1e-10]/norm[norm>1e-10]
    U,s,_=np.linalg.svd(C,full_matrices=False);rank=int((s>1e-9*s[0]).sum());U=U[:,:rank]
    X=q[targets].to_numpy();X=X-U@(U.T@X);df=n-rank-len(targets)
    if df<=0 or np.linalg.matrix_rank(X)<len(targets):
        return dict(out,status='rank_or_df_failure',df=df)
    i=X[:,-1] if len(targets)==1 else X[:,1]-X[:,0]*(X[:,0]@X[:,1])/(X[:,0]@X[:,0])
    if i@i<1e-9:return dict(out,status='no_exposure_information')
    infob=pd.Series(i**2,index=q.index).groupby(q.block).sum()
    infop=pd.Series(i**2,index=q.index).groupby(q.project).sum()
    informative_b=int((infob>max(1e-10,infob.sum()*1e-9)).sum())
    informative_p=int((infop>max(1e-10,infop.sum()*1e-9)).sum())
    out.update(df=df,informative_blocks=informative_b,informative_projects=informative_p,
       effective_blocks=float(infob.sum()**2/(infob@infob)),max_block_information=float(infob.max()/infob.sum()),
       effective_projects=float(infop.sum()**2/(infop@infop)))
    if min(informative_b,informative_p)<5:return dict(out,status='insufficient_informative_groups')
    if support_only:return dict(out,status='eligible_design')
    iv=np.linalg.inv(X.T@X)
    out['status']='estimated';out['coefficients']={}
    for k in outcomes:
        Y=q[k].to_numpy();Y=Y-U@(U.T@Y);b=iv@(X.T@Y);e=Y-X@b
        d={}
        for cluster,G in [('block',B),('project',P)]:
            sc=pd.DataFrame(X*e[:,None],index=q.index).groupby(q[cluster]).sum().to_numpy()
            V=G/(G-1)*(n-1)/df*iv@(sc.T@sc)@iv
            se=np.sqrt(np.maximum(0,np.diag(V)));tc=t.ppf(.975,G-1)
            d[cluster]={z:{'beta':float(b[j]),'ci':[float(b[j]-tc*se[j]),float(b[j]+tc*se[j])]} for j,z in enumerate(targets)}
        out['coefficients'][k]=d
    if kind!='gradient':
        for target in targets:
            assert abs(out['coefficients']['wet']['block'][target]['beta']-out['coefficients']['ref']['block'][target]['beta']-out['coefficients']['difference']['block'][target]['beta'])<1e-8
    return out

def prepare():
    a,v,frozen=ger.source();full,manifest=full_traits(frozen)
    tables={'frozen':frozen}
    if full is not None:tables['full_exact']=full
    names=set(v.loc[v.layer.eq(6),'species'].unique())
    manifest['herb_layer_unique_names']=len(names)
    manifest['frozen_matched_names']=len(names&set(frozen))
    if full is not None:manifest['full_matched_names']=len(names&set(full))
    res={}
    for start in [1992,1999,2000]:
        p=ger.pairs(a,start)
        for key,f in tables.items():
            for ref,n in [(7,1),(7,3),(5,1),(5,3)]:
                g,reject=ger.make_cover(p,v,f,6,ref,n)
                name=f'{start}_{key}_Fle{ref}_min{n}'
                res[name]={'kind':'groups','metadata_pairs':len(p),'summary':descript(g,'groups'),'reject':reject}
                if not g.empty and start!=2000:g.to_csv(WORK/('wide_'+name+'.csv'),index=False)
            g,reject=gradients(p,v,f)
            name=f'{start}_{key}_gradient'
            res[name]={'kind':'gradient','metadata_pairs':len(p),'summary':descript(g,'gradient'),'reject':reject}
            if not g.empty and start!=2000:g.to_csv(WORK/('wide_'+name+'.csv'),index=False)
    out={'traits':manifest,'results':res}
    (OUT/'wide_cover_support.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('WIDE_TRAITS='+json.dumps(manifest,separators=(',',':')),flush=True)
    for key,v in res.items():print('WIDE_COVER_'+key+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)

def analyze():
    cohorts={p.stem.removeprefix('wide_'):pd.read_csv(p) for p in WORK.glob('wide_*.csv')}
    if not cohorts:raise ValueError('no comparable plots')
    ep,manifest=ger.light(ger.endpoints(cohorts))
    ep.to_csv(WORK/'wide_endpoint_light.csv',index=False)
    rs={};qs={}
    for k,g in cohorts.items():
        kind='gradient' if k.endswith('gradient') else 'groups'
        q=ger.joined(g,ep,False);qs[k]=q
        d={'kind':kind,'original':descript(g,kind),'complete':descript(q,kind),'models':{}}
        for b in [25,50,100]:d['models'][str(b)]=fit(q,kind,b)
        rs[k]=d
        print('WIDE_LIGHT_'+k+'='+json.dumps(d,separators=(',',':'),allow_nan=False),flush=True)
    (OUT/'wide_light_results.json').write_text(json.dumps({'light_manifest':manifest,'results':rs},indent=2,allow_nan=False))
    # Only attempt water if design support permits at least one >=1999 cohort, regardless of effect sign.
    wkeys=[]
    for k,q in qs.items():
        if not k.startswith('1999_'):continue
        for b in [25,50,100]:
            v=rs[k]['models'][str(b)]
            if v['status']=='estimated' and v['units']>v['blocks']+v['projects']+len(GBASE)+1+4+2:
                wkeys.append(k);break
    print('WIDE_WATER_GATE='+json.dumps({'eligible':wkeys,'reason':'light design and conservative count for added water terms; independent of effect direction'}),flush=True)
    if not wkeys:return
    # Same retained endpoints and light values. No new site positions.
    e=ger.endpoints({k:cohorts[k] for k in wkeys}).merge(ep,on=['lat','lon','year'],validate='1:1')
    e,wm=ger.water(e)
    results={}
    for k in wkeys:
        kind=rs[k]['kind'];q=ger.joined(cohorts[k],e,True);d={'complete':descript(q,kind),'models':{}}
        for b in [25,50,100]:
            d['models'][str(b)]={'light_on_water_support':fit(q,kind,b),'water_adjusted':fit(q,kind,b,water=True),
              'area_interaction':fit(q,kind,b,water=True,mod='water_area_delta'),
              'freq_interaction':fit(q,kind,b,water=True,mod='water_freq_delta')}
        results[k]=d
        print('WIDE_WATER_'+k+'='+json.dumps(d,separators=(',',':'),allow_nan=False),flush=True)
    (OUT/'wide_water_results.json').write_text(json.dumps({'water_manifest':wm,'results':results},indent=2,allow_nan=False))
if __name__=='__main__':
    if sys.argv[3]=='prepare':prepare()
    else:analyze()
