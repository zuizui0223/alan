#!/usr/bin/env python3
"""Frozen Florabank effect-modification stress tests; no outcome-based sample choice."""
import json,sys
import numpy as np
import pandas as pd
from scipy.stats import t
import alan_florabank_environment_20261130 as env

WORK,OUT=env.WORK,env.OUT
COLS=env.CONTROLS+env.BUILT+env.WATER
MODS=['built0','built_delta','water_area0','water_area_delta','water_freq_delta']
WSHA={2004:'b719c653d217880fa5b07c0aaa36940859cce1902cf1fbf924e4e374814bea1e',2005:'a61fceb6454bcd40b346f89873226b813cc54e4b9195efd0838a3c3954e03ad0',2006:'d4f2e8392bcfeb5ea620818891633495e43337914343402a4102d7eaee0c548c',2021:'517d66eb7e13227a919b6eb4eeb5774cbd7cf68a239c55f7a01ab0a51e824125',2022:'0d30e33f7a88c3d68d698b05bdc0860e3126a5927b519c412406cc91835f4fb0',2023:'0959891bf2e3cbd404e519199a08ffca156727d49016e4030a4cf51c95db4e10'}

def fit(g,mod,block='block25000',exposure='delta',scale=None,binary=False):
    q=g.dropna(subset=list(dict.fromkeys(COLS+['wet','ref','difference',exposure,mod,block]))).copy()
    if scale is None:
        scale=(float(q[mod].mean()),float(q[mod].std()))
    mu,sd=scale
    if not sd>0:return None
    q['x']=q[exposure]/10
    q['zmod']=(q[mod]-mu)/sd
    q['xz']=q.x*q.zmod
    covs=list(dict.fromkeys(COLS+[mod]))
    q=q.groupby(block).filter(lambda v: len(v)>1 and v.x.max()-v.x.min()>1e-8).copy()
    n=len(q);G=q[block].nunique()
    if G<5 or n<=G+len(covs)+2:return None
    cols=['x','xz']+covs+['wet','ref','difference']
    w=q[cols]-q.groupby(block)[cols].transform('mean')
    X=w[['x','xz']].to_numpy();C=w[covs].to_numpy()
    norm=np.linalg.norm(C,axis=0);C=C[:,norm>1e-8]/norm[norm>1e-8]
    u,s,_=np.linalg.svd(C,full_matrices=False)
    rank=int((s>1e-9*s[0]).sum()) if len(s) else 0;u=u[:,:rank]
    X=X-u@(u.T@X);df=n-G-rank-2
    if df<=0 or np.linalg.matrix_rank(X)<2:return None
    inv=np.linalg.inv(X.T@X);tc=t.ppf(.975,G-1)
    out={'n':n,'blocks':G,'scale':[mu,sd],'rank':rank,'df':df,'estimates':{}}
    # Information for the interaction after partialling out the light main effect.
    xi=X[:,1]-X[:,0]*(X[:,0]@X[:,1])/(X[:,0]@X[:,0])
    info=pd.Series(xi**2,index=q.index).groupby(q[block]).sum()
    out['max_block_information_share']=float(info.max()/info.sum())
    out['effective_information_blocks']=float(info.sum()**2/(info@info))
    out['max_site_information_share']=float((xi**2).max()/(xi@xi))
    out['design_condition']=float(np.linalg.cond(X))
    values=[mu-sd,mu,mu+sd,0.] if not binary else [0.,1.]
    for k in ['wet','ref','difference']:
        Y=w[k].to_numpy();Y=Y-u@(u.T@Y);b=inv@(X.T@Y);err=Y-X@b
        score=pd.DataFrame(X*err[:,None],index=q.index).groupby(q[block]).sum().to_numpy()
        V=G/(G-1)*(n-1)/df*inv@(score.T@score)@inv
        se=np.sqrt(np.maximum(0,np.diag(V)))
        def effect(v):
            a=np.array([1.,(v-mu)/sd]);est=float(a@b);e=float(np.sqrt(max(0.,a@V@a)))
            return {'value':float(v),'beta':est,'ci':[est-tc*e,est+tc*e]}
        out['estimates'][k]={'main':float(b[0]),'interaction':float(b[1]),'interaction_ci':[float(b[1]-tc*se[1]),float(b[1]+tc*se[1])],
          'interaction_p':float(2*t.sf(abs(b[1]/se[1]),G-1)) if se[1]>0 else None,'covariance':V.tolist(),'conditional':[effect(v) for v in values]}
    assert abs(out['estimates']['wet']['interaction']-out['estimates']['ref']['interaction']-out['estimates']['difference']['interaction'])<1e-8
    return out

def overlap(g,mod,cut,block='block25000'):
    """Outcome-blind: shrink vs stable, shared observed light range inside each block."""
    z=g[(g[mod]<=-cut)|(g[mod].abs()<cut)].copy()
    z['shrink']=z[mod].le(-cut).astype(float)
    def desc(a):
        if a.empty:return {'n':0,'blocks':0,'shrink_n':0,'stable_n':0}
        return {'n':len(a),'blocks':int(a[block].nunique()),'shrink_n':int(a.shrink.sum()),'stable_n':int((a.shrink==0).sum()),
            'light_quantiles_by_group':{str(int(k)):v.delta.quantile([0,.1,.5,.9,1]).tolist() for k,v in a.groupby('shrink')},
            'light_classes_by_group':{str(int(k)):{'dark':int(v.delta.le(-1).sum()),'stable':int(v.delta.abs().lt(1).sum()),'bright':int(v.delta.ge(1).sum())} for k,v in a.groupby('shrink')}}
    common=[]
    for _,v in z.groupby(block):
        a=v[v.shrink==1];b=v[v.shrink==0]
        if min(len(a),len(b))<2:continue
        lo=max(a.delta.min(),b.delta.min());hi=min(a.delta.max(),b.delta.max())
        if hi-lo<=1e-8:continue
        v=v[v.delta.between(lo,hi)]
        if v.shrink.sum()<2 or (v.shrink==0).sum()<2:continue
        # Require exposure variation separately in each category.
        if any(q.delta.max()-q.delta.min()<=1e-8 for _,q in v.groupby('shrink')):continue
        common.append(v)
    sub=pd.concat(common,ignore_index=True) if common else z.iloc[:0].copy()
    result={'cut_pp':cut,'all_nonexpanding':desc(z),'common_within_block':desc(sub),'min_2_per_group_per_block':True,
        'fit_common':fit(sub,'shrink',block=block,scale=(0.,1.),binary=True) if len(sub) else None}
    return result

def holm(fs):
    p=sorted((v['estimates']['difference']['interaction_p'],k) for k,v in fs.items() if v and v['estimates']['difference']['interaction_p'] is not None)
    d={};m=len(p);v=0.
    for i,(x,k) in enumerate(p):
        v=max(v,min(1.,x*(m-i)));d[k]=v
    return d

def compact(f):
    if f is None:return None
    d=f['estimates']['difference'];return {'n':f['n'],'blocks':f['blocks'],'scale':f['scale'],'beta':d['interaction'],'ci':d['interaction_ci'],'p':d['interaction_p'],
         'conditional':d['conditional'],'max_block_info':f['max_block_information_share'],'effective_blocks':f['effective_information_blocks'],'max_site_info':f['max_site_information_share']}

def main():
    pts=pd.read_csv(WORK/'points.csv')
    pts,b=env.built(pts);pts,w=env.water(pts)
    assert {r['year']:r['sha256'] for r in w}==WSHA
    results={}
    for ref,m in [(7,1),(7,3),(5,1),(5,3)]:
        g=pd.read_csv(WORK/f'cohort_{ref}_{m}.csv').merge(pts,on=['lat','lon'],validate='1:1').dropna(subset=COLS+['wet','ref','difference','delta','delta_single'])
        assert len(g)=={(7,1):327,(7,3):307,(5,1):318,(5,3):292}[ref,m]
        fs={mod:fit(g,mod) for mod in MODS}
        primary=fs['water_area_delta']
        assert np.isclose(primary['estimates']['difference']['interaction'],{(7,1):3.1178419559923385,(7,3):1.8825472912734829,(5,1):2.881973173085873,(5,3):1.5019591759075581}[ref,m],atol=1e-8)
        audit={'modifiers':fs,'holm_within_five':holm(fs),'correlation_water_metrics':float(g.water_area_delta.corr(g.water_freq_delta)),
            'water_area_quantiles':g.water_area_delta.quantile([0,.025,.1,.25,.5,.75,.9,.975,1]).tolist(),
            'water_freq_quantiles':g.water_freq_delta.quantile([0,.025,.1,.25,.5,.75,.9,.975,1]).tolist(),'stress':{},'leave_one_block':{},'overlap':{}}
        for mod in ['water_area_delta','water_freq_delta']:
            scale=fs[mod]['scale']
            a={}
            for label,z in [('trim_water_2.5pct',g[g[mod].between(*g[mod].quantile([.025,.975]))]),
                            ('trim_light_2.5pct',g[g.delta.between(*g.delta.quantile([.025,.975]))]),
                            ('initial_area_ge1',g[g.water_area0>=1]),
                            ('initial_light_lt60',g[g.light0<60])]:
                a[label]=fit(z,mod,scale=scale)
            for block in ['block50000','block100000']:
                a[block]=fit(g,mod,block=block,scale=scale)
            a['single_endpoint']=fit(g,mod,exposure='delta_single',scale=scale)
            audit['stress'][mod]=a
            loo=[]
            for block in sorted(g.block25000.unique()):
                f=fit(g[g.block25000!=block],mod,scale=scale)
                if f:loo.append({'omitted_block':int(block),'beta':f['estimates']['difference']['interaction'],'ci':f['estimates']['difference']['interaction_ci'],'n':f['n'],'blocks':f['blocks']})
            audit['leave_one_block'][mod]=loo
            audit['overlap'][mod]={str(c):overlap(g,mod,c) for c in [.5,1.]}
        results[f'Fle{ref}_min{m}']=audit
    output={'source_hashes_verified':True,'source_built':b,'source_water':w,'candidate_labels_used':False,'results':results}
    (OUT/'interaction_audit.json').write_text(json.dumps(output,indent=2,allow_nan=False))
    s={}
    for k,v in results.items():
        s[k]={'primary':{m:compact(f) for m,f in v['modifiers'].items()},'holm':v['holm_within_five'],'corr':v['correlation_water_metrics'],
          'water_area_quantiles':v['water_area_quantiles'],'water_freq_quantiles':v['water_freq_quantiles'],
          'stress':{m:{j:compact(f) for j,f in d.items()} for m,d in v['stress'].items()},
          'loo':{m:{'n':len(d),'positive':sum(x['beta']>0 for x in d),'range':[min(x['beta'] for x in d),max(x['beta'] for x in d)],
                'interval_excludes_zero':sum(x['ci'][0]>0 for x in d)} for m,d in v['leave_one_block'].items() if d},
          'overlap':{m:{c:{'all':r['all_nonexpanding'],'common':r['common_within_block'],'fit':compact(r['fit_common'])} for c,r in d.items()} for m,d in v['overlap'].items()}}
    # One tag per specification to avoid oversized log lines.
    for k,v in s.items():print('AUDIT_'+k+'='+json.dumps(v,separators=(',',':'),allow_nan=False),flush=True)

if __name__=='__main__':main()
