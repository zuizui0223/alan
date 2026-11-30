#!/usr/bin/env python3
"""Near/far *observational* replacement in the verified published site summary.
No taxonomy guessed from network columns. No seed-site linkage.
Compare raw counts and visits per 1000 recorded flowers separately.
"""
import io,json,sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from tibetan_network_seed_source_replay import get
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
RGRID=[0,.25,.5,1,2,4]
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def summarize(x):
    h,n=x[:,0],x[:,1]
    G=float(h.mean());N=float(n.mean());k=len(x)
    ret={'independent_apiary_groups':k,'honey_diff':G,'nonhoney_diff':N,'total_diff':G+N,
         'positive_honey_groups':int((h>0).sum()),'negative_nonhoney_groups':int((n<0).sum()),
         'gain_and_loss_groups':int(((h>0)&(n<0)).sum()),
         'threshold':-N/G if G>0 and N<0 else None,'scenario':{}}
    if k<2:
        ret['status']='descriptive_only_insufficient_groups';return ret
    crit=t.ppf(.975,k-1)
    def est(v):
        m=float(v.mean());w=float(crit*v.std(ddof=1)/np.sqrt(k))
        return {'estimate':m,'reference_interval':[m-w,m+w],
                'leave_one_group_range':[float(np.delete(v,i).mean()) for i in range(k)]}
    ret['honey']=est(h);ret['nonhoney']=est(n);ret['total']=est(h+n)
    for r in RGRID:ret['scenario'][str(r)]=est(r*h+n)
    if ret['threshold'] is not None:
        r=-N/G
        influence=-n/G+N*h/G**2
        w=float(crit*influence.std(ddof=1)/np.sqrt(k))
        ret['threshold_reference_interval']=[r-w,r+w]
        # Fieller quadratic for q*G+N=0. Unbounded if denominator not resolved.
        S=np.cov(x,rowvar=False,ddof=1)/k
        a=G*G-crit**2*S[0,0]
        b=2*G*N-2*crit**2*S[0,1]
        c=N*N-crit**2*S[1,1]
        D=b*b-4*a*c
        ret['threshold_fieller']={'a':a,'discriminant':D,'bounded_interval':sorted([(-b-np.sqrt(D))/(2*a),(-b+np.sqrt(D))/(2*a)]) if a>0 and D>=0 else None}
        loo=[]
        for i in range(k):
            y=np.delete(x,i,0).mean(0)
            loo.append(float(-y[1]/y[0]) if y[0]>0 and y[1]<0 else None)
        ret['threshold_leave_one_group']=loo
    ret['status']='paired_cluster_reference_not_randomization'
    return ret
def paired(df,fields,cols):
    out=[]
    for key,g in df.groupby(fields,dropna=False):
        if set(g.distance)!=set(['Close','Far']):continue
        a=g[g.distance.eq('Close')];b=g[g.distance.eq('Far')]
        z={'key':list(key) if isinstance(key,tuple) else [key],'apiary':str(g.apiary.iloc[0]),
           'sites':[len(a),len(b)],'close':a[cols].mean().tolist(),'far':b[cols].mean().tolist(),
           'diff':(a[cols].mean()-b[cols].mean()).tolist()}
        out.append(z)
    groups={}
    for r in out:groups.setdefault(r['apiary'],[]).append(r['diff'])
    arr=np.array([np.mean(x,axis=0) for x in groups.values()])
    return {'keys':fields,'strata':out,'n_strata':len(out),'n_sites':sum(sum(x['sites']) for x in out),
            'apiary_groups':list(groups),'summary':summarize(arr) if len(arr) else {'status':'no_matched_support','independent_apiary_groups':0}}
def standardize(df,cols):
    # Year x MFC balanced marginal comparison (overlap support), each
    # stratum equal-weight, site means within stratum. Delete apiary jackknife.
    def calc(d):
        x=[];support=[]
        for key,g in d.groupby(['year','mfc']):
            if set(g.distance)!=set(['Close','Far']):continue
            a=g[g.distance.eq('Close')];b=g[g.distance.eq('Far')]
            x.append((a[cols].mean()-b[cols].mean()).to_numpy(float))
            support.append((str(key),len(a),len(b)))
        if not x:return None,support
        return np.mean(x,axis=0),support
    y,s=calc(df);v=[]
    for a in sorted(df.apiary.unique()):
        z,s0=calc(df[df.apiary.ne(a)])
        if z is not None and len(s0)==len(s):v.append(z)
    if y is None:return {'status':'empty'}
    G,N=y
    out={'support':s,'diff':y.tolist(),'threshold':float(-N/G) if G>0 and N<0 else None,'jackknife_groups':len(v)}
    if len(v)==df.apiary.nunique() and len(v)>2:
        v=np.array(v);K=len(v)
        def j(w):
            vals=v@w;b=float(y@w);se=float(np.sqrt((K-1)/K*np.sum((vals-vals.mean())**2)))
            h=t.ppf(.975,K-1)*se
            return {'estimate':b,'reference_interval':[b-h,b+h],'leave_one_range':[float(vals.min()),float(vals.max())]}
        out['honey']=j(np.array([1.,0.]));out['nonhoney']=j(np.array([0.,1.]));out['total']=j(np.array([1.,1.]))
        out['scenario']={str(r):j(np.array([r,1.])) for r in RGRID}
        z=[float(-n/g) for g,n in v if g>0 and n<0]
        out['threshold_leave_one_range']=[min(z),max(z)] if len(z)==K else None
    return out
def main():
    d=pd.read_csv(io.BytesIO(get('bees')))
    assert len(d)==48 and d.codes.is_unique and d[['year','apiary','mfc','distance','hbeevisits','totalvisits','flowernumbers']].notna().all().all()
    assert set(d.distance)=={'Close','Far'} and d.flowernumbers.gt(0).all()
    d['nonhoney']=d.totalvisits-d.hbeevisits
    assert d.nonhoney.ge(0).all() and d.hbeevisits.ge(0).all()
    d['honey_per1000']=1000*d.hbeevisits/d.flowernumbers
    d['nonhoney_per1000']=1000*d.nonhoney/d.flowernumbers
    qa={'sites':len(d),'apiaries':int(d.apiary.nunique()),'totals':{'honey':int(d.hbeevisits.sum()),'nonhoney':int(d.nonhoney.sum()),'total':int(d.totalvisits.sum())},
        'rate_metadata_max_rounding_error':float(abs(d.rate-100*d.hbeevisits/d.totalvisits).max()),
        'year_mfc_distance_counts':d.groupby(['year','mfc','distance']).size().reset_index(name='n').to_dict('records'),
        'apiaries_by_distance_support':{str(k):sorted(v.distance.unique().tolist()) for k,v in d.groupby('apiary')}}
    out={'qa':qa,'models':{},'scope':'Site summary counts, observational proximity. Counts per 1000 recorded flowers are not individually tracked flower visitation rates. Apiary equal weight, not randomized or independent spatially verified; jackknife/reference t intervals are exploratory. Native/nonhoney counts are complement of recorded honeybee visits. Hypothetical constant relative efficiency; no inferred seed or pollination effect.'}
    for key,cols in [('raw_count',['hbeevisits','nonhoney']),('per1000_recorded_flowers',['honey_per1000','nonhoney_per1000'])]:
        out['models'][key]={'apiary_year_mfc':paired(d,['apiary','year','mfc'],cols),
             'apiary_year':paired(d,['apiary','year'],cols),
             'apiary_only':paired(d,['apiary'],cols),
             'balanced_year_mfc':standardize(d,cols)}
    out=clean(out)
    (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('APIARY_RESULT='+json.dumps(out,separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
