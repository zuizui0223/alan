"""Refine optimistic replacement bounds using archived Hill2 moments."""
import sys,json,hashlib,zipfile
from collections import Counter,defaultdict
import numpy as np
from alan_capacity_bounded_replacement_20261130 import groups,scenario,SHA,EPS

def upper_moment(r,target,frac,cap,steps=128):
    v,p,known,u,w,n=groups(r,target)
    prior=scenario(r,target,frac,cap)
    if not prior['visit_capacity_possible'] or prior['exact']:
        return prior['upper'],prior['lower'],prior['status'],0
    V2=1/r['Hill2_effective_taxon_number_by_visit_rate']-v*v-sum(x[0]**2 for x in known.values())
    P2=1/r['Hill2_effective_taxon_number_by_pollen_delivery']-p*p-sum(x[1]**2 for x in known.values())
    assert V2>=u*u/n-1e-9 and P2>=w*w/n-1e-9
    assert V2<=u*u+1e-9 and P2<=w*w+1e-9
    sv=max(0,V2-u*u/n); sp=max(0,P2-w*w/n)
    vmax=r['top_visitor_visit_rate_share']; pmax=r['top_pollen_taxon_function_share']
    # Cover continuous fractional allocation by intervals: lower visit cost at
    # left endpoint, upper pollen gain at right. Cauchy moment constraints.
    ka=np.repeat(np.arange(n),steps); aa=np.tile(np.arange(steps)/steps,n); bb=aa+1/steps
    na=ka+aa; nb=ka+bb
    norm_a=np.maximum(0,ka+aa*aa-na*na/n); norm_b=np.maximum(0,ka+bb*bb-nb*nb/n)
    cost=np.maximum.reduce([np.zeros_like(na),na*u/n-np.sqrt(sv*norm_a),u-(n-na)*vmax])
    gain=np.minimum.reduce([np.full_like(nb,w),nb*w/n+np.sqrt(sp*norm_b),nb*pmax])
    budget=frac*v/(cap-1)
    valid=cost<=budget+EPS
    cost=cost[valid];gain=gain[valid]
    remaining=np.maximum(0,budget-cost); kg=np.zeros_like(remaining)
    for vv,pp in sorted(known.values(),key=lambda x:x[1]/x[0],reverse=True):
        take=np.minimum(remaining,vv);kg+=take*pp/vv;remaining-=take
    upper=1-frac*p+(cap-1)*float(np.max(gain+kg))
    upper=min(upper,prior['upper']);lower=prior['lower']
    assert upper>=lower-1e-9
    upper=max(upper,lower)
    status='constructively_recoverable' if lower>=1-EPS else 'impossible_even_optimistic' if upper<1-EPS else 'unresolved'
    return upper,lower,status,int(valid.sum())

def run(raw):
    assert hashlib.sha256(raw).hexdigest()==SHA
    z=json.loads(raw);out={}
    for ver,key in [('published','source_original_no_taxon_change'),('vanessa_excluded','excluding_independently_verified_Vanessa_mislabeled_moth')]:
        a=z[key]['all_eligible_source_plant_groups'];assert len(a)==72 and len({r['source_study'] for r in a})==33
        rows=[];max_grid_diff=0;ncheck=0
        for r in a:
            for target in ['top_pollen','top_visit']:
                v,p,*_=groups(r,target)
                for frac in [.1,.25,.5,.75,1.]:
                    for cap in [1.25,1.5,2.,3.,5.,10.]:
                        prior=scenario(r,target,frac,cap)
                        hi,lo,status,ng=upper_moment(r,target,frac,cap)
                        if hi is not None and not prior['exact']:
                            hi2,lo2,status2,ng2=upper_moment(r,target,frac,cap,512)
                            assert hi2<=hi+1e-9
                            max_grid_diff=max(max_grid_diff,hi-hi2);ncheck+=1;hi=hi2;status=status2
                        rows.append(dict(study=r['source_study'],plant=r['source_plant'],year=r['source_study_year_period'],target=target,frac=frac,cap=cap,v=v,p=p,n=r['original_source_pollinator_taxa'],zero=r['source_zero_single_visit_pollen_taxa_n'],prior_status=prior['status'],prior_upper=prior['upper'],lower=lo,upper=hi,status=status,visit_capacity_required=1+frac*v/(1-v),pollen_capacity_required=None if p>=1 else 1+frac*p/(1-p)))
        def summarize(sub):
            ss=[]
            for target in ['top_pollen','top_visit']:
                for frac in [.1,.25,.5,.75,1.]:
                    for cap in [1.25,1.5,2.,3.,5.,10.]:
                        q=[r for r in sub if (r['target'],r['frac'],r['cap'])==(target,frac,cap)];c=Counter(r['status'] for r in q);old=Counter(r['prior_status'] for r in q)
                        ss.append(dict(target=target,frac=frac,cap=cap,n=len(q),counts=dict(c),previous_counts=dict(old),resolved_extra=old['unresolved']-c['unresolved'],capacity_function_only=sum(r['visit_capacity_required']<=cap+EPS and (r['pollen_capacity_required'] is None or r['pollen_capacity_required']>cap+EPS) for r in q)))
            return ss
        sel=[r for r in rows if r['target']=='top_pollen' and r['frac']==1 and r['cap']==2]
        by=defaultdict(list)
        for r in sel:
            v,p=r['v'],r['p']
            rv=min(1,(1-v)/v);rp=min(1,(1-p)/p)
            by[r['study']].append([rv,rp,rv-rp,float(rv-rp>EPS)])
        ar=np.array([np.mean(x,axis=0) for x in by.values()])
        rng=np.random.default_rng(20261130)
        bs=ar[rng.integers(0,len(ar),size=(10000,len(ar)))].mean(1)
        out[ver]=dict(rows=rows,summary={k:summarize(b) for k,b in [('all',rows),('q_positive',[x for x in rows if x['zero']==0]),('at_least5',[x for x in rows if x['n']>=5]),('omit_Cunnold',[x for x in rows if x['study']!='Cunnold_2018_1'])]},validation=dict(n_nested_grid_checks=ncheck,max_grid_tightening=max_grid_diff),critical_capacity_study_equal=dict(metrics=['visit_loss_limit','pollen_loss_limit','difference','function_lower_fraction'],means=ar.mean(0).tolist(),bootstrap95=np.quantile(bs,[.025,.975],axis=0).tolist()))
    return dict(source_sha256=SHA,scope='Moment-based conservative outer bound using archived visit and pollen Hill2 residual moments; fixed SVE and equal total visits, hypothetical uniform per-taxon capacity; no ALAN effect, not a sharp bound or actual biological capacity.',**out)
if __name__=='__main__':
    with zipfile.ZipFile(sys.argv[1]) as z:raw=z.read('page_source_functional_rank_mismatch.json')
    print(json.dumps(run(raw),ensure_ascii=False,indent=2,allow_nan=False))
