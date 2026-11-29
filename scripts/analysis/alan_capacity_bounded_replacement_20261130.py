import hashlib, json, sys, zipfile
from collections import defaultdict
import numpy as np

SHA='b30777c5dfbe2c6a508504effc0b9726e5b71648c67ad0e877abe4da776c069e'
EPS=1e-10

def groups(r, target):
    known={}
    for name,v,p in [(r['top_visitor_taxon'],r['top_visitor_visit_rate_share'],r['top_visitor_functional_pollen_share']), (r['top_functional_taxon'],r['top_pollen_taxon_visit_share'],r['top_pollen_taxon_function_share'])]+[(a['original_taxon'],a['visitation_share'],a['functional_pollen_rate_share']) for a in r['rare_under5pct_visitation_over10pct_functional_pollen']]:
        if name in known: assert np.allclose(known[name],(v,p),rtol=0,atol=EPS)
        known[name]=(v,p)
    removed=r['top_functional_taxon'] if target=='top_pollen' else r['top_visitor_taxon']
    v,p=known.pop(removed)
    u=max(0,1-v-sum(a[0] for a in known.values())); w=max(0,1-p-sum(a[1] for a in known.values()))
    unknown=r['original_source_pollinator_taxa']-1-len(known)
    assert unknown>=0 and (unknown>0 or (u<EPS and w<EPS))
    assert abs(v+sum(a[0] for a in known.values())+u-1)<EPS and abs(p+sum(a[1] for a in known.values())+w-1)<EPS
    return v,p,known,u,w,unknown

def greedy(groups, amount, cap):
    gain=0.; left=amount
    for v,p in sorted(groups,key=lambda a:a[1]/a[0],reverse=True):
        add=min(left,(cap-1)*v); gain+=add*p/v; left-=add
    return gain,left

def scenario(r,target,fraction,cap):
    v,p,k,u,w,n=groups(r,target)
    loss=fraction*v; base=1-fraction*p; capacity=(cap-1)*(1-v)
    count_possible=capacity+EPS>=loss
    pollen_capacity_bound=base+(cap-1)*(1-p)
    result=dict(v=v,p=p,unknown_taxa=n,visit_capacity_possible=count_possible,any_visit_count_pollen_upper=pollen_capacity_bound,proportional=1+fraction*(v-p)/(1-v),lower=None,upper=None,status='count_infeasible',exact=False)
    if not count_possible:return result
    bins=list(k.values())+([(u,w)] if u>EPS else [])
    low,rem=greedy(bins,loss,cap); assert rem<EPS
    lower=base+low
    if n<=1 or w<EPS:
        upper=lower; exact=True
    else:
        # Relax unknown taxa: allow full pollen increment at arbitrarily small visit cost.
        high,_=greedy(list(k.values()),loss,cap)
        upper=min(pollen_capacity_bound,base+high+(cap-1)*w); exact=False
    assert lower<=upper+EPS and result['proportional']<=lower+EPS
    status='constructively_recoverable' if lower>=1-EPS else 'impossible_even_optimistic' if upper<1-EPS else 'unresolved'
    result.update(lower=lower,upper=upper,status=status,exact=exact)
    return result

def run(raw):
    assert hashlib.sha256(raw).hexdigest()==SHA
    d=json.loads(raw); assert d['original_Page_taxonlevel_source_n']==623
    output={}
    for version,key in [('published','source_original_no_taxon_change'),('vanessa_excluded','excluding_independently_verified_Vanessa_mislabeled_moth')]:
        a=d[key]['all_eligible_source_plant_groups']; assert len(a)==72 and len({r['source_study'] for r in a})==33
        rows=[]
        for r in a:
            for target in ['top_pollen','top_visit']:
                for frac in [.5,1.]:
                    for cap in [1.5,2.,3.,5.,10.]:
                        rows.append(dict(study=r['source_study'],plant=r['source_plant'],target=target,fraction=frac,cap=cap,n=r['original_source_pollinator_taxa'],zero=r['source_zero_single_visit_pollen_taxa_n'],**scenario(r,target,frac,cap)))
        panels={'all':rows,'all_positive_q':[x for x in rows if x['zero']==0],'at_least5':[x for x in rows if x['n']>=5],'omit_Cunnold':[x for x in rows if x['study']!='Cunnold_2018_1']}
        summary={}
        for panel,panelrows in panels.items():
            results=[]
            for target in ['top_pollen','top_visit']:
                for frac in [.5,1.]:
                    for cap in [1.5,2.,3.,5.,10.]:
                        s=[x for x in panelrows if (x['target'],x['fraction'],x['cap'])==(target,frac,cap)]; f=[x for x in s if x['visit_capacity_possible']]
                        counts={k:sum(x['status']==k for x in s) for k in ['count_infeasible','constructively_recoverable','impossible_even_optimistic','unresolved']}
                        assert sum(counts.values())==len(s)
                        volume_fail=sum(x['any_visit_count_pollen_upper']<1-EPS for x in s)
                        volume_func_only=sum(x['any_visit_count_pollen_upper']<1-EPS and x['visit_capacity_possible'] for x in s)
                        improved=sum(x['proportional']<1-EPS and x['status']=='constructively_recoverable' for x in s)
                        by=defaultdict(list)
                        for x in s:by[x['study']].append(x)
                        equal=lambda k:float(np.mean([np.mean([x['status']==k for x in y]) for y in by.values()]))
                        results.append(dict(target=target,fraction=frac,cap=cap,n=len(s),studies=len(by),**counts,insufficient_pollen_capacity_even_unlimited_total_visits=volume_fail,function_capacity_only=volume_func_only,selective_rescue_of_proportional_shortfall=improved,exact_bounds=sum(x['exact'] for x in f),median_lower=float(np.median([x['lower'] for x in f])) if f else None,median_upper=float(np.median([x['upper'] for x in f])) if f else None,study_equal={k:equal(k) for k in counts}))
            summary[panel]=results
        output[version]={'summary':summary,'rows':rows}
    return {'source_sha256':SHA,'scope':'Conditional static replacement scenarios: all surviving taxa retain baseline visits and can increase to cap times baseline; target loses fraction of its visits, no further increase from target. Known taxa exact shares, others grouped for constructive lower bound; generous outer bound relaxes unknown efficiency. Equal total visits, fixed SVE; not biological capacities, observed recovery, or ALAN effect.',**output}

if __name__=='__main__':
    with zipfile.ZipFile(sys.argv[1]) as z: raw=z.read('page_source_functional_rank_mismatch.json')
    print(json.dumps(run(raw),ensure_ascii=False,indent=2,allow_nan=False))
