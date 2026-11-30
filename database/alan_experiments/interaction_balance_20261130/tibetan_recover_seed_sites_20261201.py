#!/usr/bin/env python3
"""Recover site labels from author v2 archive only on verified record/site compatibility.
Observation-only apiary context; not an ALAN manipulation. Never execute author code.
"""
import io,sys,json,hashlib,zipfile,re,collections
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.stats import t
from tibetan_network_seed_source_replay import get
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
OLD={'seed':(41565051,'a397fbb08afab3fda02bb6379f7a2cf01b8a759d31bb84c77a2e61923ff4ddec'),
     'code':(41598954,'bd172a62872fd800e1fdae2e42a2fe875d19f30b6fd028504f2d8b5d0779e74a')}
def old(k):
    id,sha=OLD[k];r=requests.get(f'https://ndownloader.figshare.com/files/{id}',timeout=(20,60));r.raise_for_status()
    assert hashlib.sha256(r.content).hexdigest()==sha
    return r.content
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def log(tag,x):print(tag+'='+json.dumps(clean(x),separators=(',',':'),allow_nan=False,ensure_ascii=True),flush=True)
def main():
    s=pd.read_csv(io.BytesIO(old('seed')));new=pd.read_csv(io.BytesIO(get('seed')));meta=pd.read_csv(io.BytesIO(get('bees')))
    rcode=old('code').decode('utf-8',errors='replace')
    # Old/new common record multiset, independent of row order, excludes added site values.
    fields=['year','species','plants','seed','mfc','distance']
    assert len(s)==len(new)==11749
    def canon(d):
        a=d[fields].copy()
        for k in ['species','mfc','distance']:a[k]=a[k].astype(str).str.strip().str.casefold()
        for k in ['year','plants','seed']:a[k]=pd.to_numeric(a[k],errors='raise')
        return a
    a,b=canon(s),canon(new)
    ca=collections.Counter(map(tuple,a.to_numpy()));cb=collections.Counter(map(tuple,b.to_numpy()))
    qa={'old_rows':len(s),'new_rows':len(new),'common_fields':fields,'common_multiset_rows':sum((ca&cb).values()),
        'old_only_rows':sum((ca-cb).values()),'new_only_rows':sum((cb-ca).values()),'same_order':bool(a.equals(b)),
        'old_columns':s.columns.tolist(),'old_nonmissing':{k:int(s[k].notna().sum()) for k in s},
        'old_unique':{k:int(s[k].nunique()) for k in s},
        'site_labels':sorted(s.sites.dropna().astype(str).unique().tolist()),
        'rsp_values':{str(k):int(v) for k,v in s.rsp.value_counts(dropna=False).items()},
        'rcode_relevant_lines':[v[:400] for v in rcode.splitlines() if re.search(r'(sites|ratesbee|seed21species|rsp|Apis|mellifera|H1\b|Bombus)',v,re.I)][:100]}
    out={'qa':qa}
    log('RECOVERY_QA',qa)
    # Compare public site code and ID candidate maps, require unique full
    # site coverage and identical year, distance and MFC on every old row.
    options=[]
    for key in ['codes','ID']:
        m=meta.copy();m['join']=m[key].astype(str).str.strip().str.casefold()
        o=s.copy();o['join']=o.sites.astype(str).str.strip().str.casefold()
        z=o.merge(m[['join','codes','ID','apiary','year','mfc','distance','rate','flowernumbers']],on='join',suffixes=('','_site'),how='left',validate='m:1')
        known=z.codes.notna()
        agree=known&z.year.eq(z.year_site)&z.mfc.astype(str).str.lower().eq(z.mfc_site.astype(str).str.lower())&z.distance.astype(str).str.lower().eq(z.distance_site.astype(str).str.lower())
        # Some old ratesbee may be percentage or fraction; report numeric
        # concordance, not use it to search for a site assignment.
        u=pd.to_numeric(z.ratesbee,errors='coerce');v=pd.to_numeric(z.rate,errors='coerce')
        options.append({'meta_key':key,'matched_rows':int(known.sum()),'covariate_agree_rows':int(agree.sum()),'sites':int(z.loc[known,'codes'].nunique()),
            'rate_equal_percent_rows':int(np.isclose(u,v,atol=.011,rtol=0).sum()),'rate_equal_fraction_rows':int(np.isclose(100*u,v,atol=.011,rtol=0).sum())})
    out['join_options']=options;log('RECOVERY_JOIN',options)
    good=[r for r in options if r['matched_rows']==len(s) and r['covariate_agree_rows']==len(s)]
    if qa['common_multiset_rows']!=len(s) or len(good)!=1:
        out['status']='source_or_site_identity_not_resolved'
        (OUT/'results.json').write_text(json.dumps(clean(out),indent=2,allow_nan=False));return
    key=good[0]['meta_key'];s['join']=s.sites.astype(str).str.strip().str.casefold()
    meta['join']=meta[key].astype(str).str.strip().str.casefold()
    z=s.merge(meta[['join','codes','apiary','year','mfc','distance','rate','flowernumbers','totalvisits','hbeevisits']],on='join',suffixes=('','_site'),validate='m:1')
    z['sp']=z.species.astype(str).str.strip().str.casefold()
    assert z.seed.ge(0).all()
    z['fruit']=z.seed.gt(0).astype(int)
    # Identity check with final archive: old seed-positive matches published new fruitset.
    assert new.seed.gt(0).eq(new.fruitset.eq(1)).all()
    # Need unique original plant unit before true per-plant inference. Preserve
    # multiple possible keys and compare against published 877.
    out['recovered_support']={'sites':int(z.codes.nunique()),'apiaries':int(z.apiary.nunique()),'plant_site_species_keys':int(z[['codes','sp','plants']].drop_duplicates().shape[0]),
       'species_site_cells':int(z[['codes','sp']].drop_duplicates().shape[0]),'species':int(z.sp.nunique()),
       'rate_per_site_unique':int(z.groupby('codes').ratesbee.nunique().max()),'rsp_by_species_max_levels':int(z.groupby('sp').rsp.nunique().max())}
    nets={}
    with zipfile.ZipFile(io.BytesIO(get('network'))) as arc:
        for n in arc.namelist():
            if not n.lower().endswith('.txt'):continue
            m=pd.read_csv(io.BytesIO(arc.read(n)),sep=None,engine='python',index_col=0).apply(pd.to_numeric,errors='raise')
            m.index=m.index.astype(str).str.strip().str.casefold()
            assert m.index.is_unique and m.columns.is_unique and m.notna().all().all() and m.ge(0).all().all()
            nets[Path(n).stem]=m
    v=[]
    for site,m in nets.items():
        for sp,row in m.iterrows():v.append({'codes':site,'sp':sp,'visits':float(row.sum()),'candidate_H1':float(row.get('H1',0)),'network_total':float(m.to_numpy().sum())})
    v=pd.DataFrame(v)
    # Reproduction outcomes: observed flower-weighted means with zero failures.
    # No use of ambiguous individual labels as independent units.
    p=z.groupby(['codes','sp'],as_index=False).agg(seed=('seed','mean'),fruit=('fruit','mean'),nflowers=('seed','size'))
    p['conditional_seed']=p.seed/p.fruit.where(p.fruit>0)
    p=p.merge(meta[['codes','year','mfc','distance','apiary','rate','flowernumbers','totalvisits','hbeevisits']],on='codes',validate='m:1')
    q=p.merge(v,on=['codes','sp'],how='inner',validate='1:1')
    q['network_matches']=q.network_total.eq(q.totalvisits)
    out['joint_support']={'seed_cells':len(p),'matched_cells':len(q),'matched_sites':int(q.codes.nunique()),'matched_species':int(q.sp.nunique()),
        'matched_apiaries':int(q.apiary.nunique()),'zero_visit_cells':int(q.visits.eq(0).sum()),
        'exact_total_cells':int(q.network_matches.sum()),'exact_total_sites':int(q.loc[q.network_matches,'codes'].nunique()),
        'species_code_mapping_not_full_binomial':True}
    # No numerical assignment of H1 to honey bee. Site-level published honey
    # share is used separately; species-specific H1 withheld.
    # Relative change on same sites, species×year×MFC near/far common support.
    # Bounded symmetric contrast retains zero-valued endpoints (both zero
    # recorded separately and not assigned a meaningful direction).
    def sym(a,b):return 2*(a-b)/(a+b) if a+b>0 else None
    def pairs(d):
        out=[]
        for (sp,yr,mfc),g in d.groupby(['sp','year','mfc']):
            a=g[g.distance.eq('Close')];b=g[g.distance.eq('Far')]
            if min(len(a),len(b))<2:continue
            rec={'sp':sp,'year':int(yr),'mfc':mfc,'sites':[len(a),len(b)],'apiaries':[int(a.apiary.nunique()),int(b.apiary.nunique())]}
            for k in ['visits','seed','fruit','conditional_seed']:
                # Conditional successful-fruit outcome only where defined.
                x=a[k].dropna();y=b[k].dropna()
                if min(len(x),len(y))<2:continue
                am=float(x.mean());bm=float(y.mean());rec[k]={'means':[am,bm],'rr':am/bm if bm>0 else None,'symmetric':sym(am,bm)}
            rec['community_honey_share_diff_pp']=float(a.rate.mean()-b.rate.mean())
            out.append(rec)
        return out
    def summarize(d):
        rows=pairs(d);by=collections.defaultdict(list)
        for r in rows:
            if r.get('visits',{}).get('symmetric') is not None and r.get('seed',{}).get('symmetric') is not None:by[r['sp']].append(r)
        sp=[]
        for k,g in by.items():
            a={v:float(np.mean([r[v]['symmetric'] for r in g])) for v in ['visits','seed','fruit'] if all(r.get(v,{}).get('symmetric') is not None for r in g)}
            sp.append({'sp':k,'strata':len(g),**a})
        return {'strata':rows,'species':sp,'summary':{'matched_strata':len(rows),'species_with_defined_visit_seed':len(sp),'opposite_sign':sum(r['visits']*r['seed']<0 for r in sp),'visits_up_seeds_down':sum(r['visits']>0 and r['seed']<0 for r in sp),'visits_down_seeds_up':sum(r['visits']<0 and r['seed']>0 for r in sp)}}
    out['comparison']={'all':summarize(q),'exact_network_total':summarize(q[q.network_matches])}
    # Site-cluster descriptive models on common support, with species×year×MFC
    # fixed effects. Model seed vs community honey share and recorded visits.
    # Group-normalize response to remove seed-count unit differences.
    def regression(d,endpoint):
        x=d.copy()
        x['stratum']=x.sp+'|'+x.year.astype(str)+'|'+x.mfc.astype(str)
        x=x[x.groupby('stratum').distance.transform('nunique').eq(2)].copy()
        if x.empty:return {'status':'no_common_support'}
        x['seedscale']=x.groupby('stratum')[endpoint].transform('mean')
        x=x[x.seedscale.gt(0)].copy();x['y']=x[endpoint]/x.seedscale
        x['h']=x.rate/100;x['v']=np.log1p(x.visits)
        x['f']=np.log(x.flowernumbers);x['close']=x.distance.eq('Close').astype(float)
        # Equal weight within each stratum, not each flower.
        x['w']=1/x.groupby('stratum').y.transform('size')
        # FWL by within-stratum means (constant within-stratum weights).
        cols=['y','h','v','f','close']
        a=x[cols]-x.groupby('stratum')[cols].transform('mean')
        ret={}
        for names in [['h'],['v'],['h','v','f','close']]:
            X=a[names].to_numpy()*np.sqrt(x.w.to_numpy())[:,None];Y=a.y.to_numpy()*np.sqrt(x.w.to_numpy())
            n=len(x);p=len(names);G=x.apiary.nunique();rank=np.linalg.matrix_rank(X);df=n-x.stratum.nunique()-p
            d0={'site_species_cells':n,'sites':int(x.codes.nunique()),'apiaries':int(G),'species':int(x.sp.nunique()),'strata':int(x.stratum.nunique()),'rank':int(rank),'df':int(df)}
            if G<5 or rank<p or df<=0:ret['+'.join(names)]={**d0,'status':'support_stop'};continue
            inv=np.linalg.inv(X.T@X);beta=inv@(X.T@Y);e=Y-X@beta
            score=pd.DataFrame(X*e[:,None]).assign(apiary=x.apiary.to_numpy()).groupby('apiary').sum().to_numpy()
            V=G/(G-1)*(n-1)/df*inv@(score.T@score)@inv;se=np.sqrt(np.maximum(0,np.diag(V)));crit=t.ppf(.975,G-1)
            ret['+'.join(names)]={**d0,'status':'estimated','coefficients':{k:{'beta':float(beta[i]),'reference_ci':[float(beta[i]-crit*se[i]),float(beta[i]+crit*se[i])]} for i,k in enumerate(names)}}
        return ret
    out['exploratory_models']={'all':{k:regression(q,k) for k in ['seed','fruit']},'exact_network_total':{k:regression(q[q.network_matches],k) for k in ['seed','fruit']}}
    out['status']='site_keys_recovered_with_version_and_covariate_checks'
    out['scope']='Old author site key plus exact multiset common variables, no row-by-row assignment to revised archive needed. Casefolded plant code overlap provisional; no synonym/prefix inference. Equal site means; fruit and conditional seed site averages need not multiply to mean seed. Observational exposure, species-stratum-normalized response, apiary-cluster reference intervals only. No independently measured single-visit q or ALAN.'
    out=clean(out)
    for k in ['recovered_support','joint_support','comparison','exploratory_models','status']:log('RECOVERY_'+k.upper(),out[k])
    (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False,ensure_ascii=False))
if __name__=='__main__':main()
