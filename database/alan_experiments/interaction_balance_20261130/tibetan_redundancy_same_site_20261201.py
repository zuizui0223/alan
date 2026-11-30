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
        'rsp_zero':int(s.rsp.eq(0).sum()),'old_categories':{k:sorted(map(str,s[k].unique())) for k in ['year','mfc','distance']},'new_categories':{k:sorted(map(str,new[k].unique())) for k in ['year','mfc','distance']},'old_species':sorted(map(str,s.species.unique())), 'new_species':sorted(map(str,new.species.unique())),
        'rcode_relevant_lines':[v[:500] for v in rcode.splitlines() if re.search(r'(ratesbee|seed21species|\brsp\b|Apis|mellifera|\bH1\b|Bombus|\bCK\b|\bHBZ\b|\bPDK\b|\bMLXX\b|\bWLX\b)',v,re.I)][:80]}
    out={'qa':qa}
    log('RECOVERY_QA',qa)
    # The two archives have the same row order for year, species, plant
    # label and all 11,747 available old seed counts. Old categorical labels
    # have inconsistencies with current site metadata. Do not silently
    # translate categories or assign sites by numerically similar rates.
    rowid=['year','species','plants']
    id_match=a[rowid].eq(b[rowid]).all(axis=1)
    seed_match=a.seed.eq(b.seed)
    qa2={'row_identity_agree':int(id_match.sum()),'observed_seed_agree':int((id_match&seed_match).sum()),
         'old_seed_missing':int(s.seed.isna().sum()),'new_seed_for_old_missing':new.loc[s.seed.isna(),'seed'].tolist()}
    log('RECOVERY_VERSION',qa2);out['version_reconciliation']=qa2
    assert id_match.all() and (seed_match|a.seed.isna()).all(), 'row version alignment not verified'
    m=meta.copy();m['join']=m.codes.astype(str).str.strip().str.casefold()
    o=s.copy();o['join']=o.sites.astype(str).str.strip().str.casefold()
    o['published_mfc']=new.mfc
    o['published_distance']=new.distance
    o['published_fruit']=new.fruitset
    o['row_identity_verified']=id_match&seed_match
    j=o.merge(m[['join','codes','ID','apiary','year','mfc','distance','rate','flowernumbers','totalvisits','hbeevisits']],on='join',suffixes=('','_site'),how='left',validate='m:1')
    known=j.codes.notna()
    u=pd.to_numeric(j.ratesbee,errors='coerce');v=pd.to_numeric(j.rate,errors='coerce')
    rateok=known&np.isclose(u,v,atol=.011,rtol=0)
    yearok=j.year.eq(j.year_site)
    pubok=j.published_mfc.eq(j.mfc_site)&j.published_distance.eq(j.distance_site)
    fruitok=j.seed.gt(0).eq(j.published_fruit.eq(1))
    good=rateok&yearok&pubok&j.row_identity_verified&fruitok
    # All row and site restrictions are explicit; no old seed missing fill.
    # Restrict entire old site where updated categories fail on any observed row.
    site_consistent=(rateok&yearok&pubok).groupby(j.sites).transform('all')
    good &= site_consistent
    mapping={'literal_matches':int(known.sum()),'rate_and_year_matches':int((rateok&yearok).sum()),
             'published_categories_match':int((rateok&yearok&pubok).sum()),'verified_observed_rows':int(good.sum()),
             'verified_sites':int(j.loc[good,'codes'].nunique()),
             'per_old_site':[{'label':str(k),'n':len(g),'literal_rows':int(g.codes.notna().sum()),
                 'updated_category_agreement':int(pubok.loc[g.index].sum()),'verified':int(good.loc[g.index].sum()),
                 'old_categories':g[['mfc','distance']].drop_duplicates().astype(str).values.tolist(),
                 'new_categories':g[['published_mfc','published_distance']].drop_duplicates().astype(str).values.tolist(),
                 'site_categories':g[['mfc_site','distance_site']].drop_duplicates().astype(str).values.tolist()} for k,g in j.groupby('sites')]}
    out['site_mapping']=mapping;log('RECOVERY_MAPPING',mapping)
    z=j.loc[good].copy()
    if z.empty:
        out['status']='source_or_site_identity_not_resolved'
        (OUT/'results.json').write_text(json.dumps(clean(out),indent=2,allow_nan=False));return
    z['sp']=z.species.astype(str).str.strip().str.casefold()
    assert z.seed.notna().all() and z.seed.ge(0).all()
    z['fruit']=z.published_fruit
    z['year']=z.year_site.astype(int);z['mfc']=z.mfc_site;z['distance']=z.distance_site
    out['recovered_support']={'old_observed_rows':len(z),'sites':int(z.codes.nunique()),'apiaries':int(z.apiary.nunique()),
        'plant_site_species_keys':int(z[['codes','sp','plants']].drop_duplicates().shape[0]),
        'species_site_cells':int(z[['codes','sp']].drop_duplicates().shape[0]),'species':int(z.sp.nunique()),
        'rate_per_site_unique':int(z.groupby('codes').ratesbee.nunique().max())}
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
        for sp,row in m.iterrows():
            total=float(row.sum())
            p=row[row>0].to_numpy(float)/total if total>0 else np.array([])
            v.append({'codes':site,'sp':sp,'visits':total,'network_total':float(m.to_numpy().sum()),
                      'visitor_richness':len(p),'hill2':float(1/(p@p)) if len(p) else None,
                      'top_share':float(p.max()) if len(p) else None})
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
    # Trait-free visitor-code concentration, without calling any code a
    # confirmed taxon. Conditional on observed positive visits; zero-visit
    # rows stay in support audit and are not imputed. Small visit samples
    # can produce high apparent concentration, so standardize by rarefaction.
    from math import comb
    from scipy.special import gammaln
    def logchoose(n,k):
        if k<0 or n<k:return -np.inf
        return float(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))
    def rare(m,n):
        x=np.asarray(m,float);x=x[x>0]
        N=int(x.sum())
        if N<n or not np.equal(x,np.floor(x)).all():return np.nan
        return float(sum(1-np.exp(logchoose(N-int(c),n)-logchoose(N,n)) for c in x))
    for n in [5,10,20]:
        q['rich'+str(n)]=[rare(nets[r.codes].loc[r.sp].to_numpy(),n) for r in q.itertuples()]
    # Finite count unbiased pairwise conspecific-code collision, same
    # expectation as sampling two visits without replacement.
    q['collision']=[float((x*(x-1)).sum()/(x.sum()*(x.sum()-1))) if x.sum()>=2 and np.equal(x,np.floor(x)).all() else np.nan
        for r in q.itertuples() for x in [nets[r.codes].loc[r.sp].to_numpy(float)]]
    # A model of effective visitor-code redundancy, NOT measured function.
    # Same-support fit of seed/fruit vs observed visit count and concentration;
    # stratum fixed effects, apiary-level cluster variance, no pooled effects.
    def fit(d,predictor,endpoint,minvisits,exact,strict):
        x=d.copy()
        if exact:x=x[x.network_matches]
        x=x[x.visits.ge(minvisits)].dropna(subset=[predictor,endpoint]).copy()
        x['stratum']=x.sp+'|'+x.year.astype(str)+'|'+x.mfc.astype(str)
        if strict:
            counts=x.groupby(['stratum','distance']).size().unstack(fill_value=0)
            if not {'Close','Far'}<=set(counts):return {'status':'no_strict_support'}
            keep=counts[(counts.Close>=2)&(counts.Far>=2)].index
            x=x[x.stratum.isin(keep)].copy()
        else:
            x=x[x.groupby('stratum').distance.transform('nunique').eq(2)].copy()
        x['scale']=x.groupby('stratum')[endpoint].transform('mean')
        x=x[x.scale.gt(0)].copy()
        n=len(x);G=x.apiary.nunique();S=x.stratum.nunique()
        support={'cells':n,'sites':int(x.codes.nunique()),'apiaries':int(G),'strata':int(S),'species':int(x.sp.nunique())}
        if n<8 or G<5 or n-S<=3:return {**support,'status':'support_stop'}
        x['y']=x[endpoint]/x.scale
        x['v']=np.log1p(x.visits);x['z']=x[predictor]
        x['h']=x.rate/100
        x['w']=1/x.groupby('stratum').y.transform('size')
        a=x[['y','v','z','h']]-x.groupby('stratum')[['y','v','z','h']].transform('mean')
        out={}
        for names in [['v'],['z'],['v','z'],['v','z','h']]:
            X=a[names].to_numpy()*np.sqrt(x.w.to_numpy())[:,None]
            Y=a.y.to_numpy()*np.sqrt(x.w.to_numpy())
            rank=np.linalg.matrix_rank(X);df=n-S-len(names)
            if rank<len(names) or df<=0:out['+'.join(names)]={'status':'rank_or_df_stop'};continue
            inv=np.linalg.inv(X.T@X);beta=inv@(X.T@Y);e=Y-X@beta
            score=pd.DataFrame(X*e[:,None]).assign(apiary=x.apiary.to_numpy()).groupby('apiary').sum().to_numpy()
            V=G/(G-1)*(n-1)/df*inv@(score.T@score)@inv
            se=np.sqrt(np.maximum(0,np.diag(V)));crit=t.ppf(.975,G-1)
            out['+'.join(names)]={'status':'estimated','df':df,'coefficients':{k:{'beta':float(beta[i]),'reference_ci':[float(beta[i]-crit*se[i]),float(beta[i]+crit*se[i])]} for i,k in enumerate(names)}}
        return {**support,'status':'exploratory','models':out}
    results={}
    for predictor,minimum in [('top_share',2),('hill2',2),('collision',2),('rich5',5),('rich10',10),('rich20',20)]:
        for exact in [False,True]:
            for strict in [False,True]:
                k=f'{predictor}_exact{int(exact)}_strict{int(strict)}'
                results[k]={ep:fit(q,predictor,ep,minimum,exact,strict) for ep in ['seed','fruit']}
    support={'positive_visit_cells':int(q.visits.gt(0).sum()),'min2':int(q.visits.ge(2).sum()),'min5':int(q.visits.ge(5).sum()),'min10':int(q.visits.ge(10).sum()),'min20':int(q.visits.ge(20).sum()),'min5_valid_rarefaction':int(q.rich5.notna().sum()),
             'visitor_code_counts_not_species':True}
    out={'recovered_support':out['recovered_support'],'joint_support':out['joint_support'],'network_concentration_support':support,
         'results':results,'scope':'Exploratory same-site code matches, no inferred taxonomy, no causal ALAN or pollination-effect estimates. Visitor code redundancy and rarefied richness are not functional redundancy. No row identity or site alias assumptions beyond the previous verified literal-site gate.'}
    out=clean(out)
    log('REDUNDANCY_SUPPORT',support)
    for k,v in results.items():log('REDUNDANCY_'+k,v)
    (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
