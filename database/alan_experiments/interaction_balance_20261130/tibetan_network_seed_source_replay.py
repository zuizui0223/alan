#!/usr/bin/env python3
"""Wang 2024 original CC BY Figshare: plant/plot/network key audit.
Descriptive matched population contrasts; no ALAN experiment or causal effect.
Never infer seed-sampling site IDs from numeric plant IDs."""
import io, json, hashlib, zipfile, re, sys, time
from pathlib import Path
from collections import Counter
import requests
import numpy as np
import pandas as pd
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
RAW=Path('/tmp/alan-tibetan-keys');RAW.mkdir(exist_ok=True)
SOURCES={
'network':(43149598,'15c5c502c07d52c6e553dfd47531ae8f38f617279691e0d84d9dbaa34b058814'),
'bees':(43149601,'b80633448ce60421a6b708e399d355ad96d32e97ec5e4478021ffe2c378eeaa5'),
'readme':(43149607,'7457f0c01cee03b234f7a410342c0e3e87f2f1bacbbe927c91bd418e8b6ebc05'),
'seed':(43149610,'60c17ceb413b642f633afbe2e4ae64968da4ce0776b3e9145a32351cd8c8e389')}
def get(key):
    fid,sha=SOURCES[key]
    for i in range(3):
        try:
            r=requests.get(f'https://ndownloader.figshare.com/files/{fid}',timeout=(15,45));r.raise_for_status()
            b=r.content;assert hashlib.sha256(b).hexdigest()==sha,key
            return b
        except Exception:
            if i==2:raise
            time.sleep(2**i)
def desc(d):
    return {'rows':len(d),'columns':list(d.columns),'nonmissing':{k:int(d[k].notna().sum()) for k in d},'unique':{k:int(d[k].nunique()) for k in d},'categories':{k:{str(v):int(n) for v,n in d[k].value_counts(dropna=False).items()} for k in d if 0<d[k].nunique()<=55 and k not in ['latitude','longitude']}}
def main():
    seed=pd.read_csv(io.BytesIO(get('seed')));bee=pd.read_csv(io.BytesIO(get('bees')))
    readme=get('readme').decode('utf-8-sig')
    assert len(seed)==11749 and len(bee)==48
    print('TIBET_README='+json.dumps(readme,ensure_ascii=True),flush=True)
    print('TIBET_SEED_SCHEMA='+json.dumps(desc(seed),separators=(',',':'),ensure_ascii=True),flush=True)
    print('TIBET_BEE_SCHEMA='+json.dumps(desc(bee),separators=(',',':'),ensure_ascii=True),flush=True)
    # The codebook, not labels guessed from column prefixes, determines order.
    matrix=[]
    with zipfile.ZipFile(io.BytesIO(get('network'))) as z:
        for name in z.namelist():
            if not name.lower().endswith('.txt'):continue
            # Separator sniff + explicit shape check.
            d=pd.read_csv(io.BytesIO(z.read(name)),sep=None,engine='python',index_col=0)
            d=d.apply(pd.to_numeric,errors='raise')
            assert d.index.is_unique and d.columns.is_unique and (d>=0).all().all() and d.notna().all().all()
            matrix.append({'site_code':Path(name).stem,'n_plant_rows':len(d),'n_visitor_columns':len(d.columns),'total':float(d.to_numpy().sum()),'plant_labels':[str(x) for x in d.index],
                           'visitor_codes':[str(x) for x in d.columns],'column_totals':{str(k):float(v) for k,v in d.sum().items()}})
    assert len(matrix)==48
    print('TIBET_NETWORK_QA='+json.dumps({'networks':len(matrix),'visits':sum(m['total'] for m in matrix),'plant_labels':sorted({x for m in matrix for x in m['plant_labels']}),'visitor_codes':sorted({x for m in matrix for x in m['visitor_codes']}),'site_keys':[m['site_code'] for m in matrix]},ensure_ascii=True,separators=(',',':')),flush=True)
    # Audit literal site and plant keys. No fuzzy or prefix-based joins.
    site_codes={m['site_code'] for m in matrix}
    links={k:{'unique':int(bee[k].nunique()),'matches_network_codes':len(set(bee[k].dropna().astype(str))&site_codes)} for k in bee.columns}
    site_candidates={k for k in seed.columns if set(seed[k].dropna().astype(str))&site_codes}
    labels={x for m in matrix for x in m['plant_labels']}
    seednames=set(seed.species.dropna().astype(str))
    out={'sources':SOURCES,'seed_schema':desc(seed),'bee_schema':desc(bee),'readme':readme,'network':matrix,'literal_site_link_support':links,'seed_columns_with_literal_site_matches':sorted(site_candidates),'seed_species_literal_network_matches':sorted(seednames&labels)}
    # Replicate descriptive near/far reproduction differences using plant-level
    # aggregation; no grassland-level SE without a verified grassland key.
    if set(['year','species','plants','seed','fruitset','mfc','distance'])<=set(seed):
        d=seed.copy()
        for k in ['seed','fruitset']:d[k]=pd.to_numeric(d[k],errors='coerce')
        # Audit rather than assume each ID globally unique.
        out['seed_design']={'unique_plant_labels':int(d.plants.nunique()),'unique_species_plant':int(d[['species','plants']].drop_duplicates().shape[0]),'unique_year_species_distance_mfc_plant':int(d[['year','species','distance','mfc','plants']].drop_duplicates().shape[0]),'seed_values_nonnegative':bool(d.seed.dropna().ge(0).all()),'fruitset_values':sorted(d.fruitset.dropna().unique().tolist()),'seed_missing':int(d.seed.isna().sum()),'seed_zero':int(d.seed.eq(0).sum()),'seed_fruitset_joint':d.groupby('fruitset',dropna=False).seed.agg(['size','count','mean','min','max']).reset_index().to_dict('records')}
        grouped=d.groupby(['year','species','distance','mfc','plants'],dropna=False)
        p=grouped.agg(n_rows=('seed','size'),n_seed=('seed','count'),seed_mean=('seed','mean'),fruitset_mean=('fruitset','mean')).reset_index()
        # Outcomes separate. No assumption that seed=0 for unsuccessful fruits.
        rows=[]
        for k,g in p.groupby(['year','species','mfc','distance'],dropna=False):
            rows.append({'year':str(k[0]),'species':str(k[1]),'mfc':str(k[2]),'distance':str(k[3]),'plant_keys':len(g),'fruit_rows':int(g.n_rows.sum()),'observed_seed_rows':int(g.n_seed.sum()),'plant_equal_seed_mean':float(g.seed_mean.mean()) if g.seed_mean.notna().any() else None,'plant_equal_fruitset_mean':float(g.fruitset_mean.mean()) if g.fruitset_mean.notna().any() else None})
        out['descriptive_seed_strata']=rows
    # Sanitize genuine missing values for JSON without zero imputation.
    def clean(x):
        if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
        if isinstance(x,list):return [clean(v) for v in x]
        if isinstance(x,np.generic):return clean(x.item())
        if isinstance(x,float) and not np.isfinite(x):return None
        return x
    out=clean(out)
    for k in ['literal_site_link_support','seed_columns_with_literal_site_matches','seed_species_literal_network_matches','seed_design','descriptive_seed_strata']:
        if k in out:print('TIBET_'+k.upper()+'='+json.dumps(out[k],ensure_ascii=True,separators=(',',':'),allow_nan=False),flush=True)
    (OUT/'original_key_gate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False))
if __name__=='__main__':main()
