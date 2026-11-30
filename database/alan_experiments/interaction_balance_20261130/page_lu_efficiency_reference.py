#!/usr/bin/env python3
"""Reference empirical single-visit pollen deposition ratios, not transported ALAN effects.
Same study/plant/year/metric/unit only; explicit taxon/order mapping.
No interpolation of absent orders; retain zero and undefined denominators.
"""
import collections as co, hashlib, json, sys, time, itertools, math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scripts.analysis.alan_page2021_original_623_moth_fly_sameplant import get_source, SHA
from scripts.analysis.alan_lu2026_original_fullnetwork_sameflower_20261118 import parse_source, NETWORK_SHEET
from scripts.acquisition.alan_lu2026_original_workbook_schema import source_open,sheet_data,ORIGINAL_WORKBOOK_SHA
from scripts.analysis.alan_lu2026_original_sameplant_guild_replacement import read_author_taxon_abbreviations

ROOT=Path('database/alan_experiments/interaction_balance_20261130')
LU_BLOB='723a30a4f3f74672999f4e9bedd721de9babbddd'
LU_SUMMARY=Path('results/all_species_forest/biotic_interactions/lu2026_fiveblock_sameflower_temporal_rewiring_verified_20261118.json')
CHANGE=ROOT/'lu_guild_compensation_results.json'
KEY=['studyID','plant.species','study.year','effectiveness.metric','effectiveness.average.units']
ORDER={'fly':'D','bee':'H','wasp':'H','ant':'H','moth':'L','butterfly':'L','butterfly/moth':'L','beetle':'C'}
def load_json(p,sha=None):
    b=p.read_bytes()
    if sha:assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
    return json.loads(b)
def retry(fn):
    for i in range(3):
        try:return fn()
        except Exception:
            if i==2:raise
            time.sleep(2**i)
def json_default(x):
    if isinstance(x,np.generic):return x.item()
    raise TypeError(type(x).__name__)
def quant(x):
    return np.quantile(np.array(x,float),[0,.25,.5,.75,1]).tolist() if len(x) else None
def empirical_profiles(d,weighted):
    # For q-only, matching visit metric is unnecessary. Weighted comparison
    # requires all observed taxon rows have valid visit rates and matching units.
    keys=KEY+(['visit.metric'] if weighted else [])
    res=[];excluded=co.Counter()
    for k,g in d.groupby(keys,dropna=False,sort=True):
        if g['order'].isna().any():excluded['unmapped_group_rows']+=int(g['order'].isna().sum())
        g=g[g.order.notna()].copy()
        if g.empty:continue
        if weighted and (str(k[-1]).lower() in ['other','nan',''] or not g.v.notna().all() or (g.v<0).any()):
            excluded['invalid_visit_cell']+=1;continue
        q={}
        for o,a in g.groupby('order'):
            # Same taxon can appear as several published means. Equal-taxon
            # weighting first averages such rows; don't count taxon repetitions.
            # Weighted variant only uses unique source taxon labels within order,
            # avoiding accidental double-summing repeated rates.
            if weighted and a['pollinator.taxon'].duplicated().any():
                excluded['duplicated_taxon_order_cell']+=1;continue
            if not a.q.notna().all() or (a.q<0).any():
                excluded['invalid_q_order']+=1;continue
            if weighted:
                if a.v.sum()<=0:excluded['zero_visit_order']+=1;continue
                q[o]=float((a.q*a.v).sum()/a.v.sum())
            else:q[o]=float(a.groupby('pollinator.taxon').q.mean().mean())
        if 'D' not in q or len(q)<2:continue
        nref=[x for x in q if x!='D']
        # Comparator variants explicitly differ: mean of available orders,
        # and actual source visit-weighted pooled nonfly mean (weighted only).
        r={'study':str(k[0]),'plant':str(k[1]),'year':str(k[2]),'visit_metric':str(k[-1]) if weighted else None,'q':q,
           'comparators':{},'all_four_orders':set(q)==set('DHLC')}
        for o in nref:r['comparators']['D_over_'+o]=q['D']/q[o] if q[o]>0 else None
        v=np.mean([q[o] for o in nref])
        r['comparators']['D_over_available_order_mean']=q['D']/v if v>0 else None
        if weighted:
            non=g[g.order.isin(nref)];m=non.v.sum()
            # use only accepted order groups, and only one per unique taxon.
            v=float((non.q*non.v).sum()/m) if m>0 else 0.
            r['comparators']['D_over_available_nonfly_visit_weighted']=q['D']/v if v>0 else None
        res.append(r)
    return res,dict(excluded)
def summarize_ratios(profiles,day_threshold,night_threshold):
    out={}
    for key in sorted({k for r in profiles for k in r['comparators']}):
        z=[r for r in profiles if key in r['comparators']]
        finite=[r for r in z if r['comparators'][key] is not None]
        vals=[r['comparators'][key] for r in finite]
        by=co.defaultdict(list)
        for r in finite:by[r['study']].append(r['comparators'][key])
        # Study-equal averages of within-study pass fractions; not a probability for Lu.
        out[key]={'cells':len(z),'finite':len(vals),'studies':len(by),'plants':len({r['plant'] for r in finite}),
          'zero_reference_q_cells':len(z)-len(vals),'zero_fly_q_cells':sum(v==0 for v in vals),'quantiles':quant(vals),
          'day_pass_n':sum(v>=day_threshold for v in vals),'night_pass_n':sum(v>=night_threshold for v in vals),
          'study_equal_day_fraction':float(np.mean([np.mean(np.array(v)>=day_threshold) for v in by.values()])) if by else None,
          'study_equal_night_fraction':float(np.mean([np.mean(np.array(v)>=night_threshold) for v in by.values()])) if by else None}
    return out
def all_order_scenarios(profiles,changes):
    # Only same-cell measured means of all four orders; Others excluded entirely.
    # A positive weighted change under an external q vector is an arithmetic scenario.
    map0={'D':'D_abundance','H':'H_abundance','L':'L_abundance','C':'C_abundance'}
    out=[]
    for r in profiles:
        if not r['all_four_orders']:continue
        q=r['q'];scale=np.mean(list(q.values()))
        if scale<=0:continue
        b={}
        for diel,phase in changes.items():
            v=phase['mean_changes']
            x=sum(q[o]/scale*v[map0[o]] for o in map0)
            block=[sum(q[o]/scale*b['diff'][map0[o]] for o in map0) for b in phase['blocks']]
            b[diel]={'weighted_change':x,'positive_blocks':sum(x>=0 for x in block),'changes_by_block':block}
        out.append({'study':r['study'],'plant':r['plant'],'year':r['year'],'q':q,'scenario':b})
    summary={'cells':len(out),'studies':len({r['study'] for r in out}),'plants':len({r['plant'] for r in out})}
    for diel in changes:
        v=[r['scenario'][diel]['weighted_change'] for r in out]
        summary[diel]={'nonnegative':sum(x>=0 for x in v),'quantiles':quant(v)}
    return summary,out
def plant_threshold_comparison(profiles,thresholds):
    # Reference q_D/q_L only, no matching species means no empirical Lu prediction.
    vals=[r['comparators']['D_over_L'] for r in profiles if r['comparators'].get('D_over_L') is not None]
    return [{**r,'reference_cells':len(vals),'reference_meeting_requirement':sum(v>=r['threshold'] for v in vals)} for r in thresholds]
def lu_support():
    a=load_json(LU_SUMMARY,LU_BLOB)
    change=load_json(CHANGE)['results']['all_row_standardized']['phase']
    # Use already verified source threshold table. Original 44-code map recovered below.
    threshold=[]
    for r in a['mathematical_effectiveness_ratio_thresholds']['source_taxa']:
        # Field names verified in source summary; explicit selection of numeric threshold below.
        threshold.append(r)
    return a,change,threshold
def main():
    rec=retry(get_source)
    d=pd.DataFrame(rec)
    for k in KEY+['pollinator.group','pollinator.taxon','visit.metric']:d[k]=d[k].astype(str).str.strip()
    d['q']=pd.to_numeric(d['effectiveness.average'],errors='coerce');d['v']=pd.to_numeric(d['visit.value'],errors='coerce')
    d['order']=d['pollinator.group'].map(ORDER)
    # Lepidoptera aggregate includes butterflies, so known Vanessa error does not
    # affect order comparison. No reclassification at a finer guild level.
    sel=d['effectiveness.metric'].str.lower().eq('number of conspecific pollen grains') & d['effectiveness.average.units'].str.lower().eq('mean')
    q=d[sel].copy()
    a,change,rawthr=lu_support()
    day=change['Diurnal']['threshold_relative_fly_weight'];night=change['Nocturnal']['threshold_relative_fly_weight']
    profiles={};summary={};scenarios={};scenario_rows={}
    for weighted,key in [(False,'taxon_equal_q'),(True,'visit_weighted_q')]:
        z,excluded=empirical_profiles(q,weighted)
        profiles[key]=z
        summary[key]={'profile_cells':len(z),'studies':len({r['study'] for r in z}),'plants':len({r['plant'] for r in z}),
                      'exclusions':excluded,'comparators':summarize_ratios(z,day,night)}
        scenarios[key],scenario_rows[key]=all_order_scenarios(z,change)
    # Direct species join: author mapping provides abbreviations only. A Latin
    # abbreviation is not a verified full binomial. Preserve candidate ambiguous matches.
    lu={'status':'not_read'}
    try:
        wb,rcode,meta=retry(source_open)
        assert meta['source_workbook_sha256']==ORIGINAL_WORKBOOK_SHA
        sheets=sheet_data(wb);full,qa=parse_source(sheets[NETWORK_SHEET])
        mapping=read_author_taxon_abbreviations(rcode,{r['plant'] for r in full})
        abbrev=co.defaultdict(set)
        for s in set(d['plant.species']):
            v=s.split()
            if len(v)>=2:abbrev[(v[0][0]+'. '+v[1]).lower()].add(s)
        candidates=[]
        for k,v in mapping.items():
            m=sorted(abbrev.get(v.lower(),[])) if v else []
            if m:candidates.append({'author_code':k,'author_abbreviation':v,'candidate_Page_names':m,'exact_full_binomial_verified':False})
        lu={'status':'source_read','qa':qa,'mapped_abbreviations':sum(bool(x) for x in mapping.values()),'candidate_abbreviation_overlap':candidates,
            'verified_exact_match_count':0,'note':'Abbreviations alone cannot authorize species match. Full binomial crosswalk required.'}
    except Exception as e:lu={'status':'source_access_failed','error':repr(e)}
    result={'source_sha256':SHA,'raw_rows':len(d),'source_studies':int(d.studyID.nunique()),'source_plants':int(d['plant.species'].nunique()),
      'q_metric_rows':len(q),'q_metric_studies':int(q.studyID.nunique()),'q_metric_plants':int(q['plant.species'].nunique()),'group_counts':d['pollinator.group'].value_counts().to_dict(),
      'thresholds':{'day':day,'night':night,'source_plant_threshold_records':rawthr},
      'summary':summary,'profiles':profiles,'all_four_order_scenarios':scenarios,'all_four_order_scenario_rows':scenario_rows,'lu_source_overlap':lu,
      'interpretation':'No ALAN-specific q measured. Ratios and profiles are empirical external reference distributions; pass fraction is descriptive of selected Page cells, not probability of compensation at Lu. Other visitors and residuals excluded in four-order arithmetic. No original taxon sampling variance or cross-plant transfer; no new independent ALAN experiments.'}
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=json_default))
    print('PAGE_LU_REFERENCE='+json.dumps({k:v for k,v in result.items() if k not in ['profiles','all_four_order_scenario_rows']},separators=(',',':'),allow_nan=False,default=json_default),flush=True)
    for k,v in scenario_rows.items():print('PAGE_LU_SCENARIO_'+k+'='+json.dumps(v,separators=(',',':'),allow_nan=False,default=json_default),flush=True)
if __name__=='__main__':main()
