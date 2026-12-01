#!/usr/bin/env python3
"""Frozen retrospective stage-lane registry and exploratory meta-analysis.
Run from repository root. No network access required. No final-review status changes.
"""
import csv, hashlib, json, math, sys
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import t
ROOT=Path('database/alan_experiments')
HERE=ROOT/'meta_registry_20261201'
OUT=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'generated'
OUT.mkdir(parents=True,exist_ok=True)
source_hashes={}
def read(name,kind='csv'):
    p=ROOT/name;b=p.read_bytes()
    source_hashes[name]={'sha256':hashlib.sha256(b).hexdigest(),'git_blob_sha1':hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()}
    return json.loads(b) if kind=='json' else pd.read_csv(p,keep_default_na=False)
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def savecsv(name,rows):
    pd.DataFrame(rows).to_csv(OUT/name,index=False)
def log(tag,x):print(tag+'='+json.dumps(clean(x),separators=(',',':'),allow_nan=False,ensure_ascii=True),flush=True)
def meta(rows):
    y=np.array([r['y'] for r in rows],float);v=np.array([r['v'] for r in rows],float)
    k=len(y)
    assert k>=2 and np.isfinite(y).all() and np.isfinite(v).all() and np.all(v>0)
    assert len({r['programme'] for r in rows})==k
    def objective(a):
        w=1/(v+a);b=(w@y)/w.sum()
        return float(np.log(v+a).sum()+np.log(w.sum())+w@((y-b)**2))
    if k==2:
        tau=max(0.,float(((y[0]-y[1])**2-v.sum())/2))
        # two-study restricted likelihood analytic solution; verify with
        # independent bounded numerical optimization, including zero boundary.
        z=minimize_scalar(objective,bounds=(0,max(100,100*tau)),method='bounded',options={'xatol':1e-12})
        assert objective(tau)<=min(objective(0),z.fun)+1e-7
    else:
        z=minimize_scalar(objective,bounds=(0,max(100,float(np.var(y))*100)),method='bounded',options={'xatol':1e-12})
        tau=float(z.x) if z.fun<objective(0)-1e-10 else 0.
    w=1/(v+tau);b=float(w@y/w.sum());Q=float(w@((y-b)**2));se=math.sqrt(max(1.,Q/(k-1))/w.sum());crit=t.ppf(.975,k-1)
    eq=float(y.mean());eh=float(crit*y.std(ddof=1)/math.sqrt(k))
    return dict(k=k,lineages=len({r['lineage'] for r in rows}),log_ratio=b,ratio=math.exp(b),lower=math.exp(b-crit*se),upper=math.exp(b+crit*se),tau2=tau,Q=Q,se_mKH=se,df=k-1,
        equal_programme_ratio=math.exp(eq),equal_lower=math.exp(eq-eh),equal_upper=math.exp(eq+eh),negative=int((y<0).sum()),positive=int((y>0).sum()),weights={r['programme']:float(q) for r,q in zip(rows,w/w.sum())},
        all_source_intervals_not_independent_evidence=True)
registry=[];lane_notes={}
def row(lane,programme,lineage,doi,y,v,n,source,status,note):
    y=float(y) if y is not None else None;v=float(v) if v is not None else None
    assert y is None or np.isfinite(y)
    assert v is None or np.isfinite(v) and v>0
    registry.append(dict(lane=lane,programme=programme,lineage=lineage,doi=doi,y=y,v=v,ratio=math.exp(y) if y is not None else None,physical_units=n,source=source,status=status,note=note))
def plan(lane,status,note):
    lane_notes[lane]={'status':status,'note':note}
def main():
    legacy=read('effect_catalogue.csv');support=read('synthesis_support_effects.csv')
    assert len(legacy)==len(support)==108 and legacy.effect_id.is_unique and support.effect_id.is_unique
    studies=read('studies.csv')
    review=read('search/unified_review_inventory.csv')
    inv=read('search/unified_review_inventory_summary.json','json')
    assert len(review)==inv['union_reports']==553
    repro=read('reproductive_meta_admission_candidates_20261124.csv')
    # Legacy physical-programme aggregated source inputs.
    s='capture_origin_synthesis/programme_estimates.csv';d=read(s)
    for variant,g in d.groupby('variant'):
        lane='capture_origin_family' if variant=='family_counts_excluding_Ephydridae' else 'capture_origin_source_classification'
        state='working' if lane.endswith('_family') else 'legacy_sensitivity'
        plan(lane,state,'Both programmes from same Michigan research lineage; classification/source-total discrepancy, interference and cell sizes; water/land origin not wet/dry habitat.')
        for r in g.to_dict('records'):
            row(lane,r['programme_id'],'Michigan_Parkinson','10.1371/journal.pone.0240138' if r['programme_id']=='Parkinson2016' else '10.1098/rstb.2022.0361',r['log_ratio'],r['sampling_variance'],'20 mesocosms' if r['programme_id']=='Parkinson2016' else '30 traps',s,state,lane_notes[lane]['note'])
    s='aphid_predator_synthesis/programme_estimates.csv';d=read(s);lane='predator_modifies_aphids_first_report'
    plan(lane,'legacy_sensitivity','First-report terminal count, not final physical programme date; later Penryn dark zero. Strict terminal rule cannot pool.')
    for r in d.to_dict('records'):
        p=r['programme_id'];row(lane,p,p,'10.1098/rstb.2014.0131' if p.startswith('Penryn') else '10.1098/rspb.2017.1195',r['log_ratio'],r['sampling_variance'],'6/cell' if p.startswith('Penryn') else '4 paired blocks',s,'legacy_sensitivity',lane_notes[lane]['note'])
    s='leaf_damage_synthesis/programme_estimates.csv';d=read(s);lane='leaf_area_damage'
    plan(lane,'working','Retained leaf damage, not attack probability or population loss; Dutch/Swiss n2 cluster pairs; menus differ.')
    # DOI is explicitly read from catalogue source study entries when present.
    lookup=dict(zip(studies.study_id,studies.doi))
    for r in d.to_dict('records'):
        p=r['programme'];row(lane,p,p,lookup.get(p,''),r['log_ratio'],r['sampling_variance'],str(r['clusters'])+' clusters',s,'working',lane_notes[lane]['note'])
    s='arthropod_expansion_20261122/chironomid_emergence_20261124/chironomid_emergence_k2_frozen_20261124.json';d=read(s,'json');lane='chironomid_emergence'
    plan(lane,'working','Source-labelled family emergence traps, different observation windows; not aerial attraction.')
    for r,doi in zip(d['programme_estimates'],d['source_dois']):
        row(lane,r['programme'],r['programme'],doi,r['logRR'],r['SE_logRR']**2,str(r['site_independent_n'])+' physical units',s,'working',lane_notes[lane]['note'])
    s='stage_discordance_20261125/cross_system_stage_profiles_summary_20261128.json';d=read(s,'json')
    lane='mummy_relative_host_final'
    plan(lane,'qualified_sensitivity','Two physical programmes but one research lineage; 2017 final-source completeness and morph definition unresolved; count proxy, not parasitism rate.')
    for r in d['core']:
        p=r['id'];a=r['total']
        if r['system']=='parasitoid':
            row(lane,p,'Sanders_lineage','10.1016/j.cub.2018.05.078' if p=='Sanders2016' else '10.1016/j.scitotenv.2022.154893',a['y'],a['v'],'6 blocks',s,'qualified_sensitivity',lane_notes[lane]['note'])
        else:
            row('resource_interaction_proxy_cross_system',p,p,'10.1371/journal.pone.0240138' if p=='Parkinson2016' else '',a['y'],a['v'],str(a['df']+1)+' reference df+1',s,'hold_unlike_endpoints',r.get('scope','')+'; web prey versus buzz not a common biological effect')
    plan('resource_interaction_proxy_cross_system','hold','No pooled heterogeneous predator function effect; older four-programme math-only diagnostic kept as context.')
    for r in d['context']:
        row('context_'+r['lane'],r['id'],r['id'],'',math.log(r['rr']),None,'not admitted',s,'hold',r['reason'])
    for r in d['transport']:
        row('transport_relative_source',r['id']+'_'+r.get('condition',''),r['id'],'',math.log(r['relative']['rr']),r['relative'].get('v'),'not independent menus',s,'hold','Different observation/transport endpoints and physical support; no common pool')
    # New daytime registry: exact original programme means and full paired
    # score covariance, recompute the complete vector before any pooling.
    gi='giavi_sources/giavi2021_pair_arm_means.csv';g=read(gi)
    lu='lu_sources/block_totals.csv';l=read(lu)
    gv=g[g.insect_group.isin(['Diptera','Hymenoptera','Coleoptera'])].pivot(index=['site','treatment'],columns='insect_group',values='dVis').reset_index()
    gcols=['Diptera','Hymenoptera','Coleoptera']
    gg={t:gv[gv.treatment.eq(t)].sort_values('site')[gcols].to_numpy(float) for t in ['T','C']}
    l=l[l.sampling_time.eq('Diurnal')];assert l.n_source_rows.eq(20).all()
    ll={t:l[l.treatment.eq(t)].sort_values('block')[['D_abundance','H_abundance','C_abundance']].to_numpy(float)/20 for t in ['Lit','Unlit']}
    assert gg['T'].shape==gg['C'].shape==(6,3) and ll['Lit'].shape==ll['Unlit'].shape==(5,3)
    labels=['day_three_order_total','day_diptera','day_hymenoptera','day_coleoptera','day_diptera_relative_HC']
    old_g=read('giavi_sources/giavi2021_effects.csv')
    old_l=read('lu_sources/paired_block_descriptive_effects.csv')
    covrows=[];checks=[];day_summary={}
    for programme,lineage,doi,A,B,src,old,ids in [
        ('Giavi2016','Swiss_meadow_network','10.1038/s41467-021-22011-8',gg['T'],gg['C'],gi,old_g,['all_three_orders','Coleoptera','Diptera','Hymenoptera']),
        ('Lu2024','Tibet_Lu','10.1002/ece3.74368',ll['Lit'],ll['Unlit'],lu,old_l,['three_orders_DHC','D_abundance','H_abundance','C_abundance'])]:
        # Fixed 5 components [total,D,H,C,HC]. Difference D-HC on log scale.
        a=np.column_stack([A.sum(1),A,A[:,1:].sum(1)]);b=np.column_stack([B.sum(1),B,B[:,1:].sum(1)])
        ma=a.mean(0);mb=b.mean(0);assert np.all(ma>0) and np.all(mb>0)
        y=np.log(ma/mb);S=a/ma-b/mb;V=np.cov(S,rowvar=False,ddof=1)/len(A)
        W=np.eye(5);W[4]=[0,1,0,0,-1];Y=W@y;C=W@V@W.T
        assert np.max(abs(C-C.T))<1e-12 and np.linalg.eigvalsh(C).min()>-1e-10
        assert np.max(abs(np.diag(C)-np.var(S@W.T,axis=0,ddof=1)/len(A)))<1e-12
        for i,k in enumerate(labels):
            note='Selected plant/menu and observation opportunity differ by source; day 20 source rows/arm/block in Lu; no function, no all-day extrapolation.'
            if i==4:note+=' Relative response of Diptera versus summed two non-Diptera orders, not a stage or efficiency contrast.'
            plan(k,'working',note)
            row(k,programme,lineage,doi,Y[i],C[i,i],str(len(A))+' paired blocks',src,'working',note)
            if i<4:
                if programme=='Giavi2016':
                    q=old[old.effect_id.eq('Giavi2021_'+['all_three_orders','Diptera','Hymenoptera','Coleoptera'][i])].iloc[0]
                    oy,ov=float(q.lnRR),float(q.sampling_variance)
                else:
                    q=old[(old.diel=='Diurnal')&(old.metric=='source_row_mean')&(old.endpoint==['three_orders_DHC','D_abundance','H_abundance','C_abundance'][i])].iloc[0]
                    oy,ov=float(q.lnRR),float(q.paired_delta_variance)
                checks.append({'programme':programme,'lane':k,'log_error':abs(Y[i]-oy),'variance_error':abs(C[i,i]-ov)})
                assert max(abs(Y[i]-oy),abs(C[i,i]-ov))<1e-10
            for j,h in enumerate(labels):covrows.append({'programme':programme,'effect1':k,'effect2':h,'covariance':float(C[i,j])})
        day_summary[programme]={'means_lit':ma.tolist(),'means_dark':mb.tolist(),'y':Y.tolist(),'covariance':C.tolist(),'lane_order':labels}
    # Nocturnal total: explicit unknown correlation sensitivity, not adopted.
    s='stage_discordance_20261125/nocturnal_visitation_diel_stage_20261126.json';d=read(s,'json')
    lane='night_total_visits_unknown_covariance'
    plan(lane,'covariance_sensitivity_only','Knop paired covariance absent; Lu source effort unresolved. Not an admitted weighted meta estimate.')
    k=d['knop']
    row(lane,'Knop2015','Swiss_meadow_network','10.1038/nature23288',k['y'],None,'7 paired meadows',s,'hold_unknown_covariance','Published SEMs, pair rho unknown.')
    for mode in ['source_block_total','source_row_mean']:
        v=d['lu'][mode]['base']['Nocturnal|abundance']
        row(lane,'Lu2024_'+mode,'Tibet_Lu','10.1002/ece3.74368',v['y'],v['v'],'5 paired blocks',s,'hold_alternative_aggregation','Alternative measurement views, not two experiments.')
    sens=[]
    for mode in ['source_block_total','source_row_mean']:
        q=d['lu'][mode]['base']['Nocturnal|abundance']
        for rho in np.linspace(-1,1,201):
            a,b=k['relative_se'];v=a*a+b*b-2*rho*a*b
            z=meta([{'programme':'Knop2015','lineage':'Swiss','y':k['y'],'v':v},{'programme':'Lu2024','lineage':'Tibet','y':q['y'],'v':q['v']}])
            sens.append({'mode':mode,'assumed_rho':rho,'assumed_Knop_v':v,**{h:z[h] for h in ['ratio','lower','upper','tau2']}})
    # Additional results explicitly held rather than lost.
    for p,doi,y,source,reason in [
      ('Xue2026','10.1002/ecy.70458',math.log(.246),'herbivory_validation_20261129/xue/README.md','Mixed watergrass herbivore modifier; no independent light-zone ID/variance.'),
      ('Xiao2025','10.1098/rspb.2024.2811',math.log(1.699),'herbivory_validation_20261129/xiao/README.md','Terrestrial herbivore modifier; 3 rooms per arm, unknown pairing, different habitat/plant/consumer.'),
      ('Ecotron2020','10.1098/rstb.2022.0366',math.log(6.846),'water_moderation_20261130/ecotron_guild_verified.json','Single physical programme; plant-feeder vs biomass at phase2; phase dependence and no causal mediation.'),
      ('Penryn2012_2016','10.1002/ece3.9157',math.log(.646),'interaction_balance_20261130/penryn_shared_colors_results.json','Focal Lotus relative other3 plants under herbivore+predator package; no general wet species inference.'),
      ('Hey2017','10.1007/s00442-020-04679-9',math.log(.5253),'water_moderation_20261130/hey_wei_results.json','Single biomass irrigation manipulation, two densities; not measured wet affinity or drought.'),
      ('Wang2021_22','10.1038/s41467-024-52465-5',None,'interaction_balance_20261130/tibetan_site_recovery_verified_20261201.json','No manipulated ALAN; regional context only.'),
      ('Page2021','10.1002/ajb2.1764',None,'interaction_balance_20261130/page_lu_reference_verified.json','No manipulated ALAN; external single-visit reference, no species match.'),
      ('Lu2024','10.1002/ece3.74368',None,'interaction_balance_20261130/lu_withinplant_diversity_verified_20261201.json','One five-pair programme; no compatible independent night composition replication; not an lnRR.'),
      ('KendallNicholson2025','10.1111/ele.70036',None,'reproductive_meta_admission_candidates_20261124.csv','Secondary meta of baseline access, no manipulated ALAN.')]:
        row('additional_hold_context',p,p,doi,y,None,'not admitted',source,'hold',reason)
    # Each lane is estimated only for explicit working/qualified/legacy rows.
    results=[];diagnostics={}
    for lane,note in lane_notes.items():
        q=[r for r in registry if r['lane']==lane and r['status'] in ['working','legacy_sensitivity','qualified_sensitivity']]
        if len(q)<2:continue
        z=meta(q);weights=z.pop('weights')
        results.append({'lane':lane,'status':note['status'],**z,'note':note['note']})
        diagnostics[lane]={'weights':weights,'programmes':[r['programme'] for r in q],
            'leave_one_out':{r['programme']:meta([x for x in q if x is not r]) if len(q)>2 else {'remaining_programme':next(x['programme'] for x in q if x is not r),'ratio':next(x['ratio'] for x in q if x is not r),'status':'not_pooled_k1'} for r in q}}
    # Cross-check three historical stages against the frozen published estimates.
    validation=[]
    for lane,source,selector,ratio_col,lower_col,upper_col in [
      ('capture_origin_family','capture_origin_synthesis/pooled_estimates.csv','family_counts_excluding_Ephydridae','ratio','lower','upper'),
      ('capture_origin_source_classification','capture_origin_synthesis/pooled_estimates.csv','source_defined_menu_mean_counts','ratio','lower','upper'),
      ('predator_modifies_aphids_first_report','aphid_predator_synthesis/pooled_estimate.csv',None,'ratio','lower','upper'),
      ('leaf_area_damage','leaf_damage_synthesis/pooled_estimate.csv',None,'ratio','lower','upper')]:
        old=read(source);o=old[old.variant.eq(selector)].iloc[0] if selector else old.iloc[0]
        r=next(r for r in results if r['lane']==lane)
        errs={k:abs(math.log(r[k])-math.log(float(o[j]))) for k,j in [('ratio',ratio_col),('lower',lower_col),('upper',upper_col)]}
        assert max(errs.values())<1e-4,(lane,errs)
        validation.append({'lane':lane,'log_scale_errors':errs})
    # Review/disposition preserves all legacy rows and report-level coverage;
    # mapping is computational and explicitly non-final.
    a=legacy.merge(support[['effect_id','candidate_group','candidate_primary_row','source_total_unresolved']],on='effect_id',validate='1:1')
    dispositions=[]
    for r in a.to_dict('records'):
        c=r['candidate_group'];note='No new lane admission from this row; compatible endpoint/physical support and final adjudication unresolved.'
        status='retained_hold'
        if str(r['candidate_primary_row']).lower()!='true':status='supplementary_or_source_hold';note='Duplicate time summary or source total inconsistency retained.'
        elif c in ['day_visits_three_order_sum','day_visits_Coleoptera','day_visits_Diptera','day_visits_Hymenoptera']:
            status='represented_in_working_daytime_programme';note='Recomputed from physical paired means; same observation vector, no cross-lane duplication as independent evidence.'
        elif c in ['aquatic_origin_capture','terrestrial_origin_capture']:
            status='represented_in_aggregate_origin_lane';note='Source-unit menu aggregate used, not row-wise meta.'
        elif c=='plant_herbivory':
            status='related_to_leaf_damage_lane';note='Guo site-level aggregation used, source effect row not separately admitted.'
        elif c in ['aphid_abundance','standing_mummy_count_not_parasitism_rate']:
            status='related_to_derived_count_stage';note='Selected derived first-report or final mummy/host programme summaries only; other endpoints remain held.'
        dispositions.append({'effect_id':r['effect_id'],'study_id':r['study_id'],'programme_id':r['programme_id'],'candidate_group':c,'status':status,'reason':note,'final_adjudicated':False})
    bydoi=defaultdict(list)
    for r in registry:
        if r['doi']:bydoi[r['doi'].lower()].append(r)
    sdoi={str(r.doi).lower():r.study_id for r in studies.itertuples() if str(r.doi)}
    rdoi={str(r.doi).lower():r.report_id for r in repro.itertuples() if str(r.doi)}
    rdisp=[]
    for r in review.to_dict('records'):
        k=r['report_key'];doi=k[4:].lower() if k.startswith('doi:') else ''
        z=bydoi.get(doi,[])
        if any(x['status']=='working' for x in z):state='working_lane_link'
        elif z:state='sensitivity_or_context_link'
        elif doi in sdoi or doi in rdoi:state='existing_extraction_or_candidate_hold'
        else:state='unadjudicated_inventory_record'
        rdisp.append({**r,'registry_link':state,'lanes':';'.join(sorted({x['lane'] for x in z})),'final_eligibility':'not_adjudicated'})
    summary={'registry_rows':len(registry),'working_programme_effect_rows':sum(x['status']=='working' for x in registry),'working_lanes':sum(x['status']=='working' for x in results),
        'legacy_or_qualified_sensitivity_lanes':sum(x['status']!='working' for x in results),'unique_working_programmes':len({x['programme'] for x in registry if x['status']=='working'}),
        'all_legacy_rows':len(dispositions),'legacy_disposition':dict(Counter(x['status'] for x in dispositions)),
        'reproductive_candidates_retained':len(repro),'review_inventory':{'reports':len(review),'primary_read':inv['primary_read_documented_reports'],'pending_followup':inv['pending_documented_fulltext_followup_reports'],'link_status':dict(Counter(x['registry_link'] for x in rdisp))},
        'new_final_systematic_adjudications':0,'systematic_review_complete':False,
        'night_sensitivity':{'scenarios':len(sens),'point_range':[min(x['ratio'] for x in sens),max(x['ratio'] for x in sens)],'all_include_one':all(x['lower']<=1<=x['upper'] for x in sens)},
        'models':results,'legacy_replay_validation':validation,'daytime_original_replay_validation':checks}
    savecsv('programme_effects.csv',registry);savecsv('meta_results.csv',results);savecsv('covariance_daytime.csv',covrows);savecsv('sensitivity_night.csv',sens)
    savecsv('legacy_catalogue_disposition.csv',dispositions);savecsv('report_disposition.csv',rdisp)
    repro.assign(registry_decision='hold_not_final').to_csv(OUT/'reproductive_candidates.csv',index=False)
    (OUT/'summary.json').write_text(json.dumps(clean(summary),indent=2,allow_nan=False))
    (OUT/'provenance.json').write_text(json.dumps({'source_hashes':source_hashes,'protocol_sha256':hashlib.sha256((HERE/'PROTOCOL.md').read_bytes()).hexdigest(),'daytime':clean(day_summary),'diagnostics':clean(diagnostics),'lane_notes':lane_notes},indent=2,allow_nan=False))
    # Compact complete outputs for verification and archive from completed run.
    log('META_SUMMARY',summary)
    log('META_REGISTRY',registry)
    log('META_DAY_COVARIANCE',covrows)
    log('META_SOURCE_HASHES',source_hashes)
    log('META_DIAGNOSTICS',diagnostics)
if __name__=='__main__':main()
