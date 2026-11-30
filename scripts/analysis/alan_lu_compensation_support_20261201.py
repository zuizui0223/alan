#!/usr/bin/env python3
"""Reproduce Lu 2026 compensation-support audit from archived source summaries.
Usage: python scripts/analysis/alan_lu_compensation_support_20261201.py github-actions-artifact-14401198217.zip database/alan_experiments/lu_sources/block_totals.csv
"""
import csv, hashlib, io, json, sys, zipfile
from collections import Counter
from itertools import product
from pathlib import Path

JSON_SHA='0c816ee60601d90553efbb7602d36f067d5304ac05cae182971261579eb8cf1e'
CSV_BLOB='db4693f7079eca9947a94aeb2ed81e2357cbeec0'
G=['L','D','H','C','O']
EPS=1e-10
def minmax(ds,ranges):
    return [sum(min(d*a,d*b) for d,(a,b) in zip(ds,ranges)),sum(max(d*a,d*b) for d,(a,b) in zip(ds,ranges))]
def status(lo,hi):
    return 'loss_all_weights' if hi<-EPS else 'nonnegative_all_weights' if lo>=-EPS else 'weight_dependent'
def threshold(m,f,o,qo):
    b=m+o*qo
    if f>0:return dict(kind='minimum',value=max(0,-b/f))
    if f==0:return dict(kind='all_nonnegative' if b>=0 else 'impossible',value=None)
    return dict(kind='impossible',value=None) if b<0 else dict(kind='maximum',value=b/(-f))

def analyze(raw,blockraw):
    assert hashlib.sha256(raw).hexdigest()==JSON_SHA
    assert hashlib.sha1(b'blob '+str(len(blockraw)).encode()+b'\0'+blockraw).hexdigest()==CSV_BLOB
    j=json.loads(raw)
    assert j['source_original_DOI']=='10.1002/ece3.74368'
    assert j['source_original_measured_table']['source_valid_plant_visitation_rows']==1605 and j['source_spatial_pairs']==5
    panels={}
    for key,v in j['same_plant_study_within_network_view'].items():
        records=[]
        rows=v['night_largest_documented_species_changes_descriptive']
        assert len(rows)==v['night_source_species_with_at_least_two_independent_block_pairs']==10
        for r in rows:
            m=r['moth_visits_lit_minus_dark'];f=r['fly_visits_lit_minus_dark'];t=r['all_visits_lit_minus_dark'];o=t-m-f
            assert r['source_spatial_block_pairs']>=2
            scenarios={}
            for flo,fhi,olo,ohi in [(0,2,0,2),(.5,2,.5,2),(.25,4,.25,4),(0,4,0,4),(0,10,0,10)]:
                lo,hi=minmax([m,f,o],[(1,1),(flo,fhi),(olo,ohi)])
                scenarios[f'{flo}:{fhi}|{olo}:{ohi}']=dict(lo=lo,hi=hi,status=status(lo,hi))
            records.append(dict(plant=r['original_taxon_code'],blocks=r['source_spatial_block_pairs'],source_rows=r['original_source_plant_rows'],delta=[m,f,o],total=t,fly_thresholds={str(q):threshold(m,f,o,q) for q in [0,.5,1,2]},scenarios=scenarios))
        down=[r for r in records if r['delta'][0]<0]
        panels[key]=dict(n=len(records),moth_down=len(down),moth_down_fly_up=sum(r['delta'][1]>0 for r in down),moth_down_total_nonnegative=sum(r['total']>=0 for r in down),sum_delta_moth_down=[sum(r['delta'][i] for r in down) for i in range(3)],status_counts={k:dict(Counter(r['scenarios'][k]['status'] for r in down)) for k in records[0]['scenarios']},records=records)
    names=['same_plant_block_any_round','same_plant_block_round_repeat']
    d0,d1=({r['plant']:r for r in panels[k]['records']} for k in names)
    assert set(d0)==set(d1)
    both=[p for p in d0 if d0[p]['delta'][0]<0 and d1[p]['delta'][0]<0]
    stable={k:dict(n_both_moth_loss=len(both),loss_both=[p for p in both if all(d[p]['scenarios'][k]['status']=='loss_all_weights' for d in [d0,d1])],nonnegative_both=[p for p in both if all(d[p]['scenarios'][k]['status']=='nonnegative_all_weights' for d in [d0,d1])]) for k in d0[next(iter(d0))]['scenarios']}
    c=j['source_temporal_day_night_same_flower_substitution']
    M=c['total_night_moth_visit_decline_among_night_moth_declining_same_plant_pairs'];N=c['positive_night_fly_visit_gain_on_those_same_plant_pairs'];D=c['positive_day_fly_visit_gain_on_those_same_plant_pairs']
    assert (M,N,D)==(372,41,105)
    cross=dict(moth_loss=M,positive_night_gain=N,positive_day_gain=D,matched_pairs=c['same_plant_and_spatial_block_has_both_arms_for_day_and_night'],moth_loss_pairs=c['patterns']['night_moth_down']['source_plant_block_pairs'],neither_fly_increase=c['patterns']['night_moth_down_without_fly_increase']['source_plant_block_pairs'],equal_effort_assumption=[dict(day_weight=w,optimistic_count_coverage=(N+w*D)/M,minimum_common_fly_efficiency=M/(N+w*D)) for w in [0,.25,.5,1,2,4]],minimum_day_weight_if_both_fly_efficiency_equal_moth=(M-N)/D,minimum_day_efficiency_if_night_efficiency_1=(M-N)/D,minimum_day_efficiency_if_night_efficiency_2=(M-2*N)/D)
    a=list(csv.DictReader(io.StringIO(blockraw.decode())))
    assert len(a)==20
    lookup={(r['sampling_time'],r['treatment'],int(r['block'])):r for r in a}
    blocks=[]
    for b in range(1,6):
        modes={}
        for mode in ['counts','per20_source_rows']:
            d={}
            for phase in ['Nocturnal','Diurnal']:
                l=lookup[phase,'Lit',b];u=lookup[phase,'Unlit',b]
                den=lambda r:1 if mode=='counts' else int(r['n_source_rows'])/20
                d[phase]=[int(l[g+'_abundance'])/den(l)-int(u[g+'_abundance'])/den(u) for g in G]
            modes[mode]=d
        blocks.append(dict(block=b,strict_rows=all(int(lookup[p,t,b]['n_source_rows'])==20 for p,t in product(['Nocturnal','Diurnal'],['Lit','Unlit'])),**modes))
    community=[]
    for mode,bb in [('counts',blocks),('per20_source_rows',blocks),('counts',[r for r in blocks if r['strict_rows']])]:
        night=[sum(b[mode]['Nocturnal'][i] for b in bb) for i in range(5)];day=[sum(b[mode]['Diurnal'][i] for b in bb) for i in range(5)]
        settings=[]
        for w,k in product([0,.5,1,2],[1,2,4]):
            lo,hi=minmax(night+[w*x for x in day],[(1,1)]+[(1/k,k)]*9)
            settings.append(dict(day_weight=w,max_relative_efficiency=k,min_weighted_change=lo,max_weighted_change=hi,status=status(lo,hi)))
        frontier=[]
        for w in [0,.5,1,2]:
            ds=[a+w*b for a,b in zip(night,day)]
            frontier.append(dict(day_weight=w,delta_all=ds,fly_threshold=threshold(sum(ds)-ds[1],ds[1],0,0)))
        community.append(dict(mode=mode,blocks=[b['block'] for b in bb],night=night,day=day,settings=settings,frontier=frontier))
    return dict(source=dict(artifact=14401198217,inner_sha256=JSON_SHA,block_csv_blob=CSV_BLOB,original_workbook_sha256=j['original_data_sha256']),scope='Conditional fixed-efficiency scenarios. Source summaries rather than original raw workbook. Night plant-specific comparisons use ten plants with at least two paired blocks; unknown other orders pooled with a common hypothetical efficiency. Cross-diel positive gains are an optimistic count-only scenario conditional on comparable effort; community table has different observation grain. No measured pollen efficiencies or ALAN mediation.',plant_panels=panels,stable_across_support=stable,cross_diel_positive_gain_scenario=cross,community_guild_order=G,community_blocks=blocks,community_panels=community)
if __name__=='__main__':
    with zipfile.ZipFile(sys.argv[1]) as z: raw=z.read('source_original_45plant_within_block.json')
    print(json.dumps(analyze(raw,Path(sys.argv[2]).read_bytes()),ensure_ascii=False,indent=2,allow_nan=False))
