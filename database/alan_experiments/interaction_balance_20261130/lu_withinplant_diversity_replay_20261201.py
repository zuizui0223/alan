#!/usr/bin/env python3
"""Within-plant vs pooled guild evenness in source-verified Lu ECE workbook.
Five physical spatial pairs, two distinct author worksheets; never pool them.
Conditional positive-visit support, plus zero-inclusive count audit.
Entropy decomposition and loss/gain arithmetic are not causal mediation.
"""
import collections as co,itertools,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.special import gammaln
from scripts.acquisition.alan_lu2026_original_workbook_schema import source_open,sheet_data,ORIGINAL_WORKBOOK_SHA
from scripts.analysis.alan_lu2026_original_fullnetwork_sameflower_20261118 import parse_source,NETWORK_SHEET
from scripts.analysis.alan_lu2026_original_sameplant_guild_replacement import indexed_original,RAW_SHEET
G=['Lepidoptera','Diptera','Hymenoptera','Coleoptera','Others']
BLOCKS=['1','2','3','4','5']
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.generic):return clean(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def log(tag,x):print(tag+'='+json.dumps(clean(x),separators=(',',':'),allow_nan=False,ensure_ascii=True),flush=True)
def source():
    for i in range(3):
        try:
            b,rc,meta=source_open()
            assert meta['source_workbook_sha256']==ORIGINAL_WORKBOOK_SHA
            s=sheet_data(b)
            f,qa=parse_source(s[NETWORK_SHEET]);o,blocks=indexed_original(s[RAW_SHEET])
            return {'full':pd.DataFrame(f),'focal':pd.DataFrame(o)},qa
        except Exception:
            if i==2:raise
            time.sleep(2**i)
def H(p):
    p=np.asarray(p,float);v=p[p>0]
    return float(-np.sum(v*np.log(v)))
def hill2(p):return float(1/np.sum(np.asarray(p,float)**2))
def rare(v,m):
    N=int(sum(v))
    if N<m:return None
    def lc(n,k):return -np.inf if n<k else gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    return float(sum(1-np.exp(lc(N-int(x),m)-lc(N,m)) for x in v if x>0))
def metrics(c):
    n=float(c.sum())
    if n<=0:return None
    p=c/n
    return {'H':H(p),'hill2':hill2(p),'top':float(p.max()),'rich5':rare(c,5),'rich10':rare(c,10),'rich20':rare(c,20)}
def pair_rows(d,mode):
    keys=['plant','phase','block','round','repeat']
    sizes=d.groupby(keys+['arm']).size().rename('n').reset_index()
    dup=sizes[sizes.n>1]
    if mode=='unique_keys':
        bad=dup[keys].drop_duplicates().assign(bad=True)
        d=d.merge(bad,on=keys,how='left')
        d=d[d.bad.isna()].drop(columns='bad')
    # aggregate counts by observed arm. Matched-round modes require records
    # in both arms; the loose block mode does not require same round.
    keys2=keys if mode!='loose_block' else keys[:3]
    a=d.groupby(keys2+['arm'])[G].sum().unstack('arm')
    both=a.dropna().copy()
    L=both.xs('lit',axis=1,level='arm')[G]
    D=both.xs('dark',axis=1,level='arm')[G]
    assert L.index.equals(D.index)
    # Collapse matched survey keys into same plant/block/diel cells.
    ix=keys[:3]
    A=L.groupby(level=ix).sum();B=D.groupby(level=ix).sum()
    n=L.groupby(level=ix).size()
    p=[]
    for key in A.index:
        l=A.loc[key].to_numpy(float);b=B.loc[key].to_numpy(float)
        p.append({'plant':key[0],'phase':key[1],'block':key[2],'matched_keys':int(n.loc[key]),
                  'L':l,'D':b,'NL':float(l.sum()),'ND':float(b.sum())})
    qa={'source_rows':len(d),'duplicate_arm_keys_in_unfiltered_sheet':len(dup),'rows_in_duplicate_arm_keys':int(dup.n.sum()),
        'matched_keys':len(both),'plant_block_diel_cells':len(p),
        'source_total_by_arm':d.groupby(['phase','arm'])[G].sum().sum(axis=1).to_dict()}
    # tuple keys converted to strings by clean.
    return p,qa
def infer(v):
    valid=[(k,x) for k,x in v.items() if x is not None and np.isfinite(x)]
    a=np.array([x for _,x in valid],float);n=len(a)
    out={'blocks':n,'values':dict(valid),'mean':float(a.mean()) if n else None,
         'positive':int((a>1e-10).sum()),'negative':int((a<-1e-10).sum())}
    if n!=5:return dict(out,status='descriptive_missing_blocks')
    m=float(a.mean());h=float(t.ppf(.975,4)*a.std(ddof=1)/np.sqrt(5))
    null=[float(np.mean(a*np.asarray(s))) for s in itertools.product([-1,1],repeat=5)]
    return dict(out,status='five_block_reference',ci=[m-h,m+h],
                signflip_reference_p=float(np.mean(np.abs(null)>=abs(m)-1e-12)),
                leave_one_range=[min(float(np.delete(a,i).mean()) for i in range(5)),max(float(np.delete(a,i).mean()) for i in range(5))])
def entropy_decomposition(L,D):
    nl=L.sum(1);nd=D.sum(1);assert np.all(nl>0) and np.all(nd>0)
    pL=L/nl[:,None];pD=D/nd[:,None]
    wL=nl/nl.sum();wD=nd/nd.sum()
    hL=np.array([H(x) for x in pL]);hD=np.array([H(x) for x in pD])
    gl=H(wL@pL);gd=H(wD@pD)
    al=float(wL@hL);ad=float(wD@hD)
    bl=gl-al;bd=gd-ad
    within=float(((wL+wD)/2)@(hL-hD))
    weights=float((wL-wD)@((hL+hD)/2))
    beta=bl-bd
    assert abs((gl-gd)-(within+weights+beta))<1e-10
    # Equal plant weights remove changes in overall visitation shares.
    eL=pL.mean(0);eD=pD.mean(0)
    eqgamma=H(eL)-H(eD);eqalpha=float((hL-hD).mean())
    return {'gamma_H_diff':gl-gd,'within_H_weighted_diff':al-ad,'between_H_MI_diff':beta,
            'within_H_change':within,'plant_weight_change':weights,
            'equalplant_gamma_H_diff':eqgamma,'equalplant_within_H_diff':eqalpha,
            'equalplant_between_H_MI_diff':eqgamma-eqalpha,
            'equalplant_gamma_hill2_diff':hill2(eL)-hill2(eD),
            'pooled_hill2_diff':hill2(wL@pL)-hill2(wD@pD)}
def loss_gain(D,L):
    # Shapley arithmetic: losses only and gains only between two observed
    # count vectors. If loss-only has no visits, decomposition undefined.
    mn=np.minimum(D,L);mx=np.maximum(D,L)
    if mn.sum()<=0:return None
    d=metrics(D)['hill2'];l=metrics(L)['hill2'];lo=metrics(mn)['hill2'];hi=metrics(mx)['hill2']
    loss=((lo-d)+(l-hi))/2;gain=((hi-d)+(l-lo))/2
    assert abs(loss+gain-(l-d))<1e-10
    return {'loss_component':loss,'gain_component':gain,'observed':l-d}
def summarize(p,minimum,common_diel=False):
    # For conditional composition, count minimum in BOTH arms. Same-plant
    # cross-diel option requires identical plant×block support in day/night.
    eligible=[x for x in p if min(x['NL'],x['ND'])>=minimum]
    if common_diel:
        z=co.defaultdict(set)
        for x in eligible:z[(x['plant'],x['block'])].add(x['phase'])
        eligible=[x for x in eligible if z[(x['plant'],x['block'])]=={'day','night'}]
    per={};detail={}
    for ph in ['day','night']:
        records=[x for x in p if x['phase']==ph];q=[x for x in eligible if x['phase']==ph]
        counts={'all_matched_cells':len(records),'both_zero':sum(x['NL']==x['ND']==0 for x in records),
                'lit_only_positive':sum(x['NL']>0 and x['ND']==0 for x in records),
                'dark_only_positive':sum(x['ND']>0 and x['NL']==0 for x in records),
                'both_positive':sum(min(x['NL'],x['ND'])>0 for x in records),
                'conditional_cells':len(q),'conditional_plants':len({x['plant'] for x in q}),
                'conditional_blocks':len({x['block'] for x in q})}
        bs={};plantrows=[]
        for b in BLOCKS:
            allb=[x for x in records if x['block']==b]
            cb=[x for x in q if x['block']==b]
            row={'n':len(cb),'plants':[x['plant'] for x in cb],'all_cells':len(allb)}
            if allb:
                row['zero_inclusive_visit_diff_per_matched_plant_key']=float(sum(x['NL']-x['ND'] for x in allb)/sum(x['matched_keys'] for x in allb))
                L0=np.sum([x['L'] for x in allb],axis=0);D0=np.sum([x['D'] for x in allb],axis=0)
                if min(L0.sum(),D0.sum())>0:row['pooled_allmatched_hill2_diff']=metrics(L0)['hill2']-metrics(D0)['hill2']
            if cb:
                L=np.array([x['L'] for x in cb]);D=np.array([x['D'] for x in cb])
                row.update(entropy_decomposition(L,D))
                for k in ['H','hill2','top','rich5','rich10','rich20']:
                    z=[(metrics(x['L'])[k],metrics(x['D'])[k]) for x in cb]
                    d=[a-c for a,c in z if a is not None and c is not None]
                    row['within_'+k+'_diff']=float(np.mean(d)) if d else None
                    row['within_'+k+'_n']=len(d)
                row['conditional_visit_diff']=float(np.mean([x['NL']-x['ND'] for x in cb]))
                row['conditional_visit_ratio']=float(L.sum()/D.sum())
                row['pooled_loss_gain']=loss_gain(D.sum(0),L.sum(0))
                lg=[]
                for x in cb:
                    mL=metrics(x['L']);mD=metrics(x['D'])
                    z=loss_gain(x['D'],x['L'])
                    if z:lg.append(z)
                    plantrows.append({'plant':x['plant'],'block':b,'L':x['L'].tolist(),'D':x['D'].tolist(),
                        'visit_diff':x['NL']-x['ND'],'hill2_diff':mL['hill2']-mD['hill2'],
                        'H_diff':mL['H']-mD['H'],'loss_gain':z})
                if lg:
                    row['within_loss_gain_n']=len(lg)
                    for k in ['loss_component','gain_component','observed']:row['within_'+k]=float(np.mean([v[k] for v in lg]))
            bs[b]=row
        fields=['zero_inclusive_visit_diff_per_matched_plant_key','pooled_allmatched_hill2_diff',
                'gamma_H_diff','within_H_weighted_diff','between_H_MI_diff','within_H_change','plant_weight_change',
                'equalplant_gamma_H_diff','equalplant_within_H_diff','equalplant_between_H_MI_diff','equalplant_gamma_hill2_diff',
                'pooled_hill2_diff','within_H_diff','within_hill2_diff','within_top_diff','within_rich5_diff','within_rich10_diff','within_rich20_diff',
                'conditional_visit_diff','within_loss_component','within_gain_component','within_observed']
        effects={k:infer({b:r.get(k) for b,r in bs.items()}) for k in fields}
        pp={'cells_hill2_up_visits_down':sum(x['hill2_diff']>1e-10 and x['visit_diff']<0 for x in plantrows),
            'cells_hill2_down_visits_down':sum(x['hill2_diff']<-1e-10 and x['visit_diff']<0 for x in plantrows),
            'cells_hill2_up':sum(x['hill2_diff']>1e-10 for x in plantrows),
            'cells_visits_down':sum(x['visit_diff']<0 for x in plantrows)}
        per[ph]={'support':counts,'effects':effects,'cell_directions':pp}
        detail[ph]={'blocks':bs,'plant_cells':plantrows}
    joint={}
    for k in ['within_hill2_diff','equalplant_gamma_H_diff','equalplant_within_H_diff','equalplant_between_H_MI_diff','within_rich5_diff','within_rich10_diff','within_rich20_diff','within_loss_component','within_gain_component']:
        va=per['night']['effects'][k]['values'];vb=per['day']['effects'][k]['values']
        joint[k]=infer({b:va[b]-vb[b] for b in va if b in vb})
    return {'phases':per,'night_minus_day':joint,'detail':detail}
def main():
    sources,qa=source()
    results={};full={}
    for sheet,d in sources.items():
        for mode in ['matched_round_sum','unique_keys','loose_block']:
            p,diag=pair_rows(d,mode)
            for n in [1,5,10,20]:
                for common in [False,True]:
                    k=f'{sheet}_{mode}_min{n}_common{int(common)}'
                    a=summarize(p,n,common)
                    full[k]={'qa':diag,**a}
                    results[k]={'qa':diag,'phases':a['phases'],'night_minus_day':a['night_minus_day']}
                    # Log compact complete support and primary effects. Full
                    # detailed cell-level derived results retained in artifact.
                    metrics=['within_hill2_diff','within_H_diff','gamma_H_diff','within_H_change','plant_weight_change','between_H_MI_diff','equalplant_gamma_H_diff','equalplant_within_H_diff','equalplant_between_H_MI_diff','within_rich5_diff','within_rich10_diff','within_rich20_diff','pooled_allmatched_hill2_diff','conditional_visit_diff','within_loss_component','within_gain_component','within_observed']
                    short={'qa':diag,'phases':{ph:{'support':v['support'],'cell_directions':v['cell_directions'],
                        'effects':{j:v['effects'][j] for j in metrics}} for ph,v in a['phases'].items()},
                        'night_minus_day':a['night_minus_day']}
                    # emit primary and key sensitivities with all other results in artifact
                    if n in [1,5,10,20] and (mode!='loose_block' or n in [1,5]) and (not common or mode=='matched_round_sum'):
                        log('WITHIN_'+k,short)
    out={'source_sha256':ORIGINAL_WORKBOOK_SHA,'source_qa':qa,'scope':'Five paired spatial blocks. Conditional on both arms observed and minimum recorded visits, not a population-level effect of ALAN; zero-inclusive counts separate. Equal-plant and visitor-weight entropy decompositions are arithmetic; loss-gain Shapley not causal. Guild bins not species or measured functional pathways. All modes and supports retained, no pooled cross-sheet inference.',
        'results':full}
    (OUT/'results.json').write_text(json.dumps(clean(out),indent=2,allow_nan=False))
    log('WITHIN_DONE',{'specifications':len(full),'source_qa':qa})
if __name__=='__main__':main()
