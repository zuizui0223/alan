#!/usr/bin/env python3
"""Same-experiment trait gradients; shared plot/room covariance preserved.
Original frozen European EIV, no substitution of unresolved names.
All contrasts are exploratory, not independent studies.
"""
from pathlib import Path
import hashlib,json,time,sys
import numpy as np
import pandas as pd
import requests
from scipy.stats import t
ROOT=Path('database/alan_experiments')
URL='https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv'
SHA='ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba'
FILES={
'pen':('plant_sources/species_biomass_source_rows.csv','dafff18b16c52e4078efd4266793ef25532fbc45'),
'surv':('plant_sources/species_survival_reconciliation.csv','fb5a61bb22eeca234fddb31899a45b65ad4b1e97'),
'liz':('grassland_sources/final_plot_materials.csv','c9309dc248febbfa0502561c5038e06d73457f3b'),
'cross':('grassland_sources/plant_taxon_crosswalk.csv','8f259b86bfc50593b320369017b5b720f585c246'),
'xiao':('herbivory_validation_20261129/xiao/pots.csv','8a76b03a9645dca940c10642d37ab5b94887b695'),
'xue':('xue_sources/monoculture_zone_units.csv','8fc7dbdccf92a65ba9e76b2d3d90aebdc836f218')}
def get_eiv():
    for attempt in range(3):
        try:
            r=requests.get(URL,timeout=(15,45));r.raise_for_status()
            b=r.content;assert hashlib.sha256(b).hexdigest()==SHA
            break
        except Exception:
            if attempt==2:raise
            time.sleep(2**attempt)
    from io import BytesIO
    x=pd.read_csv(BytesIO(b),encoding='latin1',index_col=0)
    assert len(x)==8908
    f=pd.to_numeric(x.MOIST,errors='coerce')
    f=f[f.between(1,12)];f.index=f.index.map(lambda v:str(v).strip())
    z={str(k):float(g.iloc[0]) for k,g in f.groupby(level=0) if g.nunique()==1}
    assert len(z)==8032
    return z
def merge_frozen(F):
    p=Path('results/all_species_forest/decline_traits/moisture_evidence.csv.gz')
    b=p.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()=='72ee46c92794d4bb70069b043e0afd3f349c09d4'
    d=pd.read_csv(p,usecols=['species','indicator'])
    assert len(d)==3901
    d=d.dropna().copy();d=d[~d.species.duplicated(False)]
    G=dict(F);conflicts={};extra={}
    for r in d.itertuples():
        if r.species in F and abs(F[r.species]-r.indicator)>1e-8:
            conflicts[r.species]=[F[r.species],float(r.indicator)];G.pop(r.species,None)
        elif r.species not in F:
            G[r.species]=float(r.indicator);extra[r.species]=float(r.indicator)
    return G,{'extra_names':len(extra),'conflicts':conflicts,'extra_experimental_traits':{s:extra[s] for s in extra if s in set(read('pen').species)|set(read('cross').source_species.dropna())|set(read('xiao').species.str.split().str[:2].str.join(' '))|set(read('xue').Species.str.replace('_',' ',regex=False))}}
def read(k):
    p,sha=FILES[k];b=(ROOT/p).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
    return pd.read_csv(ROOT/p)
def traits(names,F):
    return {s:F.get(s) for s in sorted(set(names))}
def finite(v):
    return bool(np.isfinite(v))
def gradient(a,b,F,mode):
    # a/b: independent lit/dark experimental units × same species. Missing not zero.
    assert list(a.columns)==list(b.columns)
    fs=np.array([F[s] for s in a.columns],float);n=len(fs)
    if n<2 or np.ptp(fs)==0 or min(len(a),len(b))<3:return None
    A=a.to_numpy(float);B=b.to_numpy(float)
    assert np.isfinite(A).all() and np.isfinite(B).all() and (A>=0).all() and (B>=0).all()
    ma=A.mean(0);mb=B.mean(0)
    if np.any(mb<=0) or (mode=='log' and np.any(ma<=0)):return None
    w=(fs-fs.mean())/np.sum((fs-fs.mean())**2);rr=ma/mb
    if mode=='log':
        y=np.log(rr);sa=A@(w/ma);sb=B@(w/mb)
    else:
        y=rr-1;sa=A@(w/mb);sb=B@(w*ma/mb**2)
    est=float(w@y);se=float(np.sqrt(np.var(sa,ddof=1)/len(A)+np.var(sb,ddof=1)/len(B)))
    h=float(t.ppf(.975,min(len(A),len(B))-1)*se)
    ci=[est-h,est+h]
    d={'species':list(a.columns),'F':fs.tolist(),'F_range':[float(fs.min()),float(fs.max())],
       'n_species':n,'lit_units':len(A),'dark_units':len(B),'beta':est,'ci':ci,
       'species_rr':dict(zip(a.columns,rr.tolist())), 'delta_method_degenerate':bool(se<=1e-12), 'narrow_F_range':bool(np.ptp(fs)<2)}
    if mode=='log':d.update(rr_per_F=float(np.exp(est)),rr_ci=np.exp(ci).tolist())
    return d
def penryn(F):
    p=read('pen');s=read('surv')
    assert len(p)==665 and p[['mesocosm','species']].duplicated().sum()==0
    w=p.pivot(index=['light','trophic','mesocosm'],columns='species',values='total_g')
    assert len(w)==54
    lookup=traits(w.columns,F);scored=[k for k,v in lookup.items() if v is not None]
    def species_gate(t,l):
        a=w.loc[(l,t)];b=w.loc[('L1',t)]
        assert len(a)==len(b)==6
        ok=[]
        for sp in scored:
            z=s[(s.species==sp)&(s.trophic==t)&s.light.isin(['L1',l])]
            if len(z)==2 and z.status.eq('agrees').all() and a[sp].notna().all() and b[sp].notna().all():ok.append(sp)
        return ok
    contrasts=[(t,l) for t in ['T1','T2','T3'] for l in ['L2','L3']]
    common=sorted(set.intersection(*(set(species_gate(t,l)) for t,l in contrasts)))
    cases={}
    for tt,ll in contrasts:
        a=w.loc[(ll,tt)];b=w.loc[('L1',tt)];sp=species_gate(tt,ll)
        paired=sorted(set(species_gate(tt,'L2'))&set(species_gate(tt,'L3')))
        cases[tt+'_'+ll]={'complete_arm':gradient(a[sp],b[sp],F,'log'),
                         'common_within_trophic':gradient(a[paired],b[paired],F,'log'),
                         'common_all_conditions':gradient(a[common],b[common],F,'log')}
    return {'trait_lookup':lookup,'common_all_conditions':common,'cases':cases}
def lizard(F):
    p=read('liz');c=read('cross')
    assert len(p)==30 and p.Plot.nunique()==30
    c=c[c.taxon_status.eq('species_as_reported')]
    lookup=traits(c.source_species,F)
    p=p.rename(columns=dict(zip(c.material,c.source_species)))
    dark=p[p.Light.eq('CON')];assert len(dark)==6
    names=[k for k,v in lookup.items() if v is not None]
    usable=[k for k in names if dark[k].mean()>0]
    allpos=[k for k in usable if p.groupby('Light')[k].mean().gt(0).all()]
    cases={}
    for ll in ['A','HIW','LIW','LIWT']:
        a=p[p.Light.eq(ll)];assert len(a)==6
        cases[ll]={'ratio_minus_one_gradient':gradient(a[usable],dark[usable],F,'linear'),
          'common_positive_log_gradient':gradient(a[allpos],dark[allpos],F,'log'),
          'zeros_lit':[s for s in usable if a[s].mean()==0]}
    return {'trait_lookup':lookup,'positive_dark_species':usable,'all_positive_arm_species':allpos,
            'zero_dark_species':sorted(set(names)-set(usable)),'cases':cases}
def room_matrix(p,light_col,room_col,species_col,value_col,stratum_cols,F):
    # Equal weight of shared nutrient strata within species. Retain only species-strata
    # with observed values in all six independent room/zone labels.
    a=p.copy();a=a[a[species_col].isin(F)]
    idx=[light_col,room_col,species_col]+stratum_cols
    d=a.groupby(idx,dropna=False)[value_col].mean().reset_index()
    labs=sorted(d[light_col].unique())
    if len(labs)!=2:return {'status':'light_levels'}
    groups={str(k):sorted(p.loc[p[light_col]==k,room_col].unique().tolist()) for k in labs}
    if any(len(v)!=3 for v in groups.values()):return {'status':'room_support','arms':groups}
    d['unit']=d[light_col].astype(str)+'|'+d[room_col].astype(str)
    units=[str(k)+'|'+str(v) for k in labs for v in groups[str(k)]]
    d=d.pivot(index='unit',columns=[species_col]+stratum_cols,values=value_col).reindex(units).dropna(axis=1)
    if stratum_cols:d=d.T.groupby(level=0).mean().T
    # Use explicit ALAN vs control from source labels, never infer by alphabetical order.
    lit=[u for u in units if u.split('|')[0].upper()=='ALAN']
    dark=[u for u in units if u not in lit]
    if len(lit)!=3:return {'status':'light_labels','arms':groups}
    result=gradient(d.loc[lit],d.loc[dark],F,'log')
    return {'status':'estimated' if result else 'insufficient_trait_variation_or_positive_mean','species':list(d.columns),'arms':groups,'gradient':result}
def xiao(F):
    p=read('xiao');assert len(p)==288
    p['sp']=p.species.str.split().str[:2].str.join(' ')
    lookup=traits(p.sp,F);known={s:v for s,v in lookup.items() if v is not None}
    out={}
    for h in sorted(p.Herbivory.unique()):
        out[h]=room_matrix(p[p.Herbivory.eq(h)],'ALAN','Compartment','sp','Total_biomass',['Nutrient'],known)
    return {'trait_lookup':lookup,'cases':out}
def xue(F):
    p=read('xue');p['sp']=p.Species.str.replace('_',' ',regex=False)
    lookup=traits(p.sp,F);known={s:v for s,v in lookup.items() if v is not None}
    return {'trait_lookup':lookup,'cases':room_matrix(p,'Light','Zone','sp','biomass_g',[],known)}
def main():
    F=get_eiv();G,merge=merge_frozen(F)
    result={'trait_source':URL,'trait_sha256':SHA,'n_valid_names':len(F),'source_blobs':FILES,'merge':merge,
       'direct_only':{'penryn':penryn(F),'lizard':lizard(F),'xiao':xiao(F),'xue':xue(F)},
       'union':{'penryn':penryn(G),'lizard':lizard(G),'xiao':xiao(G),'xue':xue(G)}}
    out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('TRAIT_UNION='+json.dumps(merge,separators=(',',':'),allow_nan=False),flush=True)
    for mode in ['direct_only','union']:
        for k in ['penryn','lizard','xiao','xue']:print('EXPERIMENT_'+mode.upper()+'_'+k.upper()+'='+json.dumps(result[mode][k],separators=(',',':'),allow_nan=False),flush=True)
if __name__=='__main__':main()
