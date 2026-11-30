#!/usr/bin/env python3
"""Group-level linkage only: seed archive has no verified site or individual key.
Compare all species and year/MFC strata, no outcome-selected plant subset.
Casefolded source code match is provisional, not full scientific name verification.
No ALAN intervention; no site-level inference for seed outcomes."""
import sys,json,io,zipfile,collections
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
# acquisition module is a script; get() checks every original SHA.
from tibetan_network_seed_source_replay import get
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def ratio(a,b):return float(a/b) if b>0 else None
def main():
    s=pd.read_csv(io.BytesIO(get('seed')));b=pd.read_csv(io.BytesIO(get('bees')))
    assert len(s)==11749 and len(b)==48
    assert s[['year','species','seed','fruitset','mfc','distance']].notna().all().all()
    assert s.seed.ge(0).all() and s.fruitset.isin([0,1]).all() and s.seed.eq(0).eq(s.fruitset.eq(0)).all()
    assert b.codes.is_unique
    s['sp']=s.species.astype(str).str.strip().str.casefold()
    assert s.sp.nunique()==s.species.nunique()==21
    meta=b.set_index('codes')
    nets={}
    with zipfile.ZipFile(io.BytesIO(get('network'))) as z:
        for n in z.namelist():
            if not n.lower().endswith('.txt'):continue
            m=pd.read_csv(io.BytesIO(z.read(n)),sep=None,engine='python',index_col=0).apply(pd.to_numeric,errors='raise')
            m.index=m.index.astype(str).str.strip().str.casefold()
            assert m.index.is_unique and m.columns.is_unique and m.notna().all().all() and m.ge(0).all().all()
            nets[Path(n).stem]=m
    assert len(nets)==48 and set(nets)==set(meta.index)
    sums=pd.DataFrame({k:m.sum(axis=0) for k,m in nets.items()}).T.fillna(0).reindex(meta.index)
    expected=meta.hbeevisits.to_numpy(float)
    # Identify candidate honey-bee column by ALL-SITE original aggregate equality,
    # not prefix. Even a unique matching vector is numerical reconstruction only.
    errors={}
    for c in sums:
        diff=sums[c].to_numpy()-expected
        errors[c]={'exact_sites':int(np.isclose(diff,0,atol=1e-9,rtol=0).sum()),'mae':float(abs(diff).mean()),'max_abs_error':float(abs(diff).max())}
    ranked=sorted(errors,key=lambda k:(-errors[k]['exact_sites'],errors[k]['mae'],k))
    exact=[k for k in ranked if errors[k]['exact_sites']==48]
    honey=exact[0] if len(exact)==1 else None
    # If totals differ, primary comparisons use source network totals, not
    # replacement by site metadata. A separate exact-total support sensitivity.
    totals=sums.sum(axis=1);disc=totals-meta.totalvisits
    siteqa={'total_network':float(totals.sum()),'total_metadata':float(meta.totalvisits.sum()),'exact_total_sites':int(disc.eq(0).sum()),'nonzero_differences':{str(k):float(v) for k,v in disc[disc.ne(0)].items()},'honey_column_unique_exact':honey,'honey_ranked_candidates':{k:errors[k] for k in ranked[:5]},'plants_network':len(set().union(*(set(m.index) for m in nets.values())))}
    matched=set(s.sp)&set().union(*(set(m.index) for m in nets.values()))
    data=[]
    for site,m in nets.items():
        row=meta.loc[site]
        for sp,x in m.iterrows():
            if sp not in matched:continue
            t=float(x.sum())
            data.append(dict(site=site,year=int(row.year),mfc=str(row.mfc),distance=str(row.distance),apiary=str(row.apiary),sp=sp,total=t,
                honey=float(x[honey]) if honey and honey in x.index else (0. if honey else None),
                nonhoney=t-float(x.get(honey,0.)) if honey else None,
                total_match=bool(disc.loc[site]==0)))
    v=pd.DataFrame(data)
    # Every record in seed table is an observed flower outcome (including
    # unsuccessful zero seed rows); cannot infer independent plant replicate n.
    se=s.groupby(['sp','year','mfc','distance']).agg(n=('seed','size'),fruit=('fruitset','mean'),seed=('seed','mean'),successful=('fruitset','sum')).reset_index()
    se['conditional_seed']=se.seed/se.fruit.where(se.fruit>0)
    assert np.max(abs(se.seed-se.fruit*se.conditional_seed))<1e-10
    def build(strict):
        q=v[v.total_match] if strict else v
        records=[]
        for k,g in se.groupby(['sp','year','mfc']):
            if set(g.distance)!=set(['Close','Far']):continue
            a=g.set_index('distance').loc['Close'];d=g.set_index('distance').loc['Far']
            o=dict(sp=k[0],year=int(k[1]),mfc=k[2],n_flower=[int(a.n),int(d.n)],fruit_rr=ratio(a.fruit,d.fruit),seed_rr=ratio(a.seed,d.seed),conditional_seed_rr=ratio(a.conditional_seed,d.conditional_seed))
            if all(o[x] is not None and np.isfinite(o[x]) for x in ['fruit_rr','seed_rr','conditional_seed_rr']):
                assert abs(o['seed_rr']-o['fruit_rr']*o['conditional_seed_rr'])<1e-10
            x=q[(q.sp==k[0])&(q.year==k[1])&(q.mfc==k[2])]
            o['visit_sites']=[int(x.distance.eq(l).sum()) for l in ['Close','Far']]
            o['visit_apis_supported']=bool(honey)
            o['visit_match']=min(o['visit_sites'])>=2
            if o['visit_match']:
                va=x[x.distance.eq('Close')];vd=x[x.distance.eq('Far')]
                o['total_visit_rr']=ratio(va.total.mean(),vd.total.mean())
                o['apiary_counts']=[int(va.apiary.nunique()),int(vd.apiary.nunique())]
                if honey:
                    o['honey_share_change']=float((va.honey/va.total.where(va.total>0)).mean()-(vd.honey/vd.total.where(vd.total>0)).mean())
                    o['honey_visit_rr']=ratio(va.honey.mean(),vd.honey.mean())
                    o['nonhoney_visit_rr']=ratio(va.nonhoney.mean(),vd.nonhoney.mean())
                    o['honey_diff']=float(va.honey.mean()-vd.honey.mean())
                    o['nonhoney_diff']=float(va.nonhoney.mean()-vd.nonhoney.mean())
            records.append(o)
        # Aggregate the matched strata at species level, equal log weights.
        # No p-value for seed contrasts: seed grassland and plants unknown.
        items=[]
        for sp,g in pd.DataFrame(records).groupby('sp'):
            r={'sp':sp,'seed_strata':len(g),'visit_strata':int(g.visit_match.sum())}
            for k in ['seed_rr','fruit_rr','conditional_seed_rr']:
                z=g[k].to_numpy(float)
                r[k]=float(np.exp(np.log(z).mean())) if np.isfinite(z).all() and (z>0).all() else None
            z=g[g.visit_match]
            if len(z):
                fields=['seed_rr','fruit_rr','conditional_seed_rr','total_visit_rr']+(['honey_visit_rr','nonhoney_visit_rr'] if honey else [])
                for k in fields:
                    a=z[k].to_numpy(float);r['joint_'+k]=float(np.exp(np.log(a).mean())) if np.isfinite(a).all() and (a>0).all() else None
                if honey:
                    r['joint_honey_share_change']=float(z.honey_share_change.mean())
                    r['joint_honey_diff']=float(z.honey_diff.mean())
                    r['joint_nonhoney_diff']=float(z.nonhoney_diff.mean())
            items.append(r)
        valid=[r for r in items if r.get('joint_seed_rr') is not None and r.get('joint_total_visit_rr') is not None]
        # Descriptive cross-species rank correlation and sign counts; no
        # independence of species, no sampling interval.
        sm={'seed_pairs':len(records),'seed_species':len(items),'joint_species':len(valid),'joint_strata':sum(r['visit_strata'] for r in items),
            'seed_increase':sum(r['seed_rr'] is not None and r['seed_rr']>1 for r in items),'seed_decrease':sum(r['seed_rr'] is not None and r['seed_rr']<1 for r in items)}
        if valid:
            sm.update(total_visit_increase=sum(r['joint_total_visit_rr']>1 for r in valid),
                seed_increase_joint=sum(r['joint_seed_rr']>1 for r in valid),opposite_sign=sum((r['joint_total_visit_rr']-1)*(r['joint_seed_rr']-1)<0 for r in valid),
                more_visits_fewer_seeds=sum(r['joint_total_visit_rr']>1 and r['joint_seed_rr']<1 for r in valid),
                visit_seed_rank_correlation=float(spearmanr([r['joint_total_visit_rr'] for r in valid],[r['joint_seed_rr'] for r in valid]).statistic) if len(valid)>2 else None)
            if honey:
                sm['honey_gain_native_loss']=sum(r['joint_honey_diff']>0 and r['joint_nonhoney_diff']<0 for r in valid)
                sm['seed_decrease_in_honey_gain_native_loss']=sum(r['joint_honey_diff']>0 and r['joint_nonhoney_diff']<0 and r['joint_seed_rr']<1 for r in valid)
        return {'summary':sm,'strata':records,'species':items}
    out={'site_qa':siteqa,'casefold_matched_codes':sorted(matched),'unmatched_seed_codes':sorted(set(s.sp)-matched),'all_network_sites':build(False),'exact_site_total_sensitivity':build(True),
         'scope':'Distinct plant-code x year x MFC strata, near/far contrast, seed flower-weighted not verified plant/site-weighted. Visit mean among listed plant-network rows (>=2 sites per arm); unknown plant presence not zero-imputed. Exact site code join only for network and bee metadata, no direct seed-site link. Casefold code matches not taxonomically confirmed. Observational non-ALAN context; no causal or independent-species inference.'}
    def clean(x):
        if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
        if isinstance(x,list):return [clean(v) for v in x]
        if isinstance(x,np.generic):return clean(x.item())
        if isinstance(x,float) and not np.isfinite(x):return None
        return x
    out=clean(out)
    for k in ['site_qa','casefold_matched_codes','unmatched_seed_codes','all_network_sites','exact_site_total_sensitivity']:
        print('TIBET_STAGE_'+k.upper()+'='+json.dumps(out[k],separators=(',',':'),allow_nan=False),flush=True)
    (OUT/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
