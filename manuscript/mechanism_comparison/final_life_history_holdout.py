"""Final, one-shot life-history holdout (locked 2026-12-04).

Run locally with original annual.duckdb, original Pladias cache, audited FloraVeg
Life_span.xlsx, and the repository with the source commits available.
No alternative windows, labels, thresholds, or fits. No future candidate labels.
Outputs local candidate ledger and one primary aggregate result plus appendix text.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from io import BytesIO
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from scipy.stats import t
from wet_life_history_lag import lifespan_table, external_group

OUT=Path(__file__).resolve().parent
VERSION="final_life_history_holdout_20261204_v1"
SOURCES={
    "panel":("0b7eac0fefc1eb37af9a993b8426061a194b9df6",
             "manuscript/mechanism_comparison/unselected_annual_panel.csv.gz",
             "18254eb9c334de78c760bdbae46d61a222374863"),
    "light":("0b7eac0fefc1eb37af9a993b8426061a194b9df6",
             "manuscript/mechanism_comparison/complete_light_history.csv.gz",
             "19b52d1b0c0fb3e912e89f5123daf28237b719fa"),
    "wet":("23f35623462287c686cfb878bffab94318a5696a",
           "results/all_species_forest/wet_reproduction/species.csv",
           "c603e16c96f5ee90d06df05205836dba9d206198")}
CTRL=["recent","log_visits","spring","summer","autumn","air","prate",
      "past_air","past_prate","log_age"]

def source(key,cols=None):
    rev,path,sha=SOURCES[key]
    obj=rev+":"+path
    assert subprocess.check_output(["git","rev-parse",obj],cwd=OUT).decode().strip()==sha
    return pd.read_csv(BytesIO(subprocess.check_output(["git","show",obj],cwd=OUT)),
        compression="gzip" if path.endswith(".gz") else None,usecols=cols,
        dtype={"sp":str} if key=="wet" else None)

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(4<<20),b""):h.update(b)
    return h.hexdigest()

def traits(accounts,floraveg):
    w=source("wet",["sp","species","accepted","account_name","status","indicator"])
    assert len(w)==363 and w.sp.is_unique
    w=w[w.indicator.gt(7)&w.accepted.notna()&w.accepted.ne("")&
        ~w.accepted.duplicated(keep=False)].copy()
    # A missing original cache file is an input error, not biological lack
    # of support. The pinned 363-row registry has 270 verified accounts
    # after the locked unique-accepted-name filter (272 before it).
    expected=w.loc[w.status.eq("verified"),"sp"].tolist()
    assert len(expected)==270
    missing=[sp for sp in expected if not (accounts/(sp+".json")).is_file()]
    if missing:
        raise FileNotFoundError(f"Original trait cache incomplete: {len(missing)} of "
                                f"{len(expected)} required verified accounts missing; no empirical run")
    spans=lifespan_table(floraveg)
    rows=[];cache=[]
    for r in w.to_dict("records"):
        path=accounts/(r["sp"]+".json")
        if r["status"]!="verified":continue
        raw=json.loads(path.read_text(encoding="utf-8"))
        cache.append((r["sp"],sha(path)))
        life=external_group(r,raw,spans,annual_exact=False)
        if life in {"short","polyherb"}:rows.append(dict(sp=r["sp"],life=life))
    tr=pd.DataFrame(rows,columns=["sp","life"])
    assert tr.sp.is_unique
    return tr,dict(eligible_trait_species=len(tr),life_counts=tr.life.value_counts().to_dict(),
       cache_count=len(cache),cache_manifest_sha256=hashlib.sha256(json.dumps(sorted(cache)).encode()).hexdigest(),
       floraveg_sha256=sha(floraveg))

def survey_metadata():
    cols=["site","unit_id","block","y","visits","dn","spring","summer","autumn","air","prate"]
    p=source("panel",cols)
    assert len(p)==11110 and p.site.nunique()==1443
    assert not p.duplicated(["site","y"]).any() and p.visits.gt(0).all()
    assert p.groupby("site").unit_id.nunique().eq(1).all()
    assert p.groupby("site").block.nunique().eq(1).all()
    h=source("light").sort_values(["unit_id","y"])
    assert len(h)==46112 and not h.duplicated(["unit_id","y"]).any()
    assert h.groupby("unit_id").y.apply(lambda x:list(x)==list(range(1992,2024))).all()
    g=h.groupby("unit_id")
    for k,dest in [("dn","dose"),("air","past_air"),("prate","past_prate")]:
        h[dest]=g[k].transform(lambda x:x.shift().rolling(5,min_periods=5).mean())
    h.dose/=10
    h["recent"]=g.dn.shift()/10
    p=p.merge(h[["unit_id","y","dn","dose","recent","past_air","past_prate"]].rename(
        columns={"dn":"history_dn"}),on=["unit_id","y"],validate="m:1")
    assert p.dn.eq(p.history_dn).all()
    early=p[p.y.between(1999,2013)].copy()
    starts=early.groupby("site").y.min()
    p["start"]=p.site.map(starts)
    p=p[p.start.notna()].copy()
    p["log_visits"]=np.log(p.visits)
    p["log_age"]=np.log1p(p.y-p.start)
    # Five completed exposure years begin strictly after initial roster.
    p["prospective"]=p.y-p.start>5
    return p

def validate_surveys(db,p):
    db.register("holdout_survey_check",p[["site","y","visits","dn"]])
    z=db.sql("""select p.site,p.y,p.visits as expected_visits,p.dn as expected_dn,
                   s.visits,s.dn from holdout_survey_check p
               left join year_surveys s using(site,y)""").df()
    assert len(z)==len(p) and z.visits.notna().all() and z.dn.notna().all()
    np.testing.assert_allclose(z.visits,z.expected_visits)
    np.testing.assert_allclose(z.dn,z.expected_dn)

def initial_roster(db,p,tr):
    starts=p[p.y.eq(p.start)&p.y.le(2013)][["site","y"]]
    assert starts.site.is_unique
    db.register("holdout_initial",starts)
    db.register("holdout_traits",tr)
    r=db.sql("""select distinct h.site,h.sp,t.life from year_hits h
       join holdout_initial i using(site,y) join holdout_traits t using(sp)
       where h.hits>0""").df()
    assert not r.duplicated(["site","sp"]).any()
    return r

def extract_grid(db,surveys,roster):
    db.register("holdout_surveys",surveys[["site","y"]])
    db.register("holdout_roster",roster[["site","sp"]])
    h=db.sql("""select h.site,h.sp,h.y,sum(h.hits) as hits from year_hits h
       join holdout_roster using(site,sp) join holdout_surveys using(site,y)
       group by h.site,h.sp,h.y""").df()
    d=surveys.merge(roster,on="site",how="inner",validate="m:m").merge(
        h,on=["site","sp","y"],how="left",validate="1:1")
    d["hits"]=d.hits.fillna(0)
    assert d.hits.between(0,d.visits).all()
    d["rate"]=100*d.hits/d.visits
    assert np.isfinite(d[["rate","dose"]+CTRL].to_numpy()).all()
    return d

def early_scores(d):
    """Negative preperiod slope is a sign screen, not the original RF candidate definition."""
    rows=[]
    for sp,f in d.groupby("sp",sort=True):
        f=f[f.groupby("site").dose.transform("nunique").ge(2)].copy()
        row=dict(sp=sp,life=d.loc[d.sp.eq(sp),"life"].iloc[0],rows=len(f),
                 sites=f.site.nunique(),blocks=f.block.nunique(),years=f.y.nunique(),
                 status="insufficient_early_support",beta=None,selected=False)
        if row["sites"]>=10 and row["blocks"]>=5 and row["years"]>=3:
            z=pd.concat([f[CTRL],pd.get_dummies(f.y,prefix="year",dtype=float)],axis=1)
            a=pd.concat([f[["dose","rate"]],z],axis=1)
            a=(a-a.groupby(f.site).transform("mean")).to_numpy(float)
            x,y,Z=a[:,0],a[:,1],a[:,2:]
            # Scale columns for numerical stability only; coefficients are unchanged.
            norms=np.linalg.norm(Z,axis=0)
            Z=Z[:,norms>1e-12]/norms[norms>1e-12]
            co,_,rank,_=np.linalg.lstsq(Z,np.column_stack([x,y]),rcond=1e-10)
            r=np.column_stack([x,y])-Z@co
            ss=r[:,0]@r[:,0]
            if ss>1e-10 and len(f)-row["sites"]-rank-1>0:
                beta=float(r[:,0]@r[:,1]/ss)
                row.update(status="estimated",beta=beta,selected=bool(beta<0))
            else:row["status"]="insufficient_early_identification"
        rows.append(row)
    return pd.DataFrame(rows, columns=["sp","life","rows","sites","blocks","years",
                                      "status","beta","selected"])

def prune_late(d):
    d=d.copy()
    d["sp_site"]=d.groupby(["sp","site"],sort=False).ngroup()
    d["sp_year"]=d.groupby(["sp","y"],sort=False).ngroup()
    d["site_year"]=d.groupby(["site","y"],sort=False).ngroup()
    # Based only on baseline roster, survey availability and exposure; no late response selection.
    while len(d):
        keep=(d.groupby("sp_site").dose.transform("nunique").ge(2)&
              d.groupby("sp_year").site.transform("nunique").ge(2)&
              d.groupby("site_year").life.transform("nunique").eq(2))
        if keep.all():break
        d=d[keep].copy()
    return d.reset_index(drop=True)

def absorb(a,w,codes,tol=1e-10):
    """Weighted cyclic projections onto the complement of three FE spaces."""
    a=np.array(a,dtype=float,copy=True)
    base=np.maximum(np.linalg.norm(np.sqrt(w)[:,None]*a,axis=0),1.)
    indices=[pd.factorize(z,sort=False)[0] for z in codes]
    denom=[np.bincount(z,weights=w) for z in indices]
    for step in range(10000):
        for z,n in zip(indices,denom):
            for j in range(a.shape[1]):
                m=np.bincount(z,weights=w*a[:,j],minlength=len(n))/n
                a[:,j]-=m[z]
        # Check all projections, rather than only the last FE.
        error=0.
        for z,n in zip(indices,denom):
            for j in range(a.shape[1]):
                m=np.bincount(z,weights=w*a[:,j],minlength=len(n))/n
                error=max(error,np.linalg.norm(np.sqrt(n)*m)/base[j])
        if error<tol:return a,step+1
    raise RuntimeError("weighted FE absorption did not converge")

def late_primary(d):
    d=prune_late(d)
    count=d.groupby("life").sp.nunique().to_dict()
    result=dict(rows=len(d),sites=d.site.nunique(),coordinates=d.unit_id.nunique(),
                blocks=d.block.nunique(),species_by_life={k:int(count.get(k,0)) for k in ["short","polyherb"]})
    if min(result["species_by_life"].values())<10 or result["sites"]<20 or result["blocks"]<10:
        return dict(result,status="insufficient_support",decision="inconclusive")
    # Total weight one per species; site-year effects hold common local conditions fixed.
    w=1/d.groupby("sp").sp.transform("size").to_numpy(float)
    short=d.life.eq("short").to_numpy(float)
    target=short*d.dose.to_numpy()
    nuisance=short[:,None]*d[CTRL].to_numpy(float)
    a=np.column_stack([d.rate.to_numpy(),target,nuisance])
    ar,it=absorb(a,w,[d.sp_site,d.site_year,d.sp_year])
    y,x,Z=ar[:,0],ar[:,1],ar[:,2:]
    sw=np.sqrt(w);norm=np.linalg.norm(sw[:,None]*Z,axis=0)
    Z=Z[:,norm>1e-12]/norm[norm>1e-12]
    rhs=np.column_stack([y,x])
    coef=np.linalg.lstsq(sw[:,None]*Z,sw[:,None]*rhs,rcond=1e-10)[0]
    y,x=(rhs-Z@coef).T
    ss=np.sum(w*x*x)
    if not np.isfinite(ss) or ss<=1e-10:
        return dict(result,status="insufficient_identification",decision="inconclusive",absorption_iterations=it)
    leverage=w*x*x/ss
    def effective(keys):
        q=pd.Series(leverage).groupby(keys).sum().to_numpy()
        return float(1/(q@q))
    eb=effective(d.block);es=effective(d.sp)
    result.update(effective_blocks=eb,effective_species=es,absorption_iterations=it)
    if eb<10 or es<10:
        return dict(result,status="insufficient_effective_support",decision="inconclusive")
    beta=float(np.sum(w*x*y)/ss)
    residual=y-beta*x
    assert abs(np.sum(w*x*residual))<1e-7*(1+np.sqrt(ss*np.sum(w*residual**2)))
    score=w*x*residual/ss
    def component(keys):
        q=pd.Series(score).groupby(keys).sum().to_numpy()
        G=len(q)
        return G/(G-1)*float(q@q)
    # Two-way cluster variance, preserving both spatial and taxon dependence.
    # Cluster-count correction only; no guessed residual df for three-way FE.
    variance=component(d.block)+component(d.sp)-component([d.block,d.sp])
    if not np.isfinite(variance) or variance<=0:
        return dict(result,status="unidentified_cluster_variance",decision="inconclusive")
    se=float(np.sqrt(variance))
    df=min(d.block.nunique(),d.sp.nunique())-1
    h=float(t.ppf(.975,df)*se)
    low,high=beta-h,beta+h
    decision="supports_predicted_negative" if high<0 else "opposite_direction" if low>0 else "not_resolved"
    return dict(result,status="estimated",estimate=beta,se=se,low=low,high=high,df=int(df),decision=decision)

def write_result(out,r):
    (out/"result.json").write_text(json.dumps(r,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    v=r["primary"]
    msg=("Pre-period (1999–2013) negative light-response screening defined the taxa; "
         "the only life-history test used records in 2019–2023 with non-overlapping five-year prior light windows. "
         "The response was re-recording percentage conditional on a botanical survey, not abundance or mortality. "
         "The historical wet-trait registry and survey-coordinate frame were inherited, so this was a "
         "retrospective temporal split, not an untouched external dataset. ")
    if v["status"]=="estimated":
        msg+=(f"The short-lived versus polycarpic perennial contrast per 10 DN of prior mean light was "
              f"{v['estimate']:.3f} pp (95% two-way clustered interval {v['low']:.3f}, {v['high']:.3f}); "
              f"{v['sites']} survey series, {v['blocks']} spatial blocks, "
              f"{v['species_by_life']['short']} short-lived and {v['species_by_life']['polyherb']} perennial taxa. "
              f"Decision: {v['decision']}. ")
    elif v["status"]=="insufficient_early_selected_species":
        n=r["early_selected_by_life"]
        msg+=(f"The early selection yielded {n.get('short',0)} short-lived and "
              f"{n.get('polyherb',0)} perennial taxa, so the locked minimum of ten taxa "
              "per group could not be met. Late species outcomes were not accessed. "
              "No coefficient is reported. ")
    else:
        msg+=(f"The locked support/identification gate was not met ({v['status']}); "
              f"{v['sites']} survey series and {v['blocks']} spatial blocks remained, "
              f"with {v['species_by_life']['short']} short-lived and "
              f"{v['species_by_life']['polyherb']} perennial taxa. No confirmatory coefficient is reported. ")
    msg+="No alternative specification was substituted. The primary species-moisture composition result is unchanged."
    (out/"supplement_result.md").write_text(msg+"\n",encoding="utf-8")

def run(args):
    import duckdb
    if not args.db.is_file() or not args.accounts.is_dir() or not args.floraveg.is_file():
        raise FileNotFoundError("Original DB and both audited trait sources required")
    tr,coverage=traits(args.accounts,args.floraveg)
    p=survey_metadata()
    early=p[p.y.between(1999,2013)].copy()
    args.out.mkdir(parents=True,exist_ok=False)
    design=dict(version=VERSION,sources=SOURCES,early=[1999,2013],late=[2019,2023],
         minimum_early_sites=10,minimum_early_blocks=5,minimum_early_years=3,
         minimum_late_species_per_life=10,minimum_late_sites=20,minimum_late_blocks=10,
         minimum_effective_blocks=10,minimum_effective_species=10,trait_coverage=coverage,
         db_sha256=sha(args.db),script_sha256=sha(__file__))
    (args.out/"design.json").write_text(json.dumps(design,indent=2)+"\n")
    with duckdb.connect(str(args.db),read_only=True) as db:
        validate_surveys(db,early)
        roster=initial_roster(db,early,tr)
        d=extract_grid(db,early[early.prospective],roster)
        scores=early_scores(d)
        # Local-only ledger; do not commit species-level licensed trait data.
        ledger=args.out/"early_candidates_local.csv"
        scores.to_csv(ledger,index=False)
        chosen=scores.loc[scores.selected.astype(bool),["sp"]]
        summary=dict(early_estimated=int(scores.status.eq("estimated").sum()),
                     early_selected=int(scores.selected.sum()),
                     early_selected_by_life=scores.loc[scores.selected.astype(bool),"life"].value_counts().to_dict(),
                     candidate_ledger_sha256=sha(ledger))
        # If the pre-period roster is empty or cannot possibly supply ten taxa
        # of each group, the already locked late support rule cannot be met.
        # This writes an auditable stop instead of an exception or alternative fit.
        eligible=summary["early_selected_by_life"]
        if min(eligible.get("short",0),eligible.get("polyherb",0))<10:
            result=dict(rows=0,sites=0,coordinates=0,blocks=0,
                species_by_life={"short":0,"polyherb":0},
                status="insufficient_early_selected_species",
                decision="inconclusive",
                late_outcomes_read=False)
            write_result(args.out,dict(version=VERSION,**summary,primary=result))
            print((args.out/"supplement_result.md").read_text())
            return
        # Late outcome access begins here, after the immutable local candidate ledger.
        late=p[p.y.between(2019,2023)&p.prospective].copy()
        assert late.y.sub(5).ge(2014).all()
        validate_surveys(db,late)
        r=roster.merge(chosen,on="sp",validate="m:1")
        late_grid=extract_grid(db,late,r)
        result=late_primary(late_grid)
    write_result(args.out,dict(version=VERSION,**summary,primary=result))
    print((args.out/"supplement_result.md").read_text())

def self_test():
    # Pure mathematical fixture, no actual outcomes, no alternative scientific fits.
    q=np.arange(12.)
    codes=[np.repeat(np.arange(3),4),np.tile(np.arange(4),3)]
    w=np.arange(1,13.)
    a=np.column_stack([q,q*q,np.ones(12)])
    r,_=absorb(a,w,codes)
    for z in codes:
        for j in range(r.shape[1]):
            assert np.max(np.abs(np.bincount(z,weights=w*r[:,j])))<1e-6
    assert np.allclose(r[:,2],0,atol=1e-9)
    print("Weighted FE mathematical fixture passed; no empirical analysis.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--db",type=Path)
    p.add_argument("--accounts",type=Path)
    p.add_argument("--floraveg",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif None in [a.db,a.accounts,a.floraveg,a.out]:p.error("provide --db --accounts --floraveg --out")
    else:run(a)
