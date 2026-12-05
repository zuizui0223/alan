"""Seed-bank persistence x moisture x past ALAN on fixed initial plant rosters.

Input is an independently audited, source-specific standardized CSV:
taxon,study_id,record_id,persistence
persistence in transient,short_persistent,long_persistent,persistent,unknown.
Do not mix overlapping database compilations or infer persistence from seed mass.
Use source-native study and record identifiers, not generated pseudo-replicates.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
from wet_life_history_lag import extract, contrast_panel, lag_history

def seed_scores(raw):
    required=["taxon","study_id","record_id","persistence"]
    if not set(required)<=set(raw):raise ValueError("standardized schema required")
    raw=raw[required].copy()
    if raw.isna().any().any() or (raw.astype(str).apply(lambda s:s.str.strip()).eq("")).any().any():
        raise ValueError("missing source identity or classification")
    if raw.duplicated(["taxon","study_id","record_id"]).any():
        raise ValueError("duplicate source record")
    mapping={"transient":0.,"short_persistent":1.,"long_persistent":1.,"persistent":1.,"unknown":np.nan}
    if not set(raw.persistence)<=set(mapping):raise ValueError("review source labels first")
    raw["persistent"]=raw.persistence.map(mapping)
    # Each source study contributes equally within a species.
    studies=raw.dropna(subset=["persistent"]).groupby(["taxon","study_id"]).persistent.mean()
    return studies.groupby("taxon").agg(score="mean",studies="size")

def annotate(moist, wet, scores, minimum_studies):
    m=moist[["sp","species","indicator"]].dropna().copy()
    assert m.sp.is_unique
    m=m.merge(wet[["sp","accepted","account_name"]],on="sp",how="left",validate="1:1")
    # Refuse names that identify multiple taxa in the frozen roster.
    aliases=m.melt(id_vars="sp",value_vars=["species","accepted","account_name"],value_name="name")
    aliases=aliases.dropna(subset=["name"])
    aliases=aliases[aliases.name.ne("")]
    counts=aliases.groupby("name").sp.nunique()
    aliases=aliases[aliases.name.isin(counts[counts.eq(1)].index)]
    m=m.merge(aliases[["sp","name"]].drop_duplicates().merge(scores.reset_index(),left_on="name",right_on="taxon",how="inner"),
              on="sp",how="inner")
    # Multiple aliases with source entries may overlap; do not pick or pool automatically.
    m=m[~m.sp.duplicated(keep=False)].copy()
    m=m[m.studies.ge(minimum_studies)]
    m["bank"]=np.select([m.score.le(.25),m.score.ge(.75)],["transient","persistent"],default="mixed")
    m["wet"]=m.indicator.gt(7)
    m["life"]=np.where(m.wet,"wet_","other_")+m.bank
    m["seed"]=None;m["vector"]=None
    return m

def run(args):
    from compare import OUT, table
    from cumulative_exposure import data, fit, CONTROLS
    raw=pd.read_csv(args.traits,dtype=str,keep_default_na=False)
    scores=seed_scores(raw)
    moist=table("decline_traits/moisture_evidence.csv.gz")
    wet=table("wet_reproduction/species.csv")
    panel=pd.read_csv(OUT/"unselected_annual_panel.csv.gz")
    _,frames=data()
    lags=lag_history(OUT/"complete_light_history.csv.gz")
    results=[];support=[];coverage=[]
    for min_studies in (2,1):
        t=annotate(moist,wet,scores,min_studies)
        coverage.extend(dict(min_studies=min_studies,group=k,species=len(g)) for k,g in t.groupby("life"))
        roster,hits=extract(args.db,panel,t)
        is_group=lambda k:roster.life.eq(k)
        contrasts={
            "wet_transient_minus_persistent":[("wt",is_group("wet_transient"),1),("wp",is_group("wet_persistent"),-1)],
            "other_transient_minus_persistent":[("ot",is_group("other_transient"),1),("op",is_group("other_persistent"),-1)],
            "wet_minus_other_bank_difference":[("wt",is_group("wet_transient"),1),("wp",is_group("wet_persistent"),-1),
                 ("ot",is_group("other_transient"),-1),("op",is_group("other_persistent"),1)]
        }
        for minimum in (2,1):
            for name,groups in contrasts.items():
                gap,s=contrast_panel(panel,roster,hits,groups,minimum)
                support.extend(dict(min_studies=min_studies,contrast=name,**r) for r in s)
                for n in (5,10):
                    f=frames[n].loc[frames[n].prospective].merge(gap,on=["site","y"],validate="1:1")
                    f["outcome"]=f.life_gap
                    models=[("mean_given_recent","dose",CONTROLS+["recent"],f)]
                    if n==10:
                        g=f.merge(lags,on=["unit_id","y"],validate="m:1")
                        bins=["lag1_2","lag3_5","lag6_10"]
                        g=g.groupby("site").filter(lambda z:all(z[c].nunique()>1 for c in bins))
                        models.extend(("disjoint_lag",x,CONTROLS+[z for z in bins if z!=x],g) for x in bins)
                    for model,x,controls,g in models:
                        eligible=g.groupby("site").filter(lambda z:z[x].nunique()>1)
                        sites=set(eligible.site)
                        nsp=min(roster.loc[mask&roster.site.isin(sites),"sp"].nunique() for _,mask,_ in groups)
                        result=fit(g.copy(),x,controls,False)
                        assert result.get("sites",0)==len(sites)
                        passed=(result.get("status")=="estimated" and result.get("sites",0)>=20 and result.get("blocks",0)>=10
                                and result.get("effective_blocks",0)>=10 and nsp>=10)
                        primary=(min_studies==2 and minimum==2 and name=="wet_transient_minus_persistent" and n==5 and model=="mean_given_recent")
                        results.append(dict(min_studies=min_studies,minimum=minimum,contrast=name,window=n,model=model,target=x,
                            fitted_species_min=nsp,primary=primary,support_gate=passed,**result))
    args.out.mkdir(parents=True,exist_ok=True)
    for name,rows in [("coverage",coverage),("support",support),("estimates",results)]:
        pd.DataFrame(rows).to_csv(args.out/(name+".csv"),index=False)
    (args.out/"source.json").write_text(json.dumps(dict(standardized_input_sha256=hashlib.sha256(args.traits.read_bytes()).hexdigest(),
           source=args.source, classification="source-study weighted score; <=.25 vs >=.75"),indent=2)+"\n")

def self_test():
    raw=pd.DataFrame(dict(taxon=["A","A","A","B"],study_id=["x","x","y","z"],record_id=["1","2","1","1"],
                          persistence=["persistent","persistent","transient","unknown"]))
    s=seed_scores(raw)
    assert s.loc["A","score"]==.5 and s.loc["A","studies"]==2 and "B" not in s.index
    m=pd.DataFrame(dict(sp=["a","b"],species=["A","B"],indicator=[8.,5.]))
    w=pd.DataFrame(dict(sp=["a"],accepted=["A"],account_name=["A"]))
    assert annotate(m,w,s,2).life.tolist()==["wet_mixed"]
    print("seedbank classification fixture passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--db",type=Path);p.add_argument("--traits",type=Path)
    p.add_argument("--source");p.add_argument("--out",type=Path,default=Path("seedbank_lag_results"))
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif not (a.db and a.traits and a.source):p.error("--db --traits --source required")
    else:run(a)
