"""Generate a compact reviewer-facing aggregate verification archive.

No raw occurrences, survey coordinates, station/plot/taxon identifiers,
source trait workbook or individual prediction rows are exported. This is
numerical verification of retained outputs, not a replay of GBIF extraction,
the RF screening, the environmentally adjusted fit or literature extraction.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
import pandas as pd
from verify_review_evidence import run as verify, BINS, MODELS

ROOT=Path(__file__).resolve().parent
FROZEN="09fb794602ad171060af3f7bc734c59149352216"
PANEL="0b7eac0fefc1eb37af9a993b8426061a194b9df6"
BASE="results/all_species_forest/"
GEO="manuscript/mechanism_comparison/nonuk_transfer_20261204/"
INPUTS={
 "moisture":(FROZEN,BASE+"decline_traits/moisture_evidence.csv.gz","72ee46c92794d4bb70069b043e0afd3f349c09d4"),
 "distribution":(FROZEN,BASE+"decline_traits/moisture_distribution.csv","24ef4fa49b9c52ae909f8d99a8bca610a92f8aca"),
 "traits":(FROZEN,BASE+"decline_traits/traits.csv","3a63a592853dbc13fa3a0db93865967c1007cab4"),
 "environment":(FROZEN,BASE+"wet_environment/environment.csv","a3a04598ec97240991d4a4248bce11b4a7506757"),
 "uk":(FROZEN,"docs/ALAN_NPMS_INVENTORY_RECORDED_COVER.csv","a2a8de9e94d35568b0c0218acc037d100df0db53"),
 "regional":(FROZEN,GEO+"regional_screens.csv","a7a1a873f4cf748d68c11aee3da53dd165cfdb7a"),
 "subarea":(FROZEN,GEO+"external_subarea_screens.csv","f8dabb97326e892395c072f3f618be701eac8f07"),
 "regional_stats":(FROZEN,GEO+"matched_comparisons.csv","d9c1ab2bb69914849ab04ee78b4331414f7e24b9"),
 "subarea_stats":(FROZEN,GEO+"external_subarea_comparisons.csv","3b3894b95df883dbd897c4b0935a545342e1441c"),
 "prediction":(PANEL,"manuscript/mechanism_comparison/joint_sites_predictions.csv","7ed7dd50c3c934a7dda165edb9651a24efeb15a5"),
 "turnover":(FROZEN,GEO+"turnover_tests.csv","de9757f7c056e6aa83f3f370e1876640058348a1"),
 "same_pairs":(FROZEN,GEO+"same_pairs_tests.csv","80b98baf265c87bf18efe21a9b8d1a7e5a3fd303")}
def source(k):
    rev,path,blob=INPUTS[k];obj=rev+":"+path
    assert subprocess.check_output(["git","rev-parse",obj],cwd=ROOT).decode().strip()==blob
    data=subprocess.check_output(["git","show",obj],cwd=ROOT)
    return pd.read_csv(io.BytesIO(data),compression="gzip" if path.endswith(".gz") else None)

def strata(d,keys,outcome="indicator",hist=False,comparison=None):
    rows=[]
    # Replace real 5-degree region and stratum codes with non-geographic labels.
    region_map={k:f"R{i+1:02}" for i,k in enumerate(sorted(d[keys[0]].dropna().unique()))}
    for k,g in d.dropna(subset=keys+[outcome]).groupby(keys,sort=True):
        a=g[g.candidate][outcome];b=g[~g.candidate][outcome]
        if not len(a) or not len(b):continue
        row=dict(stratum=f"S{len(rows)+1:03}",region=region_map[k[0]],
                 n_candidate=len(a),n_reference=len(b),sum_candidate=a.sum(),sum_reference=b.sum())
        if comparison is not None:row["comparison"]=comparison
        if hist:
            for prefix,x in [("candidate",a),("reference",b)]:
                counts=pd.cut(x,[-np.inf,3,5,7,9,np.inf]).value_counts(sort=False)
                row.update({prefix+"_"+q:int(v) for q,v in zip(BINS,counts)})
        rows.append(row)
    return pd.DataFrame(rows)

def main(out):
    out.mkdir(parents=True,exist_ok=False)
    m=source("moisture");assert len(m)==3901 and m.candidate.sum()==283
    g=strata(m,["site_region","island_band","site_band"],hist=True)
    g.to_csv(out/"moisture_strata.csv",index=False)
    # The adjusted fit's source species-level environmental medians are not
    # in Git. Keep the original published coefficient table, not fake inputs.
    source("environment").query("model in ['frozen','environment']").to_csv(out/"archived_environment_estimates.csv",index=False)
    source("traits").query("trait=='MOIST'").to_csv(out/"archived_moisture_tests.csv",index=False)
    d=source("regional")
    assert len(d)==892 and d.status.eq("evaluated").all()
    flags=(d.observed_at_brightening<0)&(d.light_response<0)&(d.gain_light>0)&(d.skill>0)
    assert flags.equals(d.candidate)
    labels=d.pivot(index="sp",columns="domain",values="candidate")
    assert len(labels)==446 and labels.notna().all().all()
    pd.DataFrame([dict(both=int((labels.Belgium&labels.external).sum()),
      belgium_only=int((labels.Belgium&~labels.external).sum()),
      external_only=int((~labels.Belgium&labels.external).sum()),
      neither=int((~labels.Belgium&~labels.external).sum()))]).to_csv(out/"geographical_candidate_overlap.csv",index=False)
    rows=[];summary=[]
    for domain,data in [(k,v) for k,v in d.groupby("domain")]+[(k,v) for k,v in source("subarea").groupby("area")]:
        f=data.copy();f["island_band"]=pd.cut(f.island_share,[-.01,.25,.75,1],labels=False)
        f["site_band"]=pd.cut(f.n,[0,10,30,100,300,1000,np.inf],labels=False)
        for k,t in [("all",f),("decliners",f[f.observed_at_brightening<0])]:
            rows.append(strata(t,["cell","island_band","site_band"],comparison=domain+"_"+k))
        summary.append(dict(domain=domain,species=len(f),candidates=int(f.candidate.sum()),
              candidate_wet=int((f.candidate&(f.indicator>7)).sum()),
              references=int((~f.candidate).sum()),reference_wet=int((~f.candidate&(f.indicator>7)).sum())))
    pd.concat(rows,ignore_index=True).to_csv(out/"geographical_strata.csv",index=False)
    pd.DataFrame(summary).to_csv(out/"geographical_counts.csv",index=False)
    source("regional_stats").to_csv(out/"archived_regional_permutation_results.csv",index=False)
    source("subarea_stats").to_csv(out/"archived_subarea_permutation_results.csv",index=False)
    uk=source("uk");assert len(uk)==97
    u=uk.dropna(subset=["relative_change_pp"]).copy()
    np.testing.assert_allclose(u.relative_change_pp,u.candidate_change_pp-u.comparison_change_pp,atol=1e-9)
    wet=u[u.habitat.isin(["Freshwater","Marsh and fen","Bog and wet heath"])]
    rows=[]
    for scope,f in [("all",u),("wetland",wet)]:
        for j,(_,v) in enumerate(f.groupby(["center_row","center_col"],sort=True)):
            x=v.delta_dn.to_numpy();y=v.relative_change_pp.to_numpy()
            rows.append(dict(scope=scope,cluster=f"C{j+1:03}",n=len(v),sx=x.sum(),sy=y.sum(),sxx=x@x,sxy=x@y))
    pd.DataFrame(rows).to_csv(out/"uk_cluster_moments.csv",index=False)
    wet.groupby("light_direction").relative_change_pp.agg(n="size",negative=lambda v:(v<0).sum(),sum_relative_change="sum").rename_axis("direction").to_csv(out/"uk_wetland_direction.csv")
    pred=source("prediction");assert len(pred)==1109 and pred.region.nunique()==52
    for k in ["baseline"]+MODELS:pred[k]=(pred.observed-pred[k])**2
    agg=pred.groupby("region",sort=True)[["baseline"]+MODELS].sum().reset_index(drop=True)
    agg.insert(0,"n",pred.groupby("region",sort=True).size().to_numpy())
    agg.insert(0,"block",[f"B{i+1:02}" for i in range(len(agg))])
    agg.to_csv(out/"site_prediction_block_losses.csv",index=False)
    for k in ["turnover","same_pairs"]:source(k).to_csv(out/f"archived_{k}.csv",index=False)
    receipt=json.loads((ROOT/"final_life_history_support_bound_receipt.json").read_text())
    assert receipt["maximum_number_of_short_taxa_meeting_early_site_block_year_gate"]==8
    assert receipt["required_short_taxa_for_final"]==10 and receipt["empirical_test_executed"] is False
    (out/"life_history_support_stop.json").write_text(json.dumps(receipt,indent=2)+"\n")
    shutil.copyfile(ROOT/"verify_review_evidence.py",out/"verify_review_evidence.py")
    shutil.copyfile(ROOT/"REVIEW_EVIDENCE_README.md",out/"README.md")
    check=verify(out)
    dist=source("distribution")
    np.testing.assert_allclose(check["moisture"]["distribution_candidate_pct"],dist.candidate_percent,atol=1e-10)
    np.testing.assert_allclose(check["moisture"]["distribution_reference_pct"],dist.reference_percent,atol=1e-10)
    (out/"verified_results.json").write_text(json.dumps(check,indent=2)+"\n")
    # File names and digest manifest only. No author/repository paths in the
    # reviewer copy; the source-locked mapping lives in the author-side builder.
    files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.iterdir()) if p.is_file()}
    (out/"SHA256SUMS.json").write_text(json.dumps(files,indent=2)+"\n")
    print("VERIFIED_AGGREGATE_REVIEW_ARCHIVE",json.dumps(dict(files=len(files)+1,
          moisture_strata=len(g),geographical_strata=len(pd.read_csv(out/"geographical_strata.csv")),
          no_scientific_new_models=True,adjusted_model_refit=False,raw_records_exported=False)),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",required=True,type=Path);main(p.parse_args().out)
