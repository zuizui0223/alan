#!/usr/bin/env python3
"""Incorporate the ONE locked empirical life-history result; do not run an analysis.

Read only the three aggregate files written by the approved local run. Validate
their internal consistency and declared provenance; this is not independent
authentication of the original database or trait records. Never copy the
species ledger. The source manuscript is never overwritten.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

ROOT=Path(__file__).resolve().parent
PIN="d1af7d773449520dcd71f949986cf7a929e582d6"
SCRIPT="manuscript/mechanism_comparison/final_life_history_holdout.py"
VERSION="final_life_history_holdout_20261204_v1"
SOURCES={
 "panel":["0b7eac0fefc1eb37af9a993b8426061a194b9df6","manuscript/mechanism_comparison/unselected_annual_panel.csv.gz","18254eb9c334de78c760bdbae46d61a222374863"],
 "light":["0b7eac0fefc1eb37af9a993b8426061a194b9df6","manuscript/mechanism_comparison/complete_light_history.csv.gz","19b52d1b0c0fb3e912e89f5123daf28237b719fa"],
 "wet":["23f35623462287c686cfb878bffab94318a5696a","results/all_species_forest/wet_reproduction/species.csv","c603e16c96f5ee90d06df05205836dba9d206198"]}
LOCK=dict(version=VERSION,sources=SOURCES,early=[1999,2013],late=[2019,2023],
 minimum_early_sites=10,minimum_early_blocks=5,minimum_early_years=3,
 minimum_late_species_per_life=10,minimum_late_sites=20,minimum_late_blocks=10,
 minimum_effective_blocks=10,minimum_effective_species=10)
FLORA="bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899"
PENDING="**Result status: NOT RUN.**"
LIVES={"short","polyherb"}

def require(ok, message):
    if not ok:raise ValueError(message)

def sha(b):
    return hashlib.sha256(b).hexdigest()

def is_sha(s):
    return isinstance(s,str) and re.fullmatch("[0-9a-f]{64}",s) is not None

def count(v):
    return type(v) is int and v>=0

def finite(v):
    return type(v) in (int,float) and math.isfinite(v)

def counts(v):
    require(isinstance(v,dict) and set(v)<=LIVES and all(count(x) for x in v.values()),
            "Invalid life-history counts")
    return {k:v.get(k,0) for k in LIVES}

def allowed_script_hashes():
    obj=PIN+":"+SCRIPT
    blob=subprocess.check_output(["git","rev-parse",obj],cwd=ROOT).decode().strip()
    require(blob=="e92828b3d7cf958325cac01ab82bc8ac90f912d5","Pinned script blob mismatch")
    raw=subprocess.check_output(["git","show",obj],cwd=ROOT)
    lf=raw.replace(b"\r\n",b"\n")
    return {sha(raw),sha(lf),sha(lf.replace(b"\n",b"\r\n"))}

def validate(d,r,hashes):
    require(all(d.get(k)==v for k,v in LOCK.items()),"Locked design mismatch")
    require(r.get("version")==VERSION,"Result version mismatch")
    require(d.get("script_sha256") in hashes,"Wrong implementation SHA256")
    require(is_sha(d.get("db_sha256")) and is_sha(r.get("candidate_ledger_sha256")),
            "Missing or invalid original-input/selection receipt")
    c=d["trait_coverage"]
    require(c.get("floraveg_sha256")==FLORA and c.get("cache_count")==270
            and is_sha(c.get("cache_manifest_sha256")),"Original trait inputs not verified")
    tc=counts(c["life_counts"])
    require(count(c["eligible_trait_species"]) and sum(tc.values())==c["eligible_trait_species"]<=270,
            "Trait coverage inconsistent")
    ec=counts(r["early_selected_by_life"])
    require(count(r["early_estimated"]) and count(r["early_selected"]) and
            sum(ec.values())==r["early_selected"]<=r["early_estimated"]<=c["eligible_trait_species"]
            and all(ec[k]<=tc[k] for k in LIVES),"Early-screen counts inconsistent")
    v=r["primary"];lc=counts(v["species_by_life"])
    require(set(v["species_by_life"])==LIVES and all(lc[k]<=ec[k] for k in LIVES),
            "Late species outside locked early count support")
    require(all(count(v[k]) for k in ["rows","sites","coordinates","blocks"]) and
            v["rows"]>=v["sites"]>=v["coordinates"]>=v["blocks"],"Invalid late support counts")
    status=v["status"]
    require(status in {"estimated","insufficient_early_selected_species","insufficient_support",
                       "insufficient_identification","insufficient_effective_support",
                       "unidentified_cluster_variance"},"Not a completed locked outcome or support stop")
    basic=min(lc.values())>=10 and v["sites"]>=20 and v["blocks"]>=10
    if status=="insufficient_early_selected_species":
        require(min(ec.values())<10 and v.get("late_outcomes_read") is False and
                v["rows"]==v["sites"]==v["coordinates"]==v["blocks"]==sum(lc.values())==0,
                "Invalid pre-late stop")
    else:
        require(min(ec.values())>=10,"Late result after insufficient early support")
        require(basic==(status!="insufficient_support"),"Late sample gate inconsistent")
    if status in {"estimated","insufficient_effective_support","unidentified_cluster_variance"}:
        eb,es=v["effective_blocks"],v["effective_species"]
        require(finite(eb) and finite(es) and 0<eb<=v["blocks"]+1e-6 and
                0<es<=sum(lc.values())+1e-6,"Invalid effective support")
        require((eb>=10 and es>=10)==(status!="insufficient_effective_support"),
                "Effective support gate inconsistent")
    if status=="estimated":
        a,se,lo,hi=(v[k] for k in ["estimate","se","low","high"])
        require(all(finite(x) for x in [a,se,lo,hi]) and se>0 and lo<a<hi and
                math.isclose(a-lo,hi-a,rel_tol=1e-6,abs_tol=1e-9),"Invalid estimated interval")
        require(v["df"]==min(v["blocks"],sum(lc.values()))-1,"Wrong reference degrees of freedom")
        expected="supports_predicted_negative" if hi<0 else "opposite_direction" if lo>0 else "not_resolved"
        require(v["decision"]==expected,"Decision inconsistent with interval")
    else:
        require(v["decision"]=="inconclusive" and not any(k in v for k in ("estimate","se","low","high")),
                "A support stop cannot report an empirical coefficient")

def result_paragraph(r):
    # Exact output contract of the pinned result writer, not a fresh estimator.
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
    return msg+"No alternative specification was substituted. The primary species-moisture composition result is unchanged."

def revised(source,r):
    require(source.count(PENDING)==1,"Expected exactly one pending result; do not re-import")
    start=source.index(PENDING)
    end=source.index("\n\n## References for Supporting Information S1",start)
    p=result_paragraph(r)
    # Retain the writer's verified numerical result, but avoid claiming late
    # outcomes were analyzed in an early-stop branch.
    if r["primary"]["status"]=="insufficient_early_selected_species":
        p=p.replace("the only life-history test used records in 2019–2023 with non-overlapping five-year prior light windows.",
                    "the locked verification period was 2019–2023 with five-year prior light windows.")
    p=p.replace("Decision: supports_predicted_negative.","The interval supported the predicted negative association.")
    p=p.replace("Decision: opposite_direction.","The interval supported the opposite direction.")
    p=p.replace("Decision: not_resolved.","The interval included zero; the prediction remained unresolved.")
    s=source[:start]+"**Result.** "+p+source[end:]
    replacements=[
      ("The final life-history test is locked but has not yet been run.",
       "The single locked life-history evaluation is reported in section S1.4."),
      ("## S1.4. One final life-history test — reserved, pending actual execution",
       "## S1.4. Final life-history temporal evaluation"),
      ("Only the locked species-level retrospective temporal holdout will be reported as a life-history test in this manuscript.",
       "Only the locked species-level retrospective temporal holdout was retained as a life-history evaluation in this manuscript.")]
    for old,new in replacements:
        require(s.count(old)==1,"Supplement source changed: "+old)
        s=s.replace(old,new)
    require(PENDING not in s and "pending actual execution" not in s,"Stale pending marker")
    # Public references remain untouched. Only the author-only provenance link
    # is advanced from the original design to the tested implementation.
    s=s.replace("blob/9e6247bac278ad7ba869e87811cbc50dca301113/"+SCRIPT,
                "blob/"+PIN+"/"+SCRIPT)
    return s

def import_result(result_dir,out,source=None):
    names=("design.json","result.json","supplement_result.md")
    raw={k:(result_dir/k).read_bytes() for k in names}
    d=json.loads(raw[names[0]]);r=json.loads(raw[names[1]])
    validate(d,r,allowed_script_hashes())
    require(raw[names[2]].decode("utf-8").strip()==result_paragraph(r),
            "Generated paragraph does not match aggregate JSON")
    src=(ROOT/"SUPPLEMENT_PATHWAYS.md").read_text(encoding="utf-8") if source is None else source
    updated=revised(src,r)
    out.mkdir(parents=True,exist_ok=False)
    (out/"SUPPLEMENT_PATHWAYS.md").write_text(updated,encoding="utf-8")
    for k in names:(out/k).write_bytes(raw[k])
    receipt=dict(status="AUTHOR_REVIEW_REQUIRED",locked_implementation=PIN,
                 locked_outcome=r["primary"]["status"],decision=r["primary"]["decision"],
                 declared_input_receipts_checked=True,raw_database_independently_verified=False,
                 source_supplement_sha256=sha(src.encode()),
                 revised_supplement_sha256=sha(updated.encode()),
                 aggregate_sha256={k:sha(v) for k,v in raw.items()},
                 scientific_analysis_executed_by_importer=False,submission_authorized=False)
    (out/"IMPORT_RECEIPT.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print("Verified aggregate receipts and created an author-review supplement:",out)

def self_test():
    # Synthetic receipt data ONLY. Never run the empirical analysis or write
    # a result into the source manuscript. No synthetic file survives this test.
    import copy
    hashes=allowed_script_hashes()
    fakehash="a"*64
    d=dict(LOCK,script_sha256=sorted(hashes)[0],db_sha256=fakehash,
       trait_coverage=dict(cache_count=270,cache_manifest_sha256=fakehash,floraveg_sha256=FLORA,
         eligible_trait_species=32,life_counts=dict(short=16,polyherb=16)))
    r=dict(version=VERSION,early_estimated=30,early_selected=24,
       early_selected_by_life=dict(short=12,polyherb=12),candidate_ledger_sha256=fakehash,
       primary=dict(status="estimated",decision="not_resolved",rows=200,sites=30,coordinates=30,
        blocks=12,species_by_life=dict(short=10,polyherb=10),effective_blocks=10.5,
        effective_species=18.,estimate=-1.,se=1.,low=-3.2,high=1.2,df=11))
    src=(ROOT/"SUPPLEMENT_PATHWAYS.md").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory() as td:
        root=Path(td);inp=root/"synthetic";inp.mkdir()
        def save(a,b):
            (inp/"design.json").write_text(json.dumps(a))
            (inp/"result.json").write_text(json.dumps(b))
            (inp/"supplement_result.md").write_text(result_paragraph(b)+"\n",encoding="utf-8")
        save(d,r);import_result(inp,root/"ok",src)
        s=(root/"ok"/"SUPPLEMENT_PATHWAYS.md").read_text()
        require(PENDING not in s and "interval included zero" in s,"Null result not retained")
        for label,mutate in [
          ("wrong epoch",lambda a,b:a.update(late=[2018,2023])),
          ("wrong script",lambda a,b:a.update(script_sha256=fakehash)),
          ("decision mismatch",lambda a,b:b["primary"].update(decision="supports_predicted_negative")),
          ("incomplete cache",lambda a,b:a["trait_coverage"].update(cache_count=269)),
          ("bad late support",lambda a,b:b["primary"].update(effective_blocks=9.))]:
            a,b=copy.deepcopy(d),copy.deepcopy(r);mutate(a,b)
            try:validate(a,b,hashes)
            except ValueError:pass
            else:raise AssertionError("Accepted "+label)
        a,b=copy.deepcopy(d),copy.deepcopy(r)
        b.update(early_selected=20,early_selected_by_life=dict(short=8,polyherb=12),
           primary=dict(status="insufficient_early_selected_species",decision="inconclusive",
            rows=0,sites=0,coordinates=0,blocks=0,species_by_life=dict(short=0,polyherb=0),late_outcomes_read=False))
        save(a,b);import_result(inp,root/"stop",src)
        require("Late species outcomes were not accessed." in (root/"stop"/"SUPPLEMENT_PATHWAYS.md").read_text(),
                "Early stop not retained")
        try:revised(s,r)
        except ValueError:pass
        else:raise AssertionError("Re-import permitted")
    print("Synthetic import checks passed; NO empirical outcomes accessed.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    elif a.results is None or a.out is None:p.error("provide --results and --out")
    else:import_result(a.results,a.out)
