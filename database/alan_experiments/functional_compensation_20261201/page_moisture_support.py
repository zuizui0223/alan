"""Moisture-support audit for measured fly vs other insect efficacy.

Independent Page pollen data and frozen Tichy EIV. No ALAN interventions.
No imputation, no genus transfer, no causal wetness or light inference.
"""
import argparse
import collections
import csv
import hashlib
import io
import json
import math
import random
import statistics as st
from pathlib import Path
from page_guild_plausibility import get_source, collect, candidate_groups, VKEY, group_means, qbar, INSECT

BASE = Path(__file__).resolve().parent
EIV_SHA = "ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba"

def load_eiv(path):
    b = Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest() == EIV_SHA
    reader = csv.DictReader(io.StringIO(b.decode("latin1")))
    name = reader.fieldnames[0]
    assert "MOIST" in reader.fieldnames
    d = collections.defaultdict(set)
    for row in reader:
        try: q = float(row["MOIST"])
        except (ValueError, TypeError): continue
        if math.isfinite(q) and 1 <= q <= 12:
            d[row[name].strip()].add(q)
    return {k: next(iter(v)) for k,v in d.items() if len(v)==1}

def summarize(rows):
    vals = [r["ratio"] for r in rows if r["ratio"] is not None]
    return {"networks":len(rows),"plants":len({r["plant"] for r in rows}),
            "studies":len({r["study"] for r in rows}),
            "finite_median":st.median(vals) if vals else None,
            "finite_count":len(vals),
            "threshold_2p30_count":sum(v>=2.297201451702819 for v in vals)}

def center_slope(rows):
    # Equal species within each source study; repeated periods are not independent.
    by = collections.defaultdict(list)
    for r in rows:
        if r["ratio"] is not None:
            by[(r["study"],r["plant"])].append(r)
    per = collections.defaultdict(list)
    for (study,plant),v in by.items():
        # Bounded symmetric relative efficacy permits q_fly=0 without pseudocount.
        y = st.mean((r["fly_q"]-r["comparison_q"])/(r["fly_q"]+r["comparison_q"])
                    for r in v if r["fly_q"]+r["comparison_q"]>0)
        per[study].append((v[0]["MOIST"],y))
    supported = {}
    for study,v in per.items():
        if len(v)<2 or len({x for x,y in v})<2: continue
        xbar,ybar = st.mean(x for x,y in v),st.mean(y for x,y in v)
        # Equal total weight per original study.
        num=st.mean((x-xbar)*(y-ybar) for x,y in v)
        den=st.mean((x-xbar)**2 for x,y in v)
        supported[study]={"plants":len(v),"moist_min":min(x for x,y in v),
                          "moist_max":max(x for x,y in v),"numerator":num,"denominator":den,
                          "slope":num/den}
    ids=sorted(supported)
    def combine(keys):
        return sum(supported[k]["numerator"] for k in keys)/sum(supported[k]["denominator"] for k in keys)
    result={"study_support":supported,"supported_studies":len(ids),
            "slope_diagnostic":combine(ids) if ids else None,
            "loo":{k:combine([j for j in ids if j!=k]) for k in ids} if len(ids)>1 else {},
            "cluster_bootstrap95":None,"status":"support_only" if len(ids)<5 else "exploratory"}
    if len(ids)>=5:
        rng=random.Random(20261201)
        draws=sorted(combine(rng.choices(ids,k=len(ids))) for _ in range(3999))
        result["cluster_bootstrap95"]=[draws[99],draws[3898]]
    return result

def run(source, eiv):
    rows=[r for r in collect(source,True) if r["comparison"]=="fly_vs_other_insects"]
    assert len(rows)==39
    matched=[]
    for r in rows:
        name=r["plant"].replace("_"," ").strip()
        if name in eiv:
            matched.append({**r,"MOIST":eiv[name]})
    wet=[r for r in matched if r["MOIST"]>7]
    rest=[r for r in matched if r["MOIST"]<=7]
    mixed=sorted({r["study"] for r in wet}&{r["study"] for r in rest})
    support=(len(mixed)>=5 and len({r["plant"] for r in wet})>=10 and
             len({r["plant"] for r in rest})>=10 and len(matched)>=30)
    # Additional check: moth/fly directly measured SVE cases versus EIV coverage.
    moth=[r for r in collect(source,True) if r["comparison"]=="fly_vs_moth"]
    result={"source_page_rows":len(source),"eiv_sha256":EIV_SHA,"all":summarize(rows),
            "matched":summarize(matched),"wet_gt7":summarize(wet),"other_le7":summarize(rest),
            "unmatched":summarize([r for r in rows if r["plant"].replace("_"," ").strip() not in eiv]),
            "mixed_wet_other_studies":mixed,
            "wet_moderator_gate_pass":support,
            "continuous_within_study":center_slope(matched),
            "matched_rows":matched,
            "moth_fly_moisture_support":[{"plant":r["plant"],"study":r["study"],
               "MOIST":eiv.get(r["plant"].replace("_"," ").strip())} for r in moth],
            "scope":"Cross-study observational efficacy, not ALAN or in-situ soil moisture. A low-count wet contrast is not a fitted moderator."}
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--eiv",required=True)
    p.add_argument("--out",required=True)
    args=p.parse_args()
    d=run(get_source(),load_eiv(args.eiv))
    Path(args.out).write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print("PAGE_MOISTURE_FLY_SUMMARY",json.dumps({k:v for k,v in d.items() if k!="matched_rows"},ensure_ascii=False,allow_nan=False))
    print("PAGE_MOISTURE_FLY_MATCHES",json.dumps(d["matched_rows"],ensure_ascii=False,allow_nan=False))
if __name__=="__main__":
    main()
