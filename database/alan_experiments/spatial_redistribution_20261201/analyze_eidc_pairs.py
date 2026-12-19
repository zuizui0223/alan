"""Recompute observed paired moth activity and pollen endpoints from original EIDC files.

Macgregor et al. (2016) EIDC 10.5285/31cc5cec-d33b-4dd6-a932-061ff947e708, OGL.
Site-pair is the spatial sampling unit. Missing catch records are never
assumed zero effort; restrict count summaries to known positive-catch
pairs, and explicitly label selection. Overhead counts have explicit rows.
"""
import argparse, collections as C, csv, hashlib, io, json, math, random, re, statistics as S, zipfile
from pathlib import Path
HASHES={
"F1_sites.csv":"0584befa8a5068be620ba977f179d55238222ddecab492076ff8864d2238c6e6",
"F2_moths.csv":"6a460e3314a51a609523553b04248416aa4494afe411f70d63ab702991cadc11",
"F3_overhead.csv":"866e4257b8aed7652ee5b5738ed17e5023ad1aae8af2f4ef0d887e3bd4455b79",
"F4_pollen.csv":"e205e9d7320ec12e97e4d8bcbd1e31ed03fbde92d03dcf4688f520e595b9735b",
}
def read(z,name):
    b=z.read("data/"+name)
    assert hashlib.sha256(b).hexdigest()==HASHES[name], name
    rows=list(csv.DictReader(io.StringIO(b.decode("utf-8-sig",errors="strict"))))
    records=[r for r in rows if any(str(x or "").strip() for x in r.values())]
    print("EIDC_CSV_ROW_AUDIT",name,"parsed",len(rows),"nonblank",len(records),flush=True)
    return records
def txt(v): return str(v).strip()
def treatment(x):
    s=txt(x).casefold()
    if s in {"lit","light","illuminated","l","lit site"}: return "lit"
    if s in {"unlit","dark","control","u","unlit site"}: return "dark"
    raise ValueError("Unknown treatment "+repr(x))
def num(x):
    s=txt(x)
    if not s or s.lower() in {"na","n/a","nan","-"}: return None
    a=float(s)
    assert math.isfinite(a) and a>=0 and a==int(a),x
    return int(a)
def boot(pairs,seed=20261201):
    # site means, equal weight; repeated dates within site are not independent
    by=C.defaultdict(list)
    for site,date,l,d in pairs: by[site].append((l,d))
    blocks=[(S.mean(a for a,b in vs),S.mean(b for a,b in vs)) for _,vs in sorted(by.items())]
    if not blocks: return {"n_pairs":0,"sites":0,"ratio":None}
    l,d=map(S.mean,zip(*blocks))
    rng=random.Random(seed); vals=[]
    for i in range(3999):
        draw=rng.choices(blocks,k=len(blocks))
        den=S.mean(b for a,b in draw)
        if den>0: vals.append(S.mean(a for a,b in draw)/den)
    vals.sort()
    return {"n_pairs":len(pairs),"sites":len(blocks),"lit_site_mean":l,"dark_site_mean":d,"ratio":l/d if d>0 else None,"cluster_bootstrap95":[vals[int(.025*(len(vals)-1))],vals[int(.975*(len(vals)-1))]] if vals else None,"valid_bootstrap_draws":len(vals)}
def paired(d):
    by=C.defaultdict(dict)
    for (s,t,tr),v in d.items(): by[s,t][tr]=v
    return [(s,t,v["lit"],v["dark"]) for (s,t),v in sorted(by.items()) if set(v)=={"lit","dark"}]
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    with zipfile.ZipFile(a.zip) as z:
        site,moth,over,pollen=[read(z,n) for n in HASHES]
    assert [len(site),len(moth),len(over),len(pollen)]==[20,1599,90,361], [len(site),len(moth),len(over),len(pollen)]
    # Log observed coding before normalization.
    audit={"moth_treatments":dict(C.Counter(txt(r["Treatment"]) for r in moth)),"overhead_treatments":dict(C.Counter(txt(r["Treatment"]) for r in over)),"moth_methods":dict(C.Counter(txt(r["Method"]) for r in moth)),"moth_reference_unique":len({txt(r["Reference"]) for r in moth}),"pollen_reference_unique":len({txt(r["MothReference"]) for r in pollen}),"moth_site_labels":sorted({txt(r["Site"]) for r in moth}),"overhead_site_labels":sorted({txt(r["Site"]) for r in over}),"overhead_raw_first_rows":over[:2]}
    print("EIDC_RAW_CODE_AUDIT",json.dumps(audit,ensure_ascii=False),flush=True)
    bym=C.Counter((txt(r["Site"]),txt(r["Date"]),treatment(r["Treatment"]),txt(r["Method"])) for r in moth)
    over_map={}
    missing=0
    for r in over:
        k=txt(r["Site"]),txt(r["Date"]),treatment(r["Treatment"])
        vals=[num(r[c]) for c in ["FirstCount","SecondCount","ThirdCount"]]
        if any(v is None for v in vals): missing+=1; continue
        if k in over_map: raise ValueError("Duplicate overhead arm "+repr(k))
        over_map[k]=sum(vals)
    op=paired(over_map)
    methods=sorted({k[-1] for k in bym})
    moth_summaries={}
    for m in methods:
        counts={(s,t,tr):n for (s,t,tr,method),n in bym.items() if m==method}
        pp=paired(counts)
        matched={(s,t) for s,t,_,_ in pp}&{(s,t) for s,t,_,_ in op}
        cp=[v for v in pp if v[:2] in matched]
        co=[v for v in op if v[:2] in matched]
        # Joint site-cluster bootstrap of the ratio of ratios. Positive-catch intersection is not
        # the full sampling frame, and its selection can change the target.
        block=C.defaultdict(list); ov={(s,t):(l,d) for s,t,l,d in co}
        for s,t,l,d in cp: block[s].append((l,d,*ov[s,t]))
        means=[tuple(map(S.mean,zip(*v))) for v in block.values()]
        def contrast(x):
            ml,md,ol,od=map(S.mean,zip(*x))
            return ol*md/(od*ml) if od>0 and ml>0 else None
        rng=random.Random(20261201)
        draws=[contrast(rng.choices(means,k=len(means))) for _ in range(3999)] if means else []
        vals=sorted(v for v in draws if v is not None)
        moth_summaries[m]={"conditional_positive_catch_pairs":boot(pp),"common_overhead_positive_catch_pairs":boot(cp),"common_overhead":boot(co),"overhead_to_catch_response_ratio":contrast(means) if means else None,"joint_site_bootstrap95":[vals[int(.025*(len(vals)-1))],vals[int(.975*(len(vals)-1))]] if vals else None}
    ids=C.defaultdict(list)
    for r in moth: ids[txt(r["Reference"])].append(r)
    pids=C.Counter(txt(r["MothReference"]) for r in pollen)
    cols=[c for c in pollen[0] if c not in {"MothReference","BinomialName"}]
    pmap={}
    paudit=C.Counter()
    for r in pollen:
        key=txt(r["MothReference"])
        if len(ids.get(key,[]))!=1 or pids[key]!=1: paudit["ambiguous_or_unmatched_reference"]+=1; continue
        m=ids[key][0]
        if txt(m["BinomialName"])!=txt(r["BinomialName"]): paudit["binomial_mismatch"]+=1;continue
        vals=[num(r[c]) for c in cols]
        # Blank pollen cells are retained as unknown; do not silently replace by zero.
        if any(v is None for v in vals): paudit["incomplete_pollen_profile"]+=1;continue
        pmap[key]=(sum(vals),sum(v>0 for v in vals))
    # Only recorded complete pollen profiles: no inference about missing moth references.
    groups=C.defaultdict(list)
    for key,(n,rich) in pmap.items():
        r=ids[key][0]
        groups[txt(r["Method"]),txt(r["Site"]),txt(r["Date"]),treatment(r["Treatment"])].append((n,rich))
    pollen_summaries={}
    for m in methods:
        pp={}
        for col,label in [(0,"conditional_grains_per_profile"),(1,"conditional_morphotypes_per_profile")]:
            d={(s,t,tr):S.mean(x[col] for x in v) for (method,s,t,tr),v in groups.items() if method==m}
            pp[label]=boot(paired(d))
        pollen_summaries[m]=pp
    result={"source_doi":"10.5285/31cc5cec-d33b-4dd6-a932-061ff947e708","source_hashes":HASHES,"audit":audit,"overhead_missing_count_rows":missing,"overhead_sum_all_rows":sum(over_map.values()),"overhead_pairs":boot(op),"moth_count_analysis":moth_summaries,"pollen_join_audit":dict(paudit),"pollen_recorded_complete_unique_profiles":len(pmap),"pollen_profiles_analysis":pollen_summaries,"scope":"Matched existing streetlights, observational; no true plant visitation, deposition or wetness measurement. Positive-catch/profile intersections are selected, not all effort. Site-level bootstrap descriptive."}
    Path(a.out).write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("EIDC_PAIRED_SUMMARY",json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
