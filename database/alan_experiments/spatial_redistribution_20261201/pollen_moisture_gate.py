"""Audit moisture support for Macgregor et al. 2016 EIDC pollen morphotypes.

Exact species-only EIV join. Genus/family/unknown morphotypes stay unknown.
Pollen-carrier records, not all moths or all flowers. No ALAN randomization.
Count absence only in complete measured profiles; no imputation of missing
moth references. A wet-vs-other interaction is blocked if source lacks support.
"""
import argparse, collections as C, csv, hashlib, io, json, math, re, statistics as S, zipfile
from pathlib import Path
from analyze_eidc_pairs import HASHES, read, txt, treatment, num, paired, boot

EIV_SHA="ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba"
def exact_eiv(path):
    b=Path(path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==EIV_SHA
    d=C.defaultdict(set)
    reader=csv.DictReader(io.StringIO(b.decode("latin1")))
    assert "MOIST" in reader.fieldnames
    key=reader.fieldnames[0]
    for r in reader:
        try: q=float(r["MOIST"])
        except (ValueError,TypeError): continue
        if math.isfinite(q) and 1<=q<=12:
            d[r[key].strip()].add(q)
    return {k:next(iter(v)) for k,v in d.items() if len(v)==1}
def resolution(label):
    s=label.strip()
    # Explicitly exclude family/unknown/aggregates, even if they look binomial.
    if re.search(r"\b(spp?\.?|unknown|agg\.?|cf\.?|aff\.?)\b",s,re.I): return "coarse"
    return "species" if re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",s) else "coarse"
def main():
    p=argparse.ArgumentParser();p.add_argument("--zip",required=True);p.add_argument("--eiv",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    eiv=exact_eiv(a.eiv)
    with zipfile.ZipFile(a.zip) as z:
        moth=read(z,"F2_moths.csv"); pol=read(z,"F4_pollen.csv")
    assert len(moth)==1599 and len(pol)==361
    cols=[x for x in pol[0] if x not in {"MothReference","BinomialName"}]
    meta={k:{"resolution":resolution(k),"MOIST":eiv.get(k.strip()) if resolution(k)=="species" else None} for k in cols}
    for x in meta.values():
        x["class"]="unknown" if x["MOIST"] is None else ("wet_gt7" if x["MOIST"]>7 else "other_le7")
    ref=C.defaultdict(list)
    for r in moth: ref[txt(r["Reference"])].append(r)
    counts=C.Counter(txt(r["MothReference"]) for r in pol)
    sample=C.defaultdict(list); audit=C.Counter()
    source_grains=C.Counter(); source_occurrence=C.Counter()
    explicit_positive=C.Counter(); positive_profiles=C.Counter(); observed_cells=C.Counter(); blanks=C.Counter()
    for r in pol:
        key=txt(r["MothReference"])
        if len(ref[key])!=1 or counts[key]!=1:
            audit["ambiguous_or_missing_ref"]+=1;continue
        m=ref[key][0]
        if txt(m["BinomialName"])!=txt(r["BinomialName"]):
            audit["name_mismatch"]+=1;continue
        v={k:num(r[k]) for k in cols}
        for k,q in v.items():
            if q is None: blanks[k]+=1
            else:
                observed_cells[k]+=1
                if q>0: explicit_positive[k]+=q; positive_profiles[k]+=1
        if any(q is None for q in v.values()):
            audit["incomplete_profile"]+=1;continue
        sample[(txt(m["Method"]),txt(m["Site"]),txt(m["Date"]),treatment(m["Treatment"]))].append(v)
        for k,q in v.items():
            source_grains[k]+=q;source_occurrence[k]+=q>0
        audit["valid_profile"]+=1
    group_cols={g:[k for k in cols if meta[k]["class"]==g] for g in ["wet_gt7","other_le7","unknown"]}
    support={}
    for method in sorted({k[0] for k in sample}):
        profiles={k[1:]:v for k,v in sample.items() if k[0]==method}
        per_group={}
        for g,labels in group_cols.items():
            if not labels:
                per_group[g]={"morphotypes":0,"status":"no_classified_morphotypes"}
                continue
            # Composition/conditional carrier only: observed complete profiles in both arms.
            v={k:S.mean(sum(r[x] for x in labels) for r in vs) for k,vs in profiles.items()}
            pairs=paired(v)
            per_group[g]={"morphotypes":len(labels),"conditional_grains_per_complete_profile":boot(pairs)}
        support[method]=per_group
    receipt={"source_doi":"10.5285/31cc5cec-d33b-4dd6-a932-061ff947e708","eiv_sha256":EIV_SHA,"source_hashes":HASHES,
      "pollen_columns":len(cols),"metadata":[{"label":k,**v,"grains_in_valid_profiles":source_grains[k],"positive_profiles":source_occurrence[k],"explicit_positive_grains":explicit_positive[k],"explicit_positive_profiles":positive_profiles[k],"observed_numeric_cells":observed_cells[k],"blank_cells":blanks[k]} for k,v in meta.items()],
      "class_counts":{g:len(v) for g,v in group_cols.items()},"join_audit":dict(audit),"conditional_profile_results":support,
      "wet_moderator_supported":False,"scope":"Taxon resolution gate: exact named morphotypes only; no wet label inferred for unknowns. Even supported carrier-level composition would not establish delivered pollen, plant reproductive effects, or wet-habitat causality."}
    Path(a.out).write_text(json.dumps(receipt,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("EIDC_POLLEN_MOISTURE_SUPPORT",json.dumps(receipt,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__": main()
