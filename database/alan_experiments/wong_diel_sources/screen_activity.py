"""Audit cross-taxon diel-activity support; do not infer predation or realized interactions."""
import csv,json,hashlib,math,statistics
from collections import defaultdict,Counter
from pathlib import Path
OUT=Path("wong_diel_inventory")
RAW=OUT/"25134065/insect_diel_activity_dataset.csv"
META=OUT/"24164652/data_metaanalysis_insect_activity.csv"
SHA={RAW:"e9c9cadb070acf9c4a342620944d2ef0ae2305d394a21a8eb760148b359791e3",META:"8063f22a2058a9539af554380f8bd791f73f577561ca74f82c08888a3a659285"}
def norm(v):return " ".join(str(v or "").strip().casefold().split())
def read(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA[p],f"source version changed: {p}"
    with p.open(encoding="utf-8-sig",errors="replace",newline="") as f:return list(csv.DictReader(f))
def num(v):
    try:
        x=float(v);return x if math.isfinite(x) and x>=0 else None
    except (TypeError,ValueError):return None
def habitat(r):
    h=norm(r["habitat_general"]);s=norm(r["ecosystem_type"])
    if s=="aquatic":return "aquatic_sample"
    if h=="wetland":return "terrestrial_wetland_label"
    return "terrestrial_other"
# Explicit taxonomic candidate labels; no adult feeding/stage inferred from a name.
POLL={"apidae","andrenidae","halictidae","megachilidae","colletidae","melittidae","syrphidae"}
PARA={"tachinidae","ichneumonidae","braconidae","encyrtidae","eulophidae","scelionidae"}
PRED={"araneae","odonata","mantodea","mantidae","libellulidae","aeshnidae","coenagrionidae"}
EPT={"ephemeroptera","plecoptera","trichoptera"}
AQ_FLY={"culicidae","simuliidae","chironomidae"}
def label(r):
    t=norm(r["taxon"]);h=norm(r["taxon_higher_group"])
    if "juvenile" in t or "larva" in t or "nymph" in t:return "explicit_immature_not_adult_proxy"
    if t in POLL:return "flower_visitor_family_proxy"
    if t in PARA:return "parasitoid_family_proxy"
    if t in PRED or h=="araneae":return "predator_taxon_proxy"
    if t in EPT or h in EPT:return "EPT_aquatic_life_history_proxy"
    if t in AQ_FLY:return "aquatic_or_semiaquatic_fly_family_proxy"
    if h=="lepidoptera" and (t=="lepidoptera" or t=="microlepidoptera" or t.endswith("idae")):return "lepidoptera_mixed_stage_proxy"
    if h=="diptera":return "diptera_unresolved"
    if h=="hymenoptera":return "hymenoptera_unresolved"
    return "other_or_mixed"
def stage_gate(r):
    s=norm(r["habitat_stratum_verbatim"]);p=norm(r["samplingProtocol"])
    if "drift net" in s or "drift net" in p or "surber" in s or "surber" in p:return "in_water_method"
    if norm(r["ecosystem_type"])=="aquatic":return "other_aquatic_stage_unresolved"
    if "aerial" in s or "flowers" in s:return "air_or_flower_method_stage_unverified"
    return "other_terrestrial_stage_unverified"
def main():
    raw=read(RAW);meta=read(META)
    assert len(raw)==1512 and len(meta)==331
    # The descriptor lacks an explicit lifeStage field. Do not infer adult identity from aerial sampling.
    strata=Counter((habitat(r),stage_gate(r)) for r in raw)
    taxa=Counter((habitat(r),norm(r["taxon"]),norm(r["taxon_rank"]),label(r)) for r in raw)
    fields=["reference_no","year_sampling","month","season_verbatim","season_type","country","stateProvince","locality","decimalLatitude","decimalLongitude","elevation_m","ecosystem_type","disturbance_verbatim","habitat_general_verbatim","habitat_general","habitat_stratum_verbatim","samplingProtocol","sampling_type","measurementUnit"]
    taxfields=["taxon","taxon_rank","taxon_higher_group"]
    by=defaultdict(lambda:defaultdict(list))
    used=0
    for r in raw:
        if norm(r["measured_property"])!="abundance" or norm(r["measurement_level"])!="mean":continue
        d=norm(r["diel_period"])
        if d not in {"day","night"}:continue
        by[tuple(norm(r[k]) for k in fields+taxfields)][d].append(r);used+=1
    pairs=[];ex=Counter()
    for k,g in by.items():
        if not {"day","night"}<=set(g):ex["missing_period"]+=1;continue
        if len(g["day"])!=1 or len(g["night"])!=1:ex["nonunique_arm"]+=1;continue
        d,n=g["day"][0],g["night"][0]
        v,w=num(d["measurementValue"]),num(n["measurementValue"])
        if v is None or w is None or v+w==0:ex["invalid_or_both_zero"]+=1;continue
        # Means are as reported, not automatically equal-time rates.
        z=dict(**{k:d[k] for k in fields+taxfields},habitat_screen=habitat(d),stage_gate=stage_gate(d),candidate=label(d),day_id=d["catalogNumber"],night_id=n["catalogNumber"],day=v,night=w,night_fraction=w/(w+v),log_ratio=math.log(w/v) if v>0 and w>0 else None)
        pairs.append(z)
    groups=defaultdict(list)
    for r in pairs:groups[r["habitat_screen"],r["stage_gate"],r["candidate"]].append(r)
    summaries=[]
    for (h,s,c),rr in sorted(groups.items()):
        per=defaultdict(list)
        for r in rr:per[r["reference_no"]].append(r["night_fraction"])
        refs=[statistics.median(v) for v in per.values()]
        summaries.append({"habitat":h,"stratum":s,"candidate":c,"pairs":len(rr),"references":len(per),"reference_equal_median_night_fraction":statistics.median(refs),"taxa":sorted({r["taxon"] for r in rr})})
    # Identical recorded context + method + unit: co-coverage only, not a matched interacting pair.
    # Do not mix counts from aquatic larvae/drift and terrestrial air.
    # Different taxa can be recorded within the same survey without sharing dates/traps.
    contexts=defaultdict(list)
    for r in pairs:contexts[tuple(norm(r[k]) for k in fields)].append(r)
    supported=[]
    targets=[("flower_visitor_family_proxy","predator_taxon_proxy"),("flower_visitor_family_proxy","parasitoid_family_proxy"),("lepidoptera_mixed_stage_proxy","predator_taxon_proxy"),("lepidoptera_mixed_stage_proxy","parasitoid_family_proxy"),("EPT_aquatic_life_history_proxy","predator_taxon_proxy"),("aquatic_or_semiaquatic_fly_family_proxy","predator_taxon_proxy")]
    for a,b in targets:
        hits=[]
        for k,rr in contexts.items():
            x=[r for r in rr if r["candidate"]==a];y=[r for r in rr if r["candidate"]==b]
            if x and y:
                hits.append(dict(reference=x[0]["reference_no"],habitat=x[0]["habitat_screen"],stratum=x[0]["stage_gate"],locality=x[0]["locality"],taxa_a=sorted({r["taxon"] for r in x}),taxa_b=sorted({r["taxon"] for r in y}),a_median_night_fraction=statistics.median(r["night_fraction"] for r in x),b_median_night_fraction=statistics.median(r["night_fraction"] for r in y)))
        supported.append({"a":a,"b":b,"n_contexts":len(hits),"n_references":len({r["reference"] for r in hits}),"by_habitat":dict(Counter(r["habitat"] for r in hits)),"contexts":hits})
    # Author meta-analysis data: separate aquatic versus terrestrial based on habitat, not system
    # (system is terrestrial/aquatic in sample rows, check labels before using).
    mgroup=defaultdict(list)
    for r in meta:
        d,n=num(r["mass_mean_day"]),num(r["mass_mean_night"])
        if d is None or n is None or d+n==0:continue
        mgroup[norm(r["system"]),norm(r["taxa"])].append((r["study"],n/(d+n)))
    msummary=[]
    for (h,t),rr in sorted(mgroup.items()):
        refs=defaultdict(list)
        for s,p in rr:refs[s].append(p)
        msummary.append(dict(system=h,taxa=t,rows=len(rr),studies=len(refs),study_equal_median_night_fraction=statistics.median([statistics.median(v) for v in refs.values()])))
    result={"source_rows":len(raw),"author_meta_rows":len(meta),"raw_row_strata":[dict(habitat=h,stratum=s,rows=n) for (h,s),n in sorted(strata.items())],"raw_taxon_inventory":[dict(habitat=h,taxon=t,rank=k,candidate=c,rows=n) for (h,t,k,c),n in sorted(taxa.items())],"abundance_mean_day_night_source_rows":used,"eligible_unique_mean_pairs":len(pairs),"pair_exclusions":dict(ex),"exact_record_contexts":len(contexts),"pair_summaries":summaries,"co_coverage":supported,"author_meta_descriptive":msummary,"limits":"Candidate taxonomic guilds only; no lifeStage field, true floral visits, host/prey identity, hourly exposure or shared interaction evidence. No meta-analysis refit, no ALAN treatment, unweighted descriptive study/reference medians. Same-context groups are not independent or verified same traps. No missing taxa interpreted as absence. Raw and meta source not independent."}
    (OUT/"activity_screen.json").write_text(json.dumps(result,ensure_ascii=False,indent=2))
    if pairs:
        with (OUT/"paired_mean_activity.csv").open("w",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(pairs[0]));w.writeheader();w.writerows(pairs)
    print("ACTIVITY_SCREEN "+json.dumps(result,ensure_ascii=False))
if __name__=="__main__":main()
