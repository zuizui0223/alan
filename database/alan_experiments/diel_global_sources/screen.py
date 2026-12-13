"""Source-backed exploratory join of global diel pollination and European moisture affinity.
No imputation, no fitted causal or weighted meta-analysis; separate fruit and seed endpoints.
"""
import csv, hashlib, json, math, statistics, urllib.request
from pathlib import Path
from collections import defaultdict,Counter
OUT=Path("diel_global_screen");OUT.mkdir(exist_ok=True)
BASE="https://raw.githubusercontent.com/liamkendall/bumble-bat/1945b7c114ad87000608ce6018d0280001c04ef1/data/"
URLS={"literature.csv":BASE+"DvN_LiteratureDataClean_2024-09-13.csv","traits.csv":BASE+"SppTraitData_clean.csv","EIV.csv":"https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv"}
EXPECTED="ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba"
def get():
    source={}
    for f,u in URLS.items():
        with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"ALAN research source audit"}),timeout=60) as q:b=q.read()
        (OUT/f).write_bytes(b)
        source[f]={"url":u,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    assert source["EIV.csv"]["sha256"]==EXPECTED,"EIV snapshot mismatch"
    return source
def read(f,encoding="utf-8-sig"):
    with (OUT/f).open(encoding=encoding,newline="") as h:return list(csv.DictReader(h))
def name(v):return " ".join(str(v or "").split()).casefold()
def numeric(v):
    try:
        x=float(v)
        return x if math.isfinite(x) else None
    except (ValueError,TypeError):return None
def rank(x):
    return [1+sum(z<v for z in x)+(sum(z==v for z in x)-1)/2 for v in x]
def rho(x,y):
    if len(x)<3 or len(set(x))<2 or len(set(y))<2:return None
    return statistics.correlation(rank(x),rank(y))
def main():
    source=get()
    eiv=read("EIV.csv","latin1")
    index=list(eiv[0])[0]
    assert "MOIST" in eiv[0],list(eiv[0])
    ev=defaultdict(set)
    for r in eiv:
        v=numeric(r["MOIST"])
        if v is not None:ev[name(r[index])].add(v)
    traits=read("traits.csv")
    alias=defaultdict(set);family={}
    for r in traits:
        accepted=name(r["plant_species"])
        for k in ("plant_species","old_name"):
            if name(r[k]):alias[name(r[k])].add(accepted)
        family[accepted]=r["plant_family"]
    raw=read("literature.csv")
    # source-name and authors' accepted-name exact match only. Conflicting numerical values withheld.
    def assign(sp):
        sp=name(sp);a=alias.get(sp,{sp})
        if len(a)!=1:return None,None
        accepted=next(iter(a))
        vals=ev.get(sp,set())|ev.get(accepted,set())
        return accepted,next(iter(vals)) if len(vals)==1 else None
    species={}
    groups=defaultdict(lambda:defaultdict(list))
    fields=["study_ID","country","Site_period","year_start","year_end","month_start","month_end","coordinates_lat","coordinates_lon","plant_species","plant_cultivar","additional_treatment","treatment_effectiveness_metric","effectiveness_units"]
    excluded=Counter()
    for r in raw:
        if name(r.get("exclude"))!="n":excluded["not_explicitly_included"]+=1;continue
        n=numeric(r["sample_size"]);v=numeric(r["effectiveness_value"])
        if n is None or n<=1 or v is None or v<0:excluded["invalid_n_or_mean"]+=1;continue
        sp,m=assign(r["plant_species"])
        if sp is None:excluded["ambiguous_taxon"]+=1;continue
        species[sp]=m
        metric=name(r["treatment_effectiveness_metric"])
        if metric not in {"seed set","fruit set"}:continue
        t=name(r["treatment_condition"])
        if t not in {"day pollination","night pollination","open pollination"}:continue
        key=tuple(r[k] for k in fields)
        groups[key][t].append({"v":v,"n":n,"sp":sp,"m":m})
    rows=[];skip=Counter()
    for key,arms in groups.items():
        info=dict(zip(fields,key))
        for comparison,t1,t2 in [("day_vs_open","day pollination","open pollination"),("night_vs_day","night pollination","day pollination")]:
            if not(t1 in arms and t2 in arms):continue
            if len(arms[t1])!=1 or len(arms[t2])!=1:skip[comparison+"_nonunique_arms"]+=1;continue
            a,b=arms[t1][0],arms[t2][0]
            if b["v"]<=0:skip[comparison+"_zero_denominator"]+=1;continue
            if a["sp"]!=b["sp"] or a["m"]!=b["m"]:raise ValueError("inconsistent name resolution")
            if comparison=="day_vs_open":
                val=1-a["v"]/b["v"] # gap, open denominator
            else:val=a["v"]/b["v"] # night:day
            rows.append(dict(**info,accepted=a["sp"],family=family.get(a["sp"],""),moist=a["m"],comparison=comparison,arm1=a["v"],arm2=b["v"],value=val))
    reports=[]
    for metric in ("seed set","fruit set"):
        for comparison in ("day_vs_open","night_vs_day"):
            rr=[r for r in rows if r["comparison"]==comparison and name(r["treatment_effectiveness_metric"])==metric]
            known=[r for r in rr if r["moist"] is not None]
            # Equal weight per study within species, then species equally.
            st=defaultdict(list)
            for r in known:st[r["accepted"],r["study_ID"]].append(r["value"])
            ss=defaultdict(list)
            for (sp,study),vv in st.items():ss[sp].append(statistics.median(vv))
            pp=[{"species":sp,"family":family.get(sp,""),"moist":species[sp],"value":statistics.median(vv),"studies":len(vv)} for sp,vv in sorted(ss.items())]
            wet=[x for x in pp if x["moist"]>7];other=[x for x in pp if x["moist"]<=7]
            reports.append(dict(metric=metric,comparison=comparison,eligible_arm_pairs=len(rr),eligible_species=len({r["accepted"] for r in rr}),known_pairs=len(known),known_studies=len({r["study_ID"] for r in known}),known_species=len(pp),wet_species=len(wet),other_species=len(other),wet_median=statistics.median([x["value"] for x in wet]) if wet else None,other_median=statistics.median([x["value"] for x in other]) if other else None,rho=rho([x["moist"] for x in pp],[x["value"] for x in pp]),plants=pp))
    out=dict(sources=source,source_rows=len(raw),trait_rows=len(traits),eligible_name_count=len(species),eiv_matched=sum(x is not None for x in species.values()),exclusions=dict(excluded),skipped_pairs=dict(skip),reports=reports,limits="Descriptive conservative arm matching, not reproduction of authors' final SMD analyses. Exact EIV Europe taxon affinity, not measured site moisture. No geographic restriction of native or experimental sites yet. Multiple endpoints separated; no sampling-variance inference; zero denominators excluded; missing indicator unknown. No ALAN manipulation. Small coverage or phylogenetic confounding precludes causal interpretation.")
    (OUT/"summary.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
    if rows:
        with (OUT/"arm_pairs.csv").open("w",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("DIEL_GLOBAL_SCREEN "+json.dumps(out,ensure_ascii=False))
if __name__=="__main__":main()
