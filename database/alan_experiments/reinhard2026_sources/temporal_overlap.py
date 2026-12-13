"""Descriptive time-bin co-attraction, not predator-prey encounter or natural emergence."""
import csv, hashlib, json, math, statistics
from pathlib import Path
from collections import defaultdict, Counter
from datetime import datetime
ROOT=Path("reinhard_inventory")
SHA={"Lighttraps_wide.csv":"fb12abed3ad756e46dab21bf9d6a9c173b153ff279bf5e0e847dd91525fbb599","Roadlights_wide.csv":"0b67afc4e2fc1da0a0f6a5add0add4bce9b41c29867460c4133e902dd3dc1965","Lighttraps_long.csv":"c18616e2d751fb62e5a7747bcd8fcca8c4a7bcd4bb62572f785e8775afacb45b","Roadlights_long.csv":"ab79bc2909fd8002a5525c15af2b7b5ee6d7701727ec8270142d4d03c6b48c1e"}
TAXA=["Auchenorrhyncha","Brachycera","Coleoptera.","Ephemeroptera","Hemiptera","Heteroptera","Hymenoptera","Lepidoptera","Megaloptera","Nematocera","Psocoptera","Sternorrhyncha","Thysanoptera","Trichoptera"]
TARGETS={"Lepidoptera":["Lepidoptera"],"Ephemeroptera":["Ephemeroptera"],"Trichoptera":["Trichoptera"],"aquatic_ETM_proxy":["Ephemeroptera","Trichoptera","Megaloptera"],"Nematocera_mixed":["Nematocera"],"all_insects":TAXA}
INTERVALS=list(range(1,6))
HOURS={1:2,2:2,3:2,4:2,5:2.5}
MID={1:1,2:3,3:5,4:7,5:9.25} # hours since 19:30, nominal intervals
def read(n):
    p=ROOT/n;assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA[n],n
    with p.open(encoding="utf-8-sig",newline="") as f:
        d=csv.Sniffer().sniff(f.read(4096),delimiters=";,\t");f.seek(0);return list(csv.DictReader(f,dialect=d))
def key(r):return (r["date"],r["ID"],int(r["interval"]))
def count(v):
    x=float(v);assert math.isfinite(x) and x>=0 and x==int(x),v
    return int(x)
def treatment(r):
    if r["treatment"].startswith("1."):return "UV"
    if "HPS" in r["treatment"]:return "HPS"
    if "Shielded" in r["treatment"]:return "shielded_LED"
    raise ValueError(r["treatment"])
def target(r,t):return sum(r[x] for x in TARGETS[t])
def unitcheck(wide,long):
    keys=[key(r) for r in wide];assert len(keys)==len(set(keys)),"duplicate wide sampling key"
    l=defaultdict(Counter)
    for r in long:
        t=r["taxon"].strip()
        if t=="empty":
            assert count(r["count"])==0
            l[key(r)]
            continue
        if t=="Coleoptera":t="Coleoptera."
        assert t in TAXA,t
        l[key(r)][t]+=count(r["count"])
    diffs=[]
    for r in wide:
        for t in TAXA:
            if count(r[t])!=l[key(r)][t]:diffs.append((key(r),t,count(r[t]),l[key(r)][t]))
    assert set(l)==set(keys),(len(l),len(keys))
    assert not diffs,diffs[:10]
    return {"unique_wide_events":len(keys),"long_rows":len(long),"taxon_cell_differences":len(diffs)}
def prop(vals):
    den=sum(vals);return [x/den for x in vals] if den else None
def overlap(a,b):
    return sum(min(x,y) for x,y in zip(a,b)) if a is not None and b is not None else None
def profile(rows):
    n=[sum(r["interval"]==i for r in rows) for i in INTERVALS]
    out={}
    for t in TARGETS:
        sums=[sum(target(r,t) for r in rows if r["interval"]==i) for i in INTERVALS]
        rate=[v/(k*HOURS[i]) if k else None for i,(v,k) in enumerate(zip(sums,n),1)]
        # Rate profile is a standardized five-bin activity shape, not raw fraction caught.
        p=prop(rate) if all(v is not None for v in rate) else None
        out[t]={"counts":sums,"total":sum(sums),"raw_share":prop(sums),"rate_per_nominal_trap_hour":rate,"rate_share":p,"rate_centroid_hours_since_1930":sum(v*MID[i] for i,v in enumerate(p,1)) if p is not None else None}
    return {"effort_events":n,"total_events":len(rows),"dates":len({r["date"] for r in rows}),"traps":len({r["ID"] for r in rows}),"taxa":out,"overlap_with_lepidoptera":{t:overlap(out[t]["rate_share"],out["Lepidoptera"]["rate_share"]) for t in TARGETS if t not in {"Lepidoptera","all_insects"}}}
def complete_groups(rows):
    by=defaultdict(list)
    for r in rows:by[r["date"],r["ID"]].append(r)
    return [rr for rr in by.values() if {r["interval"] for r in rr}==set(INTERVALS)]
def same_trap_night(groups):
    out={}
    for t in TARGETS:
        if t in {"Lepidoptera","all_insects"}:continue
        vals=[];bydate=defaultdict(list)
        for rr in groups:
            p=profile(rr)
            v=p["overlap_with_lepidoptera"][t]
            if v is not None:
                vals.append(v);bydate[rr[0]["date"]].append(v)
        date_equal=[statistics.median(v) for v in bydate.values()]
        out[t]={"complete_trap_nights":len(groups),"both_positive_trap_nights":len(vals),"dates_with_both_positive":len(bydate),"median_overlap_equal_date":statistics.median(date_equal) if date_equal else None,"median_overlap_trap_night":statistics.median(vals) if vals else None,"min":min(vals) if vals else None,"max":max(vals) if vals else None}
    return out
def main():
    data=[];audit={}
    for k in ["Lighttraps","Roadlights"]:
        w,l=read(k+"_wide.csv"),read(k+"_long.csv")
        audit[k]=unitcheck(w,l)
        for r in w:
            date=datetime.strptime(r["date"],"%y%m%d")
            x={"date":r["date"],"ID":r["ID"],"interval":int(r["interval"]),"treatment":treatment(r),"actual_year":date.year}
            x.update({t:count(r[t]) for t in TAXA})
            assert sum(x[t] for t in TAXA)==count(r["abundance"]),key(r)
            # Derived date3 is not used; it demonstrably mis-parses YYMMDD in source.
            data.append(x)
        audit[k]["date3_mismatches"]=sum(r["date3"]!=datetime.strptime(r["date"],"%y%m%d").strftime("%Y-%m-%d") for r in w)
    by=defaultdict(list)
    for r in data:by[r["treatment"]].append(r)
    results={}
    for k,rows in by.items():
        complete=complete_groups(rows)
        rr=[r for g in complete for r in g]
        results[k]={"all":profile(rows),"complete_trap_nights":len(complete),"complete":profile(rr),"same_trap_night":same_trap_night(complete)}
    # Match calendar date x time bin across road-light groups; compare mean counts per trap hour.
    road=defaultdict(lambda:defaultdict(list))
    for r in data:
        if r["treatment"]!="UV":road[r["date"],r["interval"]][r["treatment"]].append(r)
    contrasts={}
    for t in TARGETS:
        binrows=[];bydate=defaultdict(list)
        for (date,i),g in sorted(road.items()):
            if set(g)!={"HPS","shielded_LED"}:continue
            a,b=[statistics.mean(target(r,t)/HOURS[i] for r in g[k]) for k in ["HPS","shielded_LED"]]
            binrows.append({"date":date,"interval":i,"HPS":a,"shielded_LED":b,"n_HPS":len(g["HPS"]),"n_LED":len(g["shielded_LED"])})
            bydate[date].append((a,b))
        # Equal date mean of interval means; not treatment-randomized effects.
        ds=[(statistics.mean(a for a,b in rr),statistics.mean(b for a,b in rr)) for rr in bydate.values()]
        a,b=[statistics.mean(x[i] for x in ds) for i in [0,1]]
        ratios={}
        for i in INTERVALS:
            rr=[r for r in binrows if r["interval"]==i]
            aa,bb=[statistics.mean(r[k] for r in rr) for k in ["HPS","shielded_LED"]] if rr else [None,None]
            ratios[str(i)]={"matched_dates":len(rr),"HPS_mean_rate":aa,"LED_mean_rate":bb,"LED_HPS_ratio":bb/aa if aa else None}
        contrasts[t]={"paired_date_intervals":len(binrows),"dates":len(ds),"equal_date_HPS_mean_rate":a,"equal_date_LED_mean_rate":b,"LED_HPS_ratio":b/a if a else None,"interval_ratios":ratios}
    out={"source_doi":"10.6084/m9.figshare.29436527.v1","source_sha256":SHA,"audit":audit,"profiles":results,"road_matched_date_interval":contrasts,"limits":"Single lake-edge programme; light-attraction traps only, no dark control, no emergence trap, verified predator, pollination or diet endpoint. HPS and shielded LED differ jointly in geometry/spectrum and locations; fixed 3 luminaires per arm, not 293 independent replicates. Counts in nominal duration bins; rate share is an equal-bin shape comparison. Complete trap-nights conditional on observed coverage, and both-positive overlap conditional on detection. Nematocera includes non-aquatic taxa; ETM is aquatic-immature order proxy; Lepidoptera not necessarily pollinators. No date3 or derived sunset used; no p-values or causal inference."}
    (ROOT/"temporal_overlap.json").write_text(json.dumps(out,indent=2))
    print("TEMPORAL_OVERLAP "+json.dumps(out))
if __name__=="__main__":main()
