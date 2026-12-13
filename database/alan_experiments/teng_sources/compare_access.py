"""Descriptive plant-by-access pollen contrasts, not independent replicate inference."""
import csv, hashlib, json, math, statistics
from collections import Counter, defaultdict
from pathlib import Path
from openpyxl import load_workbook

OUT=Path("teng_inventory")
SOURCE=OUT/"raw/DATA.xlsx"
EXPECTED="54e6a184524ca75bc0119ced5c9094056f1181f3a76af1eca456a87e6caa8930"
def clean(s):return " ".join(str(s).strip().split())
def num(x):
    if x is None or x=="": return None
    v=float(x)
    if not math.isfinite(v) or v<0 or v!=int(v):raise ValueError(f"invalid count {x}")
    return int(v)
def mean(x):
    return statistics.mean(x) if x else None
def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==EXPECTED,"source version changed"
    wb=load_workbook(SOURCE,read_only=True,data_only=True)
    it=wb["nine_species_four_treatments"].iter_rows(values_only=True)
    header=next(it)
    assert tuple(header[:6])==("plant","trt","plant","pollen_germination","pollen_ungermination","pollen_deposition"), header
    rows=[]
    for rn,r in enumerate(it,2):
        if not any(v is not None for v in r):continue
        if not r[0] or not r[1]:raise ValueError((rn,r))
        p,t=clean(r[0]),clean(r[1]).casefold()
        ids="" if r[2] is None else clean(r[2])
        germ,ungerm,dep=map(num,r[3:6])
        rows.append(dict(source_row=rn,plant=p,treatment=t,source_plant_id=ids,germinated=germ,ungerminated=ungerm,deposited=dep))
    wb.close()
    groups=defaultdict(list)
    for x in rows:groups[x["plant"],x["treatment"]].append(x)
    treatments=sorted({x["treatment"] for x in rows})
    identity_errors=[r["source_row"] for r in rows if None not in (r["germinated"],r["ungerminated"],r["deposited"]) and r["germinated"]+r["ungerminated"]!=r["deposited"]]
    summary=[]
    for (p,t),rr in sorted(groups.items()):
        d=dict(plant=p,treatment=t,rows=len(rr),distinct_nonblank_ids=len({x["source_plant_id"] for x in rr if x["source_plant_id"]}),blank_ids=sum(not x["source_plant_id"] for x in rr))
        for key in ["deposited","germinated","ungerminated"]:
            vals=[x[key] for x in rr if x[key] is not None]
            d[key+"_n"]=len(vals);d[key+"_mean"]=mean(vals);d[key+"_zero"]=vals.count(0);d[key+"_sd"]=statistics.stdev(vals) if len(vals)>1 else None
        summary.append(d)
    # Identify treatment labels only when unambiguous.
    aliases={"autogamy":"A","control":"O","open":"O","open pollination":"O","diurnal":"D","day":"D","daytime":"D","nocturnal":"N","night":"N","nighttime":"N"}
    mapped=defaultdict(dict)
    for s in summary:
        role=aliases.get(s["treatment"])
        if role:
            assert role not in mapped[s["plant"]],"duplicate treatment alias"
            mapped[s["plant"]][role]=s
    contrasts=[]
    for p,gg in sorted(mapped.items()):
        if set(gg)!={"A","D","N","O"}:continue
        for key in ["deposited","germinated"]:
            a,d,n,o=(gg[t][key+"_mean"] for t in ["A","D","N","O"])
            if None in (a,d,n,o):continue
            contrasts.append(dict(plant=p,endpoint=key,A=a,D=d,N=n,O=o,day_increment=d-a,night_increment=n-a,open_minus_day=o-d,open_minus_night=o-n,additive_expected=d+n-a,additivity_residual=o-(d+n-a),night_removal_relative_to_open=(o-d)/o if o>0 else None,night_removal_fraction_of_open_increment=(o-d)/(o-a) if o>a else None))
    # These are group means, not paired IDs or exact per-plant causal effects.
    out={"source_sha256":EXPECTED,"source_rows":len(rows),"plants":len({r["plant"] for r in rows}),"treatments":treatments,"group_count":len(groups),"count_identity_error_rows":identity_errors,"missing_values":{k:sum(r[k] is None for r in rows) for k in ("deposited","germinated","ungerminated")},"group_summary":summary,"contrasts":contrasts,"limitations":"No SE, p-value, or independence inferred from row count; ID uniqueness audited within groups but cross-treatment matching is not assumed. No ALAN manipulation, no seed set or moisture moderator. Contrast of group means only; open-day is observed difference, not pure night contribution under interactions."}
    # Sensitivity: repeated labels within an arm are not necessarily true replicates.
    # Equal-ID weighting is a descriptive alternative only; no pairing across arms.
    sensitivity=[]
    for scheme in ("exclude_identity_errors","equal_id_excluding_identity_errors"):
        per_group=defaultdict(lambda: defaultdict(list))
        for x in rows:
            if x["source_row"] in identity_errors:continue
            ident=x["source_plant_id"] if scheme.startswith("equal_id") and x["source_plant_id"] else str(x["source_row"])
            per_group[x["plant"],x["treatment"]][ident].append(x)
        means={}
        for (p,t),ids in per_group.items():
            for key in ("deposited","germinated"):
                mm=[mean([r[key] for r in rr if r[key] is not None]) for rr in ids.values()]
                means[p,t,key]=mean([v for v in mm if v is not None])
        for p in sorted(mapped):
            if set(mapped[p])!={"A","D","N","O"}:continue
            for key in ("deposited","germinated"):
                ts={role:s["treatment"] for role,s in mapped[p].items()}
                a,d,n,o=[means[p,ts[role],key] for role in ("A","D","N","O")]
                sensitivity.append(dict(scheme=scheme,plant=p,endpoint=key,A=a,D=d,N=n,O=o,night_removal_relative_to_open=(o-d)/o if o>0 else None,additivity_residual=o-(d+n-a)))
    out["sensitivity"]=sensitivity
    out["identity_error_details"]=[r for r in rows if r["source_row"] in identity_errors]
    (OUT/"access_summary.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
    for name,data in [("access_rows.csv",rows),("access_group_summary.csv",summary),("access_contrasts.csv",contrasts)]:
        if data:
            with (OUT/name).open("w",encoding="utf-8",newline="") as f:
                w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    print("ACCESS_SUMMARY "+json.dumps(out,ensure_ascii=False))
if __name__=="__main__":main()
