"""Join same-programme night/day networks to four-access pollen contrasts.
Weights are published network weights, not pollen deposition or comparable absolute flux.
"""
import csv, hashlib, json, math, statistics
from collections import Counter, defaultdict
from pathlib import Path
from openpyxl import load_workbook

OUT=Path("teng_inventory")
SOURCE=OUT/"raw/DATA.xlsx"
EXPECTED="54e6a184524ca75bc0119ced5c9094056f1181f3a76af1eca456a87e6caa8930"
def clean(v):
    return "" if v is None else " ".join(str(v).split())
def norm(v):return clean(v).casefold()
def ranks(a):
    idx=sorted(range(len(a)),key=lambda i:a[i])
    r=[0.]*len(a);j=0
    while j<len(idx):
        k=j+1
        while k<len(idx) and a[idx[k]]==a[idx[j]]:k+=1
        for i in idx[j:k]:r[i]=(j+k+1)/2
        j=k
    return r
def rho(x,y):
    if len(x)<3 or len(set(x))<2 or len(set(y))<2:return None
    return statistics.correlation(ranks(x),ranks(y))
def jaccard(x,y):
    return len(x&y)/len(x|y) if x|y else None
def taxon_table(wb):
    ws=wb["Pollinators"];rows=list(ws.iter_rows(values_only=True))
    head=[norm(x) for x in rows[1]]
    fields={k:head.index(k) for k in ("species","functional group","order","family","aperture")}
    taxa=defaultdict(list)
    for row in rows[2:]:
        d={k:clean(row[i]) for k,i in fields.items()}
        if d["species"]:taxa[norm(d["species"])].append(d)
    return taxa
def plant_table(wb):
    ws=wb["Plants"]; rows=list(ws.iter_rows(values_only=True))
    head=[norm(x) for x in rows[1]]
    col=head.index("species")
    return {norm(r[col]):clean(r[col]) for r in rows[2:] if clean(r[col])}
def matrix(wb,name,plants,taxa):
    ws=wb[name];rows=list(ws.iter_rows(values_only=True))
    header=rows[0]
    # Only first contiguous matrix; later sheets may contain different versions.
    indices=[(i,norm(v),clean(v)) for i,v in enumerate(header[1:],1) if clean(v)]
    dup={k:v for k,v in Counter(x[1] for x in indices).items() if v>1}
    print("MATRIX_HEADER_DUPLICATES",name,json.dumps(dup,ensure_ascii=False))
    edges=[];seen=set();stopped=None;plant_names={};unmapped_plants=[]
    for rn,row in enumerate(rows[1:],2):
        source_name=clean(row[0])
        p=norm(source_name)
        # A question-mark taxon may be an unresolved plant label, not a block boundary.
        # Only a nonempty contiguous numeric matrix row qualifies.
        vals=[row[i] for i,_,_ in indices if i<len(row) and clean(row[i])]
        try:
            numeric=bool(vals) and all(math.isfinite(float(v)) and float(v)>=0 for v in vals)
        except (ValueError,TypeError):
            numeric=False
        if not p or not numeric or p in seen:
            stopped={"row":rn,"first_cell":source_name,"reason":"blank, nonnumeric matrix row or repeated plant label"}
            break
        seen.add(p)
        plant_name=plants.get(p,source_name)
        if p not in plants:
            unmapped_plants.append({"row":rn,"name":source_name,"candidate_without_question":plants.get(p.rstrip("?").strip())})
        plant_names[p]=plant_name
        for i,s,sp in indices:
            v=row[i] if i<len(row) else None
            if v is None or clean(v)=="":continue
            q=float(v)
            assert math.isfinite(q) and q>=0,(name,rn,sp,v)
            if q==0:continue
            matches=taxa.get(s,[])
            if len(matches)==1:
                tax=matches[0]
            elif matches and all(norm(m["order"])==norm(matches[0]["order"]) and norm(m["functional group"])==norm(matches[0]["functional group"]) and norm(m["family"])==norm(matches[0]["family"]) for m in matches):
                tax=matches[0]
            else:tax={"order":"unresolved","family":"unresolved","functional group":"unresolved","aperture":"unresolved"}
            edges.append(dict(period=name,plant=plant_name,pollinator=sp,taxon_key=(s if s not in dup else f"{name}:col{i+1}:{s}"),weight=q,order=tax["order"],family=tax["family"],guild=tax["functional group"],aperture=tax["aperture"],taxon_match_count=len(matches),row=rn,column=i+1))
    return edges,{"header_taxa":len(indices),"plant_rows":len(seen),"nonzero_edges":len(edges),"active_plants":len({e["plant"] for e in edges}),"active_taxa":len({e["taxon_key"] for e in edges}),"duplicate_headers":dup,"unresolved_edges":sum(e["order"]=="unresolved" for e in edges),"stopped":stopped,"matrix_plant_names":sorted(plant_names.values()),"unmapped_plant_rows":unmapped_plants,"unresolved_taxa":sorted({e["pollinator"] for e in edges if e["order"]=="unresolved"})}
def share(es,key,level):
    denom=sum(e["weight"] for e in es)
    return sum(e["weight"] for e in es if norm(e[key])==level)/denom if denom else None
def comp(es,key):
    weights=defaultdict(float)
    for e in es:weights[e[key] or "unresolved"]+=e["weight"]
    total=sum(weights.values())
    return {k:v/total for k,v in sorted(weights.items())} if total else {}
def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==EXPECTED
    wb=load_workbook(SOURCE,read_only=True,data_only=True)
    taxa=taxon_table(wb);plants=plant_table(wb)
    day,da=matrix(wb,"Diurnal_network",plants,taxa);night,na=matrix(wb,"Nocturnal_network",plants,taxa)
    wb.close()
    dset={(norm(e["plant"]),e["taxon_key"]) for e in day};nset={(norm(e["plant"]),e["taxon_key"]) for e in night}
    combined={"day":len(dset),"night":len(nset),"shared":len(dset&nset),"night_only":len(nset-dset),"union":len(dset|nset)}
    # Gate any association on reproducing previously published network edge totals.
    network_valid=(combined=={"day":582,"night":96,"shared":13,"night_only":83,"union":665})
    # Even if cross-period identity is ambiguous, within-period moth and fly shares are usable when cell counts reproduce published totals.
    within_period_valid=(len(day)==582 and len(night)==96 and da["active_plants"]==41 and na["active_plants"]==18)
    access=json.loads((OUT/"access_summary.json").read_text())
    g={norm(x["plant"]):x for x in access["contrasts"] if x["endpoint"]=="germinated"}
    s={norm(x["plant"]):x for x in access["sensitivity"] if x["endpoint"]=="germinated" and x["scheme"]=="equal_id_excluding_identity_errors"}
    by=defaultdict(list)
    for e in day+night:by[norm(e["plant"]),e["period"]].append(e)
    result=[]
    for p,x in sorted(g.items()):
        de=by[p,"Diurnal_network"];ne=by[p,"Nocturnal_network"]
        dt={e["taxon_key"] for e in de};nt={e["taxon_key"] for e in ne}
        dg={norm(e["guild"]) for e in de if norm(e["guild"]) not in {"","unresolved"}};ng={norm(e["guild"]) for e in ne if norm(e["guild"]) not in {"","unresolved"}}
        z={"plant":x["plant"],"night_exclusion_germination_gap":x["night_removal_relative_to_open"],"sensitivity_gap":s.get(p,{}).get("night_removal_relative_to_open"),"day_degree":len(dt),"night_degree":len(nt),"night_only_degree":len(nt-dt),"shared_degree":len(nt&dt),"taxon_jaccard":jaccard(dt,nt),"guild_jaccard":jaccard(dg,ng),"night_moth_order_share":share(ne,"order","lepidoptera"),"night_diptera_order_share":share(ne,"order","diptera"),"day_order_shares":comp(de,"order"),"night_order_shares":comp(ne,"order"),"day_guild_shares":comp(de,"guild"),"night_guild_shares":comp(ne,"guild"),"night_taxa":[{k:e[k] for k in ("pollinator","taxon_key","order","family","guild","weight","aperture")} for e in sorted(ne,key=lambda e:-e["weight"])]}
        result.append(z)
    assoc=[]
    if within_period_valid:
        for xkey in ("day_degree","night_degree","night_only_degree","taxon_jaccard","guild_jaccard","night_moth_order_share","night_diptera_order_share"):
            if not network_valid and xkey in ("night_only_degree","taxon_jaccard"):continue
            for ykey in ("night_exclusion_germination_gap","sensitivity_gap"):
                r=[e for e in result if e["night_degree"]>0 and e[xkey] is not None and e[ykey] is not None]
                xy=lambda rr:rho([x[xkey] for x in rr],[x[ykey] for x in rr])
                loo=[xy(r[:i]+r[i+1:]) for i in range(len(r))]
                vals=[v for v in loo if v is not None]
                assoc.append(dict(x=xkey,y=ykey,n=len(r),rho=xy(r),loo_min=min(vals) if vals else None,loo_max=max(vals) if vals else None))
    report={"source_sha256":EXPECTED,"day_matrix_audit":da,"night_matrix_audit":na,"network_counts":combined,"published_edge_totals_reproduced":network_valid,"within_period_totals_reproduced":within_period_valid,"plant_join":result,"descriptive_rank_associations":assoc,"limitations":"Night light-trap pollen and day visits/pollen are different observation methods. Weights normalized within each plant-period; no comparison of absolute period flux. A detected taxon is not a confirmed effective pollinator or exclusive night activity. No missing night link assigned biological absence; descriptive associations only in plants with recorded night links, no p values. Not a light manipulation or predator experiment."}
    (OUT/"network_compensation.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
    with (OUT/"network_edges.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list((day+night)[0]));w.writeheader();w.writerows(day+night)
    print("NETWORK_COMPENSATION "+json.dumps(report,ensure_ascii=False))
if __name__=="__main__":main()
