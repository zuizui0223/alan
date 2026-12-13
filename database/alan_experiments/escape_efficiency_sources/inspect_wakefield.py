import hashlib, json
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
p=Path("escape_sources/wakefield_rsos150291supp2.xlsx")
assert p.is_file()
w=load_workbook(p,read_only=True,data_only=True)
out={"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"sheets":[]}
for s in w.worksheets:
    rows=[list(r) for r in s.iter_rows(values_only=True) if any(v is not None for v in r)]
    cols=max((len(r) for r in rows),default=0)
    out["sheets"].append({"sheet":s.title,"nonempty_rows":len(rows),"columns":cols,"preview":rows[:10],"counts":[{"column":i+1,"values":dict(Counter(str(r[i]) for r in rows if len(r)>i).most_common(30))} for i in range(min(cols,40)) if len({str(r[i]) for r in rows if len(r)>i})<40]})
w.close()
Path("escape_sources/wakefield_schema.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str))
print("WAKEFIELD_SCHEMA "+json.dumps(out,ensure_ascii=False,default=str))


# Source-defined inclusion flags, not reconstruction from rounded figure percentages.
import statistics, math, itertools, csv
from collections import defaultdict
assert hashlib.sha256(p.read_bytes()).hexdigest()=="070afe59b46ea77a43c2a83ce034684f40d728950104346c1d1ae02868f314b1"
w=load_workbook(p,read_only=True,data_only=True)
it=w["Y1ResultsLunar"].iter_rows(values_only=True)
head=next(it)
rows=[dict(zip(head,r)) for r in it if r[0] is not None]
w.close()
assert len(rows)==151
groups={1:"control",2:"bat",3:"LED",4:"LED_bat"}
assert all((r["Light"],r["Bat"])=={1:(0,0),2:(0,1),3:(1,0),4:(1,1)}[r["Treatment"]] for r in rows)
def s(v):return str(v or "").strip().casefold()
def included(r):return s(r["Use"])=="y" and r["Powerdives"] in (0,1) and r["Responded"] in (0,1)
selected=[r for r in rows if included(r)]
assert len(selected)==94
def summarize(rr):
    return {"n":len(rr),"powerdives":sum(r["Powerdives"] for r in rr),"any_response":sum(r["Responded"] for r in rr),
            "powerdive_rate":statistics.mean(r["Powerdives"] for r in rr) if rr else None,
            "any_response_rate":statistics.mean(r["Responded"] for r in rr) if rr else None}
def arms(rr):
    return {groups[t]:summarize([r for r in rr if r["Treatment"]==t]) for t in groups}
main=arms(selected)
assert [(main[g]["n"],main[g]["powerdives"]) for g in groups.values()]==[(14,2),(15,9),(27,1),(38,9)]
assert [(main[g]["n"],main[g]["any_response"]) for g in groups.values()]==[(14,6),(15,13),(27,10),(38,22)]
site_nights=defaultdict(list)
for r in rows:site_nights[r["Site"],str(r["Date"]),r["Treatment"]].append(r)
assert len(site_nights)==16
assert len({k[0] for k in site_nights})==4
assert all(len({k[1] for k in site_nights if k[0]==site and k[2]==t})==1 for site in sorted({r["Site"] for r in rows}) for t in groups)
def comparisons(rr):
    bysite={site:arms([r for r in rr if r["Site"]==site]) for site in sorted({r["Site"] for r in rows})}
    res={}
    for endpoint in ("powerdive_rate","any_response_rate"):
        ds=[];inter=[]
        for site,a in bysite.items():
            if all(a[x][endpoint] is not None for x in ("bat","LED_bat")):
                ds.append({"site":site,"LED_minus_dark":a["LED_bat"][endpoint]-a["bat"][endpoint]})
            if all(a[x][endpoint] is not None for x in groups.values()):
                inter.append({"site":site,"difference_in_differences":(a["LED_bat"][endpoint]-a["LED"][endpoint])-(a["bat"][endpoint]-a["control"][endpoint])})
        vals=[x["LED_minus_dark"] for x in ds]
        vi=[x["difference_in_differences"] for x in inter]
        loo=[statistics.mean(vals[:i]+vals[i+1:]) for i in range(len(vals))] if len(vals)>1 else []
        res[endpoint]={"site_differences":ds,"equal_site_mean":statistics.mean(vals) if vals else None,"loo_means":loo,
            "factorial_site_differences":inter,"equal_site_factorial_mean":statistics.mean(vi) if vi else None}
    return {"site_arms":bysite,"contrasts":res}
strict=[r for r in selected if s(r["Presence of wild bats"])=="none"]
# Use-y but ambiguous responses are retained for worst/best-case bounds on the
# individual pooled proportions. No inference of missing responses.
amb={}
for t,g in groups.items():
    yes=[r for r in rows if r["Treatment"]==t and s(r["Use"])=="y"]
    known=[r for r in yes if included(r)]
    unknown=len(yes)-len(known)
    n=len(yes);k=sum(r["Powerdives"] for r in known)
    amb[g]={"n_flag_y":n,"ambiguous":unknown,"powerdive_min":k/n,"powerdive_max":(k+unknown)/n}
# Fixed model-based sensitivity, not actual predation estimates.
pd=main["bat"]["powerdive_rate"];pl=main["LED_bat"]["powerdive_rate"]
scenario=[{"efficacy":e,"capture_given_attack_multiplier":(1-e*pl)/(1-e*pd),"encounter_ratio_threshold":(1-e*pd)/(1-e*pl)} for e in (0,.25,.5,.75,1)]
report={"source_sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"raw_n":len(rows),"use_y":sum(s(r["Use"])=="y" for r in rows),"included_n":len(selected),"n_nights":len(site_nights),"n_sites":4,
"pooled":main,"site_nights":[{"site":site,"date":date,"treatment":groups[t],"raw":len(rr),**summarize([r for r in rr if included(r)])} for (site,date,t),rr in sorted(site_nights.items())],
"main":comparisons(selected),"strict_no_wild_bats":{"pooled":arms(strict),**comparisons(strict)},
"ambiguous_bounds":amb,"pooled_powerdive_rr":pl/pd,"pooled_powerdive_difference":pl-pd,"scenario":scenario,
"limitations":"One treatment per site-night, one night per treatment in each of four sites; pooled individual counts are not independent light allocations. Site-equal paired and factorial contrasts descriptive; no refit or new significance claim. Source flags used; strict no-wild-bat analysis is sensitivity, not paper inclusion. Unknown reactions bounded rather than imputed. Playback measures behaviour, not attack success or mortality. Sites are field-woodland boundaries, not confirmed waterside. Scenario assumes equal baseline conditional capture probability and fixed efficacy and other attack processes."}
Path("escape_sources/wakefield_analysis.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
print("WAKEFIELD_ANALYSIS "+json.dumps(report,ensure_ascii=False))
