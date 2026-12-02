"""Read public Pladias plant height ranges for the frozen wet cohort.
Use exact account names; never replace missing heights with zero.
Do not publish individual Pladias trait data. Aggregate results only.
"""
import argparse, collections as C, csv, gzip, hashlib, io, json, math, random, re, statistics as S, time, urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from bs4 import BeautifulSoup

ROOT=Path(__file__).resolve().parents[3]
WET="results/all_species_forest/wet_reproduction/species.csv"
MOIST="results/all_species_forest/decline_traits/moisture_evidence.csv.gz"
HASHES={WET:"c603e16c96f5ee90d06df05205836dba9d206198",MOIST:"72ee46c92794d4bb70069b043e0afd3f349c09d4"}
URL="https://pladias.cz/en/download/features"
def read(path):
    b=(ROOT/path).read_bytes()
    assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==HASHES[path],path
    if path.endswith(".gz"):b=gzip.decompress(b)
    return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"))))
def request(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN academic trait reproducibility audit; noncommercial research","Accept":"text/html,*/*"})
    with urllib.request.urlopen(req,timeout=20) as r:
        return r.read(4_000_001)
def get_height(r):
    try:
        b=request(r["url"])
        p=BeautifulSoup(b,"html.parser")
        titles=[x.get_text(" ",strip=True) for x in p.select("h1")]
        if r["account_name"] not in titles: return {"sp":r["sp"],"status":"name_mismatch"}
        fields={}
        for tag in p.select("span.font-italic"):
            key=tag.get_text(" ",strip=True)
            if key and tag.parent.b:
                fields[key]=" ".join(tag.parent.b.stripped_strings)
        label=next((k for k in fields if k.strip(": ").lower()=="height"),None)
        if label is None: return {"sp":r["sp"],"status":"height_field_absent","field_names":sorted(fields)[:20]}
        value=fields[label].strip().replace(",",".").replace("\u2212","-")
        m=re.fullmatch(r"(\d+(?:\.\d+)?)\s*(?:[–—-]\s*(\d+(?:\.\d+)?))?\s*m?",value)
        if not m:return {"sp":r["sp"],"status":"format_unresolved","format_example":value}
        lo=float(m.group(1));hi=float(m.group(2) or m.group(1))
        if not 0<lo<=hi<=150:return {"sp":r["sp"],"status":"range_invalid"}
        return {"sp":r["sp"],"status":"matched","lo":lo,"hi":hi,"page_sha256":hashlib.sha256(b).hexdigest()}
    except Exception as e:return {"sp":r["sp"],"status":"access_hold","error":type(e).__name__+":"+str(e)[:100]}
def compare(rows,key,groups,seed=20261202):
    by=C.defaultdict(list)
    for r in rows:
        if r.get(key) is not None and all(r.get(k) not in ("",None) for k in groups):
            by[tuple(r[k] for k in groups)].append(r)
    strata=[]
    for k,rs in by.items():
        a=[r[key] for r in rs if r["candidate"]];b=[r[key] for r in rs if not r["candidate"]]
        if a and b:strata.append((k,a,b))
    n=sum(len(a) for _,a,b in strata)
    nr=sum(len(b) for _,a,b in strata)
    if not n:return {"matched_cases":0,"matched_refs":0}
    ca=sum(sum(a) for _,a,b in strata)/n
    ref=sum(len(a)*S.mean(b) for _,a,b in strata)/n
    diff=ca-ref
    rng=random.Random(seed);cnt=0
    for i in range(3999):
        s=0
        for _,a,b in strata:
            v=a+b;k=len(a);sm=sum(rng.sample(v,k));s+=sm-k*(sum(v)-sm)/len(b)
        if abs(s/n)>=abs(diff)-1e-12:cnt+=1
    regions=sorted({k[0] for k,a,b in strata})
    loo=[]
    for reg in regions:
        x=[(k,a,b) for k,a,b in strata if k[0]!=reg];nn=sum(len(a) for k,a,b in x)
        if nn:loo.append(sum(sum(a)-len(a)*S.mean(b) for k,a,b in x)/nn)
    return {"matched_cases":n,"matched_refs":nr,"strata":len(strata),"regions":len(regions),"candidate_mean":ca,"reference_mean":ref,"difference":diff,"p":(cnt+1)/4000,"leave_one_region_range":[min(loo),max(loo)] if loo else None}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    wet=read(WET);moist=read(MOIST);assert len(wet)==363 and sum(r["candidate"]=="True" for r in wet)==58
    # The existing full cohort source records geographic strata by taxon id.
    md={r["sp"]:r for r in moist};assert len(md)==len(moist)
    want=[r for r in wet if r["url"] and r["account_name"] and r["status"]=="verified"]
    probe=get_height(want[0]);print("HEIGHT_SOURCE_PROBE",{k:v for k,v in probe.items() if k not in {"lo","hi"}},flush=True)
    # Only use the public trait page, modest concurrency, stop on format/access failure.
    if probe["status"]!="matched":
        report={"status":"source_probe_STOP","probe":probe,"candidate_n":58,"reference_n":305}
        Path(a.out).write_text(json.dumps(report,indent=2)+"\n")
        print("HEIGHT_MATCHED_SUMMARY",json.dumps(report),flush=True);return
    with ThreadPoolExecutor(max_workers=3) as pool:
        got=list(pool.map(get_height,want))
    vals={r["sp"]:r for r in got}
    rows=[]
    for r in wet:
        x=vals.get(r["sp"],{});s=md[r["sp"]]
        q=dict(r,candidate=r["candidate"]=="True",site_region=s["site_region"],site_band=s["site_band"],island_band=s["island_band"])
        if x.get("status")=="matched":
            q.update(log_height=(math.log(x["lo"])+math.log(x["hi"]))/2,log_max=math.log(x["hi"]),log_min=math.log(x["lo"]))
        rows.append(q)
    counts=C.Counter(r["status"] for r in got)
    known=[r for r in rows if r.get("log_height") is not None]
    keys=["site_region","site_band","island_band"]
    res={}
    for k in ("log_height","log_min","log_max"):
        res[k]=compare(rows,k,keys)
        if "difference" in res[k]:res[k]["geometric_mean_ratio"]=math.exp(res[k]["difference"])
    unique=C.Counter(r["accepted"] for r in rows if r["accepted"])
    unique_rows=[r for r in rows if unique[r["accepted"]]==1]
    res["unique_name_sensitivity"]=compare(unique_rows,"log_height",keys)
    # Compare within insect-pollinated and other documented pollination categories.
    for label,f in [("insect_documented",lambda r:"insect-pollination" in r["Pollination syndrome"]),("noninsect_documented",lambda r:bool(r["Pollination syndrome"]) and "insect-pollination" not in r["Pollination syndrome"])]:
        res[label]=compare([r for r in unique_rows if f(r)],"log_height",keys)
    report={"status":"computed","source_page":URL,"height_source":"Kaplan et al. 2019; Pladias Czech flora, mature generative plant height range in m","cohort":363,"candidate":58,"reference":305,"source_accounts":len(want),"source_status_counts":dict(counts),"known_cases":sum(r["candidate"] for r in known),"known_refs":sum(not r["candidate"] for r in known),"results":res,"scope":"Species-level height, not local canopy or flower height. Post-hoc trait contrast on fixed candidate labels, no wetness-by-ALAN causal interaction; nominal permutation p, study geography and sampling strata matched. No raw Pladias traits redistributed."}
    Path(a.out).write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print("HEIGHT_MATCHED_SUMMARY",json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__": main()
