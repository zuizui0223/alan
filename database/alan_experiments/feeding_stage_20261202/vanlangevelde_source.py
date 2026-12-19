"""Retrieve only official public Dryad sources for van Langevelde et al. 2017.

No inference from metadata alone. Log file identity and missing access.
If author data and script are both recovered, analyze repeated feeding scans
as one proportion per moth and preserve the apparatus block.
"""
import argparse, collections as C, csv, hashlib, io, json, math, random, re, statistics as S, urllib.parse, urllib.request, zipfile
from pathlib import Path

DOI="10.5061/dryad.8v212"
ROOT="https://datadryad.org"
NAMES={"Data_Moth_Foraging.txt","Model_Moth_Foraging.R"}
LIMIT=5_000_000
def request(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN academic reproducibility audit/1.0","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=30) as r:
        b=r.read(LIMIT+1)
        if len(b)>LIMIT: raise ValueError("size limit")
        return b,r.geturl(),r.headers.get("Content-Type","")

def sha(b): return hashlib.sha256(b).hexdigest()

def download(out):
    receipt={"doi":DOI,"attempts":[],"files":{}}
    data={}
    def get(url):
        a={"url":url}
        try:
            b,final,typ=request(url)
            a.update(status="retrieved",bytes=len(b),sha256=sha(b),final_url=final,content_type=typ)
            receipt["attempts"].append(a)
            return b
        except Exception as e:
            a.update(status="access_hold",error=type(e).__name__+": "+str(e))
            receipt["attempts"].append(a)
            return None
    def jget(url):
        b=get(url)
        try:return json.loads(b) if b else None
        except (ValueError,UnicodeError):return None
    def add(name,b,source):
        name=name.rsplit("/",1)[-1]
        if name not in NAMES or not b or b[:200].lstrip().lower().startswith((b"<html",b"<!doctype")): return
        if name in data and data[name]!=b: raise ValueError("conflicting source bytes "+name)
        data[name]=b
        receipt["files"][name]={"bytes":len(b),"sha256":sha(b),"url":source}
    def zipread(b,source):
        if b and zipfile.is_zipfile(io.BytesIO(b)):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                if sum(x.file_size for x in z.infolist())>LIMIT:raise ValueError("expanded size limit")
                for x in z.infolist():
                    if x.filename.rsplit("/",1)[-1] in NAMES:
                        add(x.filename,z.read(x),source)
    ident=urllib.parse.quote("doi:"+DOI,safe="")
    meta=jget(ROOT+"/api/v2/datasets/"+ident)
    version=None
    if meta:
        receipt["metadata_title"]=meta.get("title")
        v=meta.get("_links",{}).get("stash:version",{}).get("href")
        if v: version=urllib.parse.urljoin(ROOT,v)
    if not version:
        # Public landing page can expose a version/resource id and individual file links.
        page=get(ROOT+"/dataset/"+ident)
        if page:
            s=page.decode("utf-8",errors="replace")
            ids=sorted(set(re.findall(r"/(?:stash/)?downloads/(?:download_resource|file_stream)/(\d+)",s)))
            receipt["landing_numeric_links"]=ids
            hrefs=sorted(set(re.findall(r'(?:href|action)=["\']([^"\']*/downloads/(?:download_resource|file_stream)/\d+[^"\']*)',s)))
            for h in hrefs[:6]:
                u=urllib.parse.urljoin(ROOT,h.replace("&amp;","&"))
                b=get(u)
                zipread(b,u)
                if b and not zipfile.is_zipfile(io.BytesIO(b)):
                    t=b[:2000].decode("utf-8",errors="replace")
                    if "unique.id" in t and "Obs" in t: add("Data_Moth_Foraging.txt",b,u)
                    elif "glmer" in t or "lme4" in t: add("Model_Moth_Foraging.R",b,u)
    if version:
        vm=jget(version)
        file_url=(vm or {}).get("_links",{}).get("stash:files",{}).get("href")
        if not file_url:file_url=version.rstrip("/")+"/files"
        files=jget(urllib.parse.urljoin(ROOT,file_url))
        records=(files or {}).get("_embedded",{}).get("stash:files",[])
        receipt["file_metadata"]=[{"path":r.get("path"),"size":r.get("size"),"digest":r.get("digest"),"digestType":r.get("digestType"),"links":r.get("_links")} for r in records]
        for r in records:
            name=r.get("path","").rsplit("/",1)[-1]
            if name not in NAMES:continue
            link=r.get("_links",{}).get("stash:download",{}).get("href")
            if not link:continue
            u=urllib.parse.urljoin(ROOT,link)
            b=get(u)
            if not b:
                fid=re.search(r"/files/(\d+)/download",u)
                if fid:
                    u=ROOT+"/downloads/file_stream/"+fid.group(1)
                    b=get(u)
            if b:
                digest=r.get("digest");dt=str(r.get("digestType","")).lower().replace("-","")
                if digest and dt in {"sha256","md5","sha1"}:
                    assert hashlib.new(dt,b).hexdigest().lower()==digest.lower(),"Dryad metadata digest mismatch"
                add(name,b,u)
        if len(data)<2:
            v=version.rsplit("/",1)[-1]
            u=ROOT+"/stash/downloads/download_resource/"+v
            zipread(get(u),u)
    for k,b in data.items(): (out/k).write_bytes(b)
    receipt["raw_complete"]=set(data)==NAMES
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("VANLANGEVELDE_SOURCE_RECEIPT",json.dumps(receipt),flush=True)
    return data

def parse(b):
    s=b.decode("utf-8-sig")
    # Detect real header, not HTML or a guessed delimiter.
    dialect=csv.Sniffer().sniff(s[:16000],delimiters="\t;,")
    reader=csv.DictReader(io.StringIO(s),dialect)
    cols=set(reader.fieldnames or [])
    required={"Day","Block","Treatment","Species","Sex","unique.id","Obs","Size"}
    assert required<=cols,sorted(cols)
    rows=[r for r in reader if any(str(v or "").strip() for v in r.values())]
    assert len(rows)==6900,len(rows)
    return rows

def mean(a):return S.mean(a)
def analyze(rows):
    ids=C.defaultdict(list)
    for r in rows:ids[r["unique.id"].strip()].append(r)
    assert len(ids)==115,len(ids)
    moth=[]
    for id,rs in ids.items():
        assert len(rs)==60,(id,len(rs))
        vals={k:{r[k].strip() for r in rs} for k in ["Day","Block","Treatment","Species","Sex","Size"]}
        assert all(len(v)==1 for v in vals.values()),(id,vals)
        assert all(r["Obs"].strip() in {"0","1"} for r in rs),id
        x={k:next(iter(v)) for k,v in vals.items()}
        x["Treatment"]=x["Treatment"].lower()
        assert x["Treatment"] in {"dark","white","green","red"},x
        x["feed_fraction"]=mean(int(r["Obs"]) for r in rs)
        moth.append(x)
    by=C.defaultdict(list)
    for r in moth:by[r["Block"]].append(r)
    assert len(by)==10,len(by)
    # One fixed treatment compartment per apparatus block; use cluster mean
    # across nights, and restrict paired block contrasts to blocks with both arms.
    blocks={}
    for block,rs in by.items():
        blocks[block]={t:mean(r["feed_fraction"] for r in rs if r["Treatment"]==t)
            for t in {r["Treatment"] for r in rs}}
    def compare(t,seed=20261202):
        pairs=[(x[t],x["dark"]) for x in blocks.values() if t in x and "dark" in x]
        if not pairs:return {"status":"no_matched_blocks"}
        a,b=map(mean,zip(*pairs))
        rng=random.Random(seed);vals=[]
        for i in range(3999):
            x=rng.choices(pairs,k=len(pairs));v,w=map(mean,zip(*x))
            if w>0:vals.append(v/w)
        vals.sort()
        return {"paired_apparatus_blocks":len(pairs),"lit_fraction":a,"dark_fraction":b,
                "ratio":a/b if b>0 else None,
                "paired_block_bootstrap95":[vals[int(.025*(len(vals)-1))],vals[int(.975*(len(vals)-1))]] if vals else None}
    counts=C.Counter((r["Species"],r["Treatment"]) for r in moth)
    return {"source_scan_rows":len(rows),"individuals":len(moth),"blocks":len(blocks),
            "species_treatment_counts":[{"species":s,"treatment":t,"n":n} for (s,t),n in sorted(counts.items())],
            "size_species_coding":[{"species":s,"size_code":z} for s,z in sorted({(r["Species"],r["Size"]) for r in moth})],
            "arm_means":{t:{"n":sum(r["Treatment"]==t for r in moth),"mean_fraction":mean(r["feed_fraction"] for r in moth if r["Treatment"]==t)} for t in ("dark","green","white","red")},
            "paired_block_contrasts":{t:compare(t) for t in ("green","white","red")},
            "scope":"One mean feeding-scan fraction per moth, equal-weight apparatus blocks. Not the original GLMM, no independent study for each color, no observed natural flower pollination."}

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    data=download(out)
    if set(data)!=NAMES: return
    # The author script is saved but not executed.
    print("VANLANGEVELDE_AUTHOR_MODEL",data["Model_Moth_Foraging.R"].decode("utf-8",errors="replace")[:3000],flush=True)
    result=analyze(parse(data["Data_Moth_Foraging.txt"]))
    (out/"analysis.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("VANLANGEVELDE_PAIRED_SUMMARY",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
