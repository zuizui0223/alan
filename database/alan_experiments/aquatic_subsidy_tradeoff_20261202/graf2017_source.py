"""Source audit for non-light aquatic subsidy experiments. No inferred data."""
import argparse, hashlib, json, pathlib, re, urllib.parse, urllib.request, zipfile, io, csv
ROOT="https://datadryad.org"
LIMIT=12_000_000
def fetch(url):
    q=urllib.request.Request(url,headers={"User-Agent":"ALAN reproducibility source audit/1.0","Accept":"*/*"})
    with urllib.request.urlopen(q,timeout=25) as r:
        b=r.read(LIMIT+1)
        if len(b)>LIMIT:raise ValueError("size bound")
        return b,r.geturl().split("?")[0],r.headers.get("Content-Type","")
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    d={"doi":"10.5061/dryad.24r3m","paper":"10.1098/rsbl.2017.0129","attempts":[],"files":[]}
    def get(url):
        x={"url":url}
        try:
            b,final,typ=fetch(url);x.update(status="retrieved",bytes=len(b),sha256=sha(b),final_url=final,content_type=typ);return b
        except Exception as e:
            x.update(status="access_hold",error=type(e).__name__+": "+str(e));return None
        finally:d["attempts"].append(x)
    def jget(url):
        b=get(url)
        try:return json.loads(b) if b else None
        except (ValueError,UnicodeError):return None
    meta=jget(ROOT+"/api/v2/datasets/"+urllib.parse.quote("doi:"+d["doi"],safe=""))
    versions=[]
    if meta:
        d["dataset_title"]=meta.get("title")
        v=meta.get("_links",{}).get("stash:version",{}).get("href")
        if v:versions.append(urllib.parse.urljoin(ROOT,v))
    records={}
    for v in versions:
        vm=jget(v)
        fu=(vm or {}).get("_links",{}).get("stash:files",{}).get("href")
        f=jget(urllib.parse.urljoin(ROOT,fu or (v+"/files")))
        for r in (f or {}).get("_embedded",{}).get("stash:files",[]):
            name=r.get("path","").rsplit("/",1)[-1]
            records[name]=r
    def add(name,b,url):
        name=pathlib.Path(name).name
        r=records.get(name)
        if not r or not b:return
        digest=r.get("digest")
        dt=str(r.get("digestType","")).lower().replace("-","")
        if not digest or dt not in {"md5","sha256","sha1"}:return
        if hashlib.new(dt,b).hexdigest().lower()!=digest.lower():return
        (out/name).write_bytes(b)
        item=next(x for x in d["files"] if x["name"]==name)
        item.update(status="verified_bytes",sha256=sha(b),source=url)
        if name.lower().endswith((".txt",".tsv",".csv",".r",".rmd")):
            s=b.decode("utf-8-sig",errors="replace")
            # Source file header and schema only; not a full raw-data log.
            item["first_lines"]=s.splitlines()[:4]
    for name,r in records.items():
        link=r.get("_links",{}).get("stash:download",{}).get("href")
        d["files"].append({"name":name,"size":r.get("size"),"digest":r.get("digest"),"digest_type":r.get("digestType"),"download_link":link,"status":"not_recovered"})
        if not link or (r.get("size") or LIMIT+1)>LIMIT:continue
        url=urllib.parse.urljoin(ROOT,link);b=get(url);add(name,b,url)
        if not b:
            m=re.search(r"/files/(\d+)/download",url)
            if m:
                u=ROOT+"/downloads/file_stream/"+m.group(1)
                b=get(u);add(name,b,u)
        old=r.get("_links",{}).get("stash:version",{}).get("href")
        if old and urllib.parse.urljoin(ROOT,old) not in versions:versions.append(urllib.parse.urljoin(ROOT,old))
    if records and any(x["status"]!="verified_bytes" for x in d["files"]):
        for v in sorted(set(versions)):
            vid=v.rstrip("/").split("/")[-1]
            if not vid.isdigit():continue
            url=ROOT+"/stash/downloads/download_resource/"+vid
            b=get(url)
            if b and zipfile.is_zipfile(io.BytesIO(b)):
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    if sum(x.file_size for x in z.infolist())>LIMIT:raise ValueError("expanded limit")
                    for f in z.infolist():add(f.filename,z.read(f),url)
    d["raw_complete"]=bool(records) and all(x["status"]=="verified_bytes" for x in d["files"])
    (out/"receipt.json").write_text(json.dumps(d,indent=2,ensure_ascii=False)+"\n")
    print("GRAF_SOURCE_RECEIPT",json.dumps(d,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
