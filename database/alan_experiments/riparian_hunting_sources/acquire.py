"""Bounded public-source retrieval; record failures, never substitute guessed data."""
import csv, hashlib, io, json, re, urllib.request, urllib.parse, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
ROOT=Path("riparian_hunting_inventory");ROOT.mkdir(exist_ok=True)
def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"ALAN research source audit"}),timeout=18) as r:
        b=r.read(25_000_001)
        if len(b)>25_000_000:raise ValueError("size limit")
        if b.lstrip().lower().startswith((b"<!doctype html",b"<html")):raise ValueError("HTML not source")
        return b
def describe(p):
    if p.suffix.lower() in {".csv",".tsv",".tab",".txt"}:
        t=p.read_text(encoding="utf-8-sig",errors="replace")
        try:
            d=csv.Sniffer().sniff(t[:8192],delimiters=",;\t")
            rows=list(csv.DictReader(io.StringIO(t),dialect=d))
            if not rows:return {}
            return {"rows":len(rows),"header":list(rows[0]),"preview":rows[:3],"categories":{k:dict(Counter(str(r[k]) for r in rows).most_common(25)) for k in rows[0] if len({str(r[k]) for r in rows})<=30}}
        except Exception:return {"preview":t[:1500]}
    if p.suffix.lower() in {".r",".md",".rmd"}:return {"preview":p.read_text(encoding="utf-8-sig",errors="replace")[:4000]}
    return {}
def store(folder,name,b,expected=None):
    p=folder/Path(name).name
    if expected:
        typ,val=expected
        assert hashlib.new(typ,b).hexdigest().lower()==val.lower(),"source checksum mismatch"
    p.write_bytes(b)
    result={"name":p.name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"source_checksum_verified":bool(expected),"inventory":describe(p)}
    if p.suffix.lower()==".zip":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert sum(i.file_size for i in z.infolist())<100_000_000
            members=[]
            for i in z.infolist():
                if i.is_dir():continue
                dest=folder/"unpacked"/i.filename
                assert dest.resolve().is_relative_to(folder.resolve())
                dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(i))
                members.append({"path":str(dest.relative_to(folder)),"sha256":hashlib.sha256(dest.read_bytes()).hexdigest(),"inventory":describe(dest)})
            result["members"]=members
    return result
def dataverse():
    folder=ROOT/"isotopes";folder.mkdir(exist_ok=True)
    out={"doi":"10.7910/DVN/NSVHCN","files":[]}
    try:
        meta=json.loads(fetch("https://dataverse.harvard.edu/api/datasets/:persistentId/?persistentId=doi:10.7910/DVN/NSVHCN"))
        (folder/"metadata.json").write_text(json.dumps(meta,indent=2))
        version=meta["data"]["latestVersion"]
        out["version"]=[version.get("versionNumber"),version.get("versionMinorNumber")]
        for item in version["files"]:
            f=item["dataFile"];n=f["filename"]
            try:
                if f.get("filesize",0)>25_000_000:raise ValueError("size limit")
                checksum=f.get("checksum",{})
                typ=str(checksum.get("type","")).lower().replace("-","")
                expected=(typ,checksum["value"]) if typ in {"md5","sha1","sha256"} else None
                # Native tabular ingest may have an original CSV distinct from archival TAB.
                b=fetch(f"https://dataverse.harvard.edu/api/access/datafile/{f['id']}")
                out["files"].append(store(folder,n,b,expected))
            except Exception as e:out["files"].append({"name":n,"id":f["id"],"error":str(e)})
    except Exception as e:out["error"]=str(e)
    return out
def dryad_nash():
    folder=ROOT/"nash";folder.mkdir(exist_ok=True)
    out={"doi":"10.5061/dryad.34tmpg4sd","files":[],"attempts":[]}
    # Public dataset and documented API; no credential or access circumvention.
    for u in ["https://datadryad.org/downloads/file_stream/3652683","https://datadryad.org/api/v2/files/3652683/download"]:
        try:
            b=fetch(u)
            h=b.decode("utf-8-sig",errors="replace").splitlines()[0].casefold()
            assert all(k in h for k in ("site","stream","point","family","abundance")),"unexpected header"
            out["files"].append(store(folder,"Nash_etal_2024_ProcB.csv",b));break
        except Exception as e:out["attempts"].append({"url":u,"error":str(e)})
    return out
def main():
    with ThreadPoolExecutor(max_workers=2) as ex:out=list(ex.map(lambda f:f(),[dataverse,dryad_nash]))
    (ROOT/"inventory.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
    print("HUNTING_INVENTORY "+json.dumps(out,ensure_ascii=False))
if __name__=="__main__":main()
