"""Download and inventory original USGS source, retaining metadata and checksums."""
import csv, hashlib, json, urllib.request, urllib.parse, zipfile, re
from pathlib import Path
from collections import Counter
ROOT=Path("metcalfe_inventory")
ID="62eafa71d34eacf53971d30b"
API=f"https://www.sciencebase.gov/catalog/item/{ID}?format=json"
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN research source audit","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=60) as r:return r.read()
def inventory(p):
    if p.suffix.lower() not in {".csv",".tsv",".txt"}:return {}
    try:
        with p.open(encoding="utf-8-sig",errors="replace",newline="") as f:
            preview=f.read(8192);f.seek(0)
            dialect=csv.Sniffer().sniff(preview,delimiters=",;\t")
            rows=list(csv.DictReader(f,dialect=dialect))
        if not rows:return {"rows":0}
        return {"rows":len(rows),"header":list(rows[0]),"preview":rows[:3],"categorical":{k:dict(Counter(r[k] for r in rows).most_common(20)) for k in rows[0] if len({str(r[k]) for r in rows})<=20}}
    except Exception as e:return {"preview":p.read_text(encoding="utf-8-sig",errors="replace")[:4000],"parse_error":str(e)}
def main():
    ROOT.mkdir(exist_ok=True)
    attempts=[]
    for url in [API,API.replace("www.sciencebase.gov","sciencebase.gov")]:
        try:
            meta=json.loads(fetch(url));break
        except Exception as e:attempts.append({"url":url,"error":str(e)})
    else:
        print("METCALFE_FAILURE "+json.dumps(attempts));raise RuntimeError("ScienceBase unavailable")
    (ROOT/"metadata.json").write_text(json.dumps(meta,indent=2))
    report={"id":ID,"title":meta.get("title"),"attempts":attempts,"files":[]}
    for f in meta.get("files",[]):
        n=Path(f["name"]).name
        entry={"name":n,"metadata":{k:v for k,v in f.items() if k not in {"preview"}}}
        report["files"].append(entry)
        if not n.lower().endswith((".csv",".tsv",".txt",".xml",".zip",".r",".xlsx")):continue
        if f.get("size",0)>100_000_000:continue
        try:
            b=fetch(f.get("url") or f"https://www.sciencebase.gov/catalog/file/get/{ID}?name={urllib.parse.quote(n)}")
            p=ROOT/n;p.write_bytes(b)
            entry.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),md5=hashlib.md5(b).hexdigest())
            if isinstance(f.get("size"),int):assert f["size"]==len(b),(n,len(b),f["size"])
            checks=f.get("checksum")
            if isinstance(checks,dict):
                typ=str(checks.get("type","")).lower().replace("-","")
                val=checks.get("value")
                if typ in {"md5","sha1","sha256"} and val:
                    assert hashlib.new(typ,b).hexdigest().lower()==str(val).lower(),n
                    entry["source_checksum_verified"]=True
            entry["inventory"]=inventory(p)
            if p.suffix.lower()==".zip":
                with zipfile.ZipFile(p) as z:
                    assert sum(i.file_size for i in z.infolist())<100_000_000
                    entry["members"]=[]
                    for i in z.infolist():
                        if i.is_dir():continue
                        d=ROOT/"unpacked"/i.filename
                        assert d.resolve().is_relative_to(ROOT.resolve())
                        d.parent.mkdir(parents=True,exist_ok=True);d.write_bytes(z.read(i))
                        entry["members"].append({"name":str(d.relative_to(ROOT)),"sha256":hashlib.sha256(d.read_bytes()).hexdigest(),"inventory":inventory(d)})
        except Exception as e:entry["error"]=str(e)
    (ROOT/"inventory.json").write_text(json.dumps(report,indent=2,ensure_ascii=False))
    print("METCALFE_INVENTORY "+json.dumps(report,ensure_ascii=False))
    assert any("sha256" in f and "error" not in f for f in report["files"]),"no source retrieved"
if __name__=="__main__":main()
