"""Retrieve Gomes original bridge study source from Zenodo, with MD5 checks."""
import csv,hashlib,io,json,zipfile,urllib.request
from pathlib import Path
ROOT=Path("gomes_inventory")
ROOT.mkdir(exist_ok=True)
def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"ALAN research data audit"}),timeout=45) as r:
        b=r.read(10_000_001)
        assert len(b)<=10_000_000
        return b
def describe(p):
    if p.suffix.lower() in (".csv",".tsv",".txt",".dat"):
        t=p.read_text(encoding="utf-8-sig",errors="replace")
        if p.suffix.lower()==".txt" and ("readme" in p.name.lower() or "README" in p.name):return {"preview":t[:5000]}
        try:
            d=csv.Sniffer().sniff(t[:8192],delimiters=",;\t")
            rows=list(csv.reader(io.StringIO(t),dialect=d))
            if len(rows)<1000:return {"table":rows,"rows":len(rows)}
            return {"preview":rows[:5],"rows":len(rows)}
        except csv.Error:return {"preview":t[:4000]}
    if p.suffix.lower() in (".r",".md",".rmd"):return {"preview":p.read_text(encoding="utf-8-sig",errors="replace")[:16000]}
    return {}
def main():
    meta=json.loads(fetch("https://zenodo.org/api/records/3698188"))
    (ROOT/"metadata.json").write_text(json.dumps(meta,indent=2))
    out={"doi":meta.get("doi"),"title":meta.get("metadata",{}).get("title"),"files":[]}
    for f in meta["files"]:
        name=Path(f["key"]).name
        b=fetch(f["links"]["self"])
        assert len(b)==f["size"]
        typ,checksum=f["checksum"].split(":",1)
        assert hashlib.new(typ,b).hexdigest()==checksum,name
        p=ROOT/name;p.write_bytes(b)
        entry={"file":name,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),"inventory":describe(p)}
        if p.suffix.lower()==".zip":
            entry["members"]=[]
            with zipfile.ZipFile(p) as z:
                assert sum(x.file_size for x in z.infolist())<50_000_000
                for x in z.infolist():
                    if x.is_dir():continue
                    dst=ROOT/"unpacked"/x.filename
                    assert dst.resolve().is_relative_to(ROOT.resolve())
                    dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(z.read(x))
                    entry["members"].append({"file":str(dst.relative_to(ROOT)),"sha256":hashlib.sha256(dst.read_bytes()).hexdigest(),"inventory":describe(dst)})
        out["files"].append(entry)
    (ROOT/"inventory.json").write_text(json.dumps(out,indent=2,ensure_ascii=False))
    print("GOMES_INVENTORY "+json.dumps(out,ensure_ascii=False))
if __name__=="__main__":main()
