"""Fetch published Huszarik 2024 gut-content source via Figshare, verify author checksums."""
import csv, hashlib, json, urllib.request, io, zipfile
from pathlib import Path
from collections import Counter
from openpyxl import load_workbook
ROOT=Path("huszarik_inventory");ROOT.mkdir(exist_ok=True)
ID=24161229
def fetch(u):
    with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"ALAN academic source audit"}),timeout=30) as r:
        b=r.read(30_000_001)
        assert len(b)<=30_000_000
        return b
def describe(p):
    if p.suffix.lower()==".xlsx":
        w=load_workbook(p,read_only=True,data_only=True)
        s=[]
        for a in w.worksheets:
            rows=[r for r in a.iter_rows(values_only=True) if any(v is not None for v in r)]
            s.append({"sheet":a.title,"rows":len(rows),"columns":max(map(len,rows),default=0),"preview":[r[:20] for r in rows[:4]]})
        w.close();return {"sheets":s}
    if p.suffix.lower() in {".csv",".tsv",".txt",".tab"}:
        t=p.read_text(encoding="utf-8-sig",errors="replace")
        try:
            d=csv.Sniffer().sniff(t[:10000],delimiters=",;\t")
            rows=list(csv.reader(io.StringIO(t),dialect=d))
            return {"rows":len(rows),"columns":len(rows[0]),"preview":[r[:35] for r in rows[:4]],"header":rows[0][:40]}
        except Exception:return {"preview":t[:2000]}
    if p.suffix.lower() in {".r",".rmd",".md"}:return {"preview":p.read_text(errors="replace")[:4000]}
    return {}
def main():
    m=json.loads(fetch(f"https://api.figshare.com/v2/articles/{ID}"))
    (ROOT/"metadata.json").write_text(json.dumps(m,ensure_ascii=False,indent=2))
    out={"doi":m.get("doi"),"title":m.get("title"),"files":[]}
    for f in m["files"]:
        n=Path(f["name"]).name;b=fetch(f.get("downloadUrl") or f.get("download_url") or f"https://figshare.com/ndownloader/files/{f['id']}")
        md5=hashlib.md5(b).hexdigest()
        assert md5==(f.get("supplied_md5") or f.get("computed_md5")),n
        assert len(b)==f["size"]
        p=ROOT/n;p.write_bytes(b)
        z={"name":n,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"inventory":describe(p)}
        if p.suffix.lower()==".zip":
            z["members"]=[]
            with zipfile.ZipFile(p) as a:
                assert sum(x.file_size for x in a.infolist())<100_000_000
                for x in a.infolist():
                    if x.is_dir():continue
                    dest=ROOT/"unpacked"/x.filename
                    assert dest.resolve().is_relative_to(ROOT.resolve())
                    dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(a.read(x))
                    z["members"].append({"path":str(dest.relative_to(ROOT)),"sha256":hashlib.sha256(dest.read_bytes()).hexdigest(),"inventory":describe(dest)})
        out["files"].append(z)
    (ROOT/"inventory.json").write_text(json.dumps(out,ensure_ascii=False,indent=2,default=str))
    print("HUSZARIK_INVENTORY "+json.dumps(out,ensure_ascii=False,default=str))
if __name__=="__main__":main()
