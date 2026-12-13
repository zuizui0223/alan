"""Acquire original Wong & Didham files; checksum verification and schema inspection."""
import csv, hashlib, json, re, urllib.request, zipfile
from collections import Counter
from pathlib import Path
from openpyxl import load_workbook
OUT=Path("wong_diel_inventory")
IDS=[25134065,24164652]
def fetch(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"ALAN research source audit"}),timeout=60) as f:return f.read()
def clean(v):return "" if v is None else str(v).strip()
def describe(rows):
    if not rows:return {}
    head=[clean(v) for v in rows[0]]
    # show only small cardinality metadata and first three rows
    return {"rows_including_header":len(rows),"columns":head,"preview":[[clean(v)[:150] for v in row] for row in rows[1:4]],"metadata_counts":{head[i]:dict(Counter(clean(r[i]) for r in rows[1:] if len(r)>i).most_common(30)) for i,k in enumerate(head) if re.search(r"tax|order|family|habitat|ecosystem|period|stage|method|metric|type|trait|guild|diel|sex|adult|larv",k,re.I)}}
def inventory(p):
    ext=p.suffix.lower()
    if ext==".xlsx":
        wb=load_workbook(p,read_only=True,data_only=True)
        res={w.title:describe([list(r) for r in w.iter_rows(values_only=True) if any(x is not None for x in r)]) for w in wb.worksheets}
        wb.close();return res
    if ext in {".csv",".tsv"}:
        with p.open(encoding="utf-8-sig",errors="replace",newline="") as f:
            return describe(list(csv.reader(f,delimiter="\t" if ext==".tsv" else ",")))
    if ext in {".r",".rmd",".txt",".md"}:
        s=p.read_text(encoding="utf-8",errors="replace")
        return {"preview":s[:2000]}
    return {}
def main():
    OUT.mkdir(exist_ok=True);report=[]
    for id in IDS:
        folder=OUT/str(id);folder.mkdir(exist_ok=True)
        rec={"id":id,"files":[]}
        try:
            meta=json.loads(fetch(f"https://api.figshare.com/v2/articles/{id}"))
            rec.update(doi=meta.get("doi"),title=meta.get("title"),license=meta.get("license"))
            (folder/"metadata.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2))
            for f in meta["files"]:
                b=fetch(f.get("downloadUrl") or f.get("download_url") or f"https://figshare.com/ndownloader/files/{f['id']}")
                md5=hashlib.md5(b).hexdigest()
                assert md5==(f.get("supplied_md5") or f.get("computed_md5")),(f["name"],md5)
                assert len(b)==f["size"]
                p=folder/Path(f["name"]).name;p.write_bytes(b)
                entry={"name":p.name,"bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest(),"inventory":inventory(p)}
                if p.suffix.lower()==".zip":
                    files=[]
                    with zipfile.ZipFile(p) as z:
                        assert sum(i.file_size for i in z.infolist())<100_000_000
                        for i in z.infolist():
                            if i.is_dir():continue
                            dest=folder/"unpacked"/i.filename
                            assert dest.resolve().is_relative_to(folder.resolve())
                            dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(z.read(i))
                            files.append({"name":str(dest.relative_to(folder)),"bytes":dest.stat().st_size,"inventory":inventory(dest)})
                    entry["archive"]=files
                rec["files"].append(entry)
        except Exception as e:
            rec["error"]=str(e)
        report.append(rec)
    (OUT/"inventory.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print("WONG_INVENTORY "+json.dumps(report,ensure_ascii=False))
    assert any(r["files"] for r in report),"no verified original file retrieved"
if __name__=="__main__":main()
