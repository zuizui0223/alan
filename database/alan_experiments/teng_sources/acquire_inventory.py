"""Download the published Figshare dataset, verify checksums, inventory files."""
import csv, hashlib, io, json, re, shutil, urllib.request, zipfile
from pathlib import Path
from openpyxl import load_workbook
ARTICLE=23004563
OUT=Path("teng_inventory")
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN-source-audit/1.0"})
    with urllib.request.urlopen(req,timeout=60) as r:
        return r.read()
def clean(v):
    if v is None:return None
    return str(v)[:220]
def inventory(p):
    ext=p.suffix.lower()
    if ext==".xlsx":
        book=load_workbook(p,read_only=True,data_only=True)
        sheets=[]
        for ws in book.worksheets:
            rows=[list(r) for r in ws.iter_rows(values_only=True) if any(v is not None for v in r)]
            sheets.append({"sheet":ws.title,"rows":len(rows),"columns":max(map(len,rows),default=0),"preview":[[clean(v) for v in r[:16]] for r in rows[:5]]})
        book.close()
        return {"sheets":sheets}
    if ext in {".csv",".tsv",".txt",".r",".rmd"}:
        for enc in ("utf-8-sig","gb18030","latin1"):
            try:
                text=p.read_text(encoding=enc);break
            except UnicodeError:pass
        if ext in {".r",".rmd"}:
            lines=text.splitlines()
            return {"lines":len(lines),"data_calls":[l[:220] for l in lines if re.search(r"read[._]|lm\(|glm\(|lmer\(|aov\(|wilcox|t.test|germ|pollen|seed",l,re.I)][:35]}
        return {"lines":len(text.splitlines()),"preview":text.splitlines()[:6]}
    return {}
def main():
    OUT.mkdir(exist_ok=True)
    raw=OUT/"raw";raw.mkdir(exist_ok=True)
    meta=json.loads(fetch(f"https://api.figshare.com/v2/articles/{ARTICLE}"))
    (OUT/"metadata.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2))
    sources=[]; files=[]
    for f in meta["files"]:
        url=f.get("downloadUrl") or f.get("download_url") or f"https://figshare.com/ndownloader/files/{f['id']}"
        b=fetch(url)
        expected=f.get("supplied_md5") or f.get("computed_md5")
        md5=hashlib.md5(b).hexdigest()
        if not expected or md5!=expected:raise ValueError((f["name"],expected,md5))
        if f.get("size") is not None and len(b)!=f["size"]:raise ValueError("size mismatch")
        p=raw/Path(f["name"]).name;p.write_bytes(b)
        sources.append({"name":p.name,"bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest()})
        if p.suffix.lower()==".zip":
            with zipfile.ZipFile(p) as z:
                if sum(i.file_size for i in z.infolist())>100_000_000:raise ValueError("archive too large")
                for i in z.infolist():
                    if i.is_dir():continue
                    dest=raw/("zip_"+str(f["id"]))/i.filename
                    if not dest.resolve().is_relative_to(raw.resolve()):raise ValueError("unsafe path")
                    dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(z.read(i))
                    files.append(dest)
        else:files.append(p)
    result={"doi":meta.get("doi"),"title":meta.get("title"),"license":meta.get("license"),"sources":sources,"files":[{"path":str(p.relative_to(OUT)),"bytes":p.stat().st_size,**inventory(p)} for p in files]}
    (OUT/"inventory.json").write_text(json.dumps(result,ensure_ascii=False,indent=2))
    print("TENG_INVENTORY "+json.dumps(result,ensure_ascii=False))
if __name__=="__main__":main()
