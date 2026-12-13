"""Targeted acquisition of published moth escape and bat diet files; no inferred raw observations."""
import hashlib, json, urllib.request, zipfile, io, csv
from pathlib import Path
ROOT=Path("escape_sources");ROOT.mkdir(exist_ok=True)
SOURCES=[
 ("minnaar_diet.csv","https://datadryad.org/downloads/file_stream/61418","10.5061/dryad.48kc1"),
 ("hugel_catches.txt","https://datadryad.org/downloads/file_stream/429437","10.5061/dryad.mcvdncjzq"),
 ("wakefield_supp.zip","https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4555863/supplementaryFiles","10.1098/rsos.150291")
]
def main():
    out=[]
    for name,url,doi in SOURCES:
        r={"name":name,"url":url,"doi":doi}
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"ALAN ecological research source audit"})
            with urllib.request.urlopen(req,timeout=20) as f:
                b=f.read(5_000_001);r.update(status=f.status,content_type=f.headers.get("Content-Type"))
            if len(b)>5_000_000:raise ValueError("size limit")
            if b.lstrip().lower().startswith((b"<!doctype html",b"<html")):raise ValueError("HTML response, not data")
            if name.endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    r["members"]=[{"name":x.filename,"size":x.file_size} for x in z.infolist()]
                    for x in z.infolist():
                        if not x.is_dir() and x.file_size<1_000_000 and Path(x.filename).suffix.lower() in {".csv",".tsv",".txt",".xlsx",".xls",".pdf",".docx",".doc"}:
                            (ROOT/("wakefield_"+Path(x.filename).name)).write_bytes(z.read(x))
            else:
                lines=b.decode("utf-8-sig",errors="replace").splitlines()
                r["lines"]=len(lines);r["header_preview"]=lines[:4]
                if len(lines)<3:raise ValueError("not tabular observations")
            (ROOT/name).write_bytes(b)
            r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),retrieved=True)
        except Exception as e:r.update(retrieved=False,error=str(e))
        out.append(r)
    (ROOT/"inventory.json").write_text(json.dumps(out,indent=2))
    print("ESCAPE_INVENTORY "+json.dumps(out))
if __name__=="__main__":main()
