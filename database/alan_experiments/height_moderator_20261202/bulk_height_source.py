"""Retrieve the public Pladias height download instead of querying species pages."""
import argparse, csv, hashlib, io, json, re, urllib.request, zipfile
from pathlib import Path
URL="https://pladias.ibot.cas.cz/public/traits/downloadTraitData/feature/225/lang/en"
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    r={"url":URL,"status":"access_hold"}
    try:
        req=urllib.request.Request(URL,headers={"User-Agent":"Academic noncommercial trait analysis","Accept":"*/*"})
        with urllib.request.urlopen(req,timeout=35) as f:
            b=f.read(12_000_001)
            if len(b)>12_000_000: raise ValueError("size guard")
            r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),content_type=f.headers.get("Content-Type"),content_disposition=f.headers.get("Content-Disposition"))
        if zipfile.is_zipfile(io.BytesIO(b)):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                r["zip_members"]=z.namelist()[:40]
                if "xl/workbook.xml" in z.namelist():
                    from openpyxl import load_workbook
                    w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                    r["sheets"]=[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"header":list(next(s.values))} for s in w]
                    r["status"]="xlsx_schema_verified"
                else:r["status"]="zip_schema_only"
        else:
            if b[:8]==b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
                import xlrd
                w=xlrd.open_workbook(file_contents=b)
                r["sheets"]=[{"name":s.name,"rows":s.nrows,"cols":s.ncols,"header":s.row_values(0)} for s in w.sheets()]
                r["status"]="xls_schema_verified"
            else:
                s=b.decode("utf-8-sig",errors="replace")
                if "<html" in s[:2000].lower() or "<!doctype" in s[:2000].lower():r["status"]="html_not_data"
                else:
                    dialect=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
                    it=csv.reader(io.StringIO(s),dialect);r["header"]=next(it);r["rows"]=sum(1 for x in it if any(x));r["status"]="csv_schema_verified"
        # Restricted individual trait values are not included in uploaded artifacts.
    except Exception as e:r["error"]=type(e).__name__+": "+str(e)
    (out/"bulk_receipt.json").write_text(json.dumps(r,ensure_ascii=False,indent=2)+"\n")
    print("PLADIAS_BULK_RECEIPT",json.dumps(r,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
