"""Retrieve official EIDC package and identify schema; no inferred sample counts."""
import argparse, hashlib, io, json, urllib.request, urllib.parse, zipfile, csv
from html.parser import HTMLParser
from pathlib import Path

ID="31cc5cec-d33b-4dd6-a932-061ff947e708"
HOST="data-package.ceh.ac.uk"
DATA=f"https://{HOST}/data/{ID}.zip"
SUPPORT=f"https://{HOST}/sd/{ID}.zip"
LIMIT=50_000_000

class Links(HTMLParser):
    def __init__(self):
        super().__init__(); self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=="a":
            href=dict(attrs).get("href")
            if href: self.links.append(href)

def request(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN academic reproducibility audit/1.0","Accept":"*/*"})
    with urllib.request.urlopen(req, timeout=30) as r:
        b=r.read(LIMIT+1)
        if len(b)>LIMIT: raise ValueError("size guard")
        return b,r.geturl(),r.headers.get("Content-Type","")

def inspect(b,name):
    item={"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    if name.lower().endswith((".csv",".tsv",".txt")):
        try:
            s=b.decode("utf-8-sig")
        except UnicodeDecodeError:
            s=b.decode("latin1")
        try:
            dialect=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
            reader=csv.reader(io.StringIO(s),dialect)
            header=next(reader,[])
            item["columns"]=header
            item["rows"]=sum(1 for x in reader if any(x))
        except (csv.Error,StopIteration):
            item["schema"]="not resolved"
    return item

def fetch(url,out):
    result={"url":url,"status":"unverified"}
    try:
        b,final,typ=request(url)
        result.update(final_url=final,content_type=typ,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        if zipfile.is_zipfile(io.BytesIO(b)):
            z=zipfile.ZipFile(io.BytesIO(b))
            if sum(x.file_size for x in z.infolist())>LIMIT: raise ValueError("expanded-size guard")
            result["files"]=[inspect(z.read(x),x.filename) for x in z.infolist() if not x.is_dir()]
            (out/("support.zip" if url==SUPPORT else "data.zip")).write_bytes(b)
            result["status"]="zip_retrieved"
        elif b[:2000].lower().find(b"<html")>=0 or "html" in typ.lower():
            p=Links();p.feed(b.decode("utf-8",errors="replace"))
            found=sorted({urllib.parse.urljoin(final,x) for x in p.links})
            result["links"]=[x for x in found if urllib.parse.urlparse(x).hostname==HOST]
            result["status"]="html_only_not_data"
        else:
            result["status"]="unrecognized_payload"
    except Exception as e:
        result["error"]=type(e).__name__+": "+str(e)
    return result

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    result={"dataset_doi":f"10.5285/{ID}","license":"Open Government Licence (source metadata)","citation":"Macgregor, Evans, Fox & Pocock (2016), NERC EIDC","packages":[fetch(DATA,out),fetch(SUPPORT,out)],"biological_effects_computed":False}
    (out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print("EIDC_SOURCE_RECEIPT",json.dumps(result))
if __name__=="__main__": main()
