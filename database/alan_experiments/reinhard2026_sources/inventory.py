"""Retrieve the published time-resolved lake-edge attraction data; validate checksums."""
import csv, hashlib, json, urllib.request
from pathlib import Path
from collections import Counter
OUT=Path("reinhard_inventory")
ID=29436527
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN research source audit"})
    with urllib.request.urlopen(req,timeout=60) as r:return r.read()
def main():
    OUT.mkdir(exist_ok=True)
    meta=json.loads(fetch(f"https://api.figshare.com/v2/articles/{ID}"))
    (OUT/"metadata.json").write_text(json.dumps(meta,ensure_ascii=False,indent=2))
    files=[]
    for f in meta["files"]:
        n=Path(f["name"]).name
        if not n.lower().endswith((".csv",".txt",".r")):continue
        b=fetch(f.get("downloadUrl") or f.get("download_url") or f"https://figshare.com/ndownloader/files/{f['id']}")
        md5=hashlib.md5(b).hexdigest()
        assert md5==(f.get("supplied_md5") or f.get("computed_md5")),(n,md5)
        assert len(b)==f["size"],n
        p=OUT/n;p.write_bytes(b)
        result={"name":n,"bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest()}
        if p.suffix.lower()==".csv":
            with p.open(encoding="utf-8-sig",errors="replace",newline="") as h:
                sample=h.read(4096);h.seek(0)
                dialect=csv.Sniffer().sniff(sample,delimiters=",;\t")
                rows=list(csv.DictReader(h,dialect=dialect))
                result.update(delimiter=dialect.delimiter,rows=len(rows),header=list(rows[0]),preview=rows[:4],categorical={k:dict(Counter(r[k] for r in rows).most_common(25)) for k in rows[0] if len({r[k] for r in rows})<=30})
        else:
            result["preview"]=p.read_text(encoding="utf-8-sig",errors="replace")[:4500]
        files.append(result)
    out={"doi":meta.get("doi"),"title":meta.get("title"),"files":files}
    (OUT/"inventory.json").write_text(json.dumps(out,ensure_ascii=False,indent=2))
    print("REINHARD_INVENTORY "+json.dumps(out,ensure_ascii=False))
    assert {"Lighttraps_long.csv","Roadlights_long.csv"}<={f["name"] for f in files}
if __name__=="__main__":main()
