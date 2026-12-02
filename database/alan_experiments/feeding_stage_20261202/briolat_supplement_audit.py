"""Acquire source files from the original author/publisher repositories.
Do not interpret failed access as biological null. No extraction of figures.
"""
import argparse, hashlib, io, json, pathlib, re, urllib.parse, urllib.request, zipfile, xml.etree.ElementTree as ET
ROOT="https://api.figshare.com/v2"
LIMIT=30_000_000
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch(url):
    req=urllib.request.Request(url,headers={"User-Agent":"ALAN academic reproducibility audit/1.0","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=25) as r:
        b=r.read(LIMIT+1)
        if len(b)>LIMIT:raise ValueError("byte limit")
        return b,r.geturl(),r.headers.get("Content-Type","")
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);a=p.parse_args()
    out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
    report={"paper_doi":"10.1098/rspb.2025.2704","collection_id":8230308,"attempts":[],"files":[],"old_dryad_version_check":{}}
    def get(url):
        x={"url":url}
        try:
            b,final,typ=fetch(url);x.update(status="retrieved",bytes=len(b),sha256=sha(b),final_url=final,content_type=typ)
            return b
        except Exception as e:
            x.update(status="access_hold",error=type(e).__name__+": "+str(e));return None
        finally:report["attempts"].append(x)
    def jget(url):
        b=get(url)
        try:return json.loads(b) if b else None
        except (ValueError,UnicodeError):return None
    # Publisher's DOI-linked supplementary collection, not a literature-derived reconstruction.
    m=jget(ROOT+"/collections/8230308/articles?page_size=100")
    if m is not None:
        assert isinstance(m,list)
        report["collection_articles"]=[{"id":x.get("id"),"title":x.get("title"),"doi":x.get("doi")} for x in m]
        for article in m[:30]:
            aid=article["id"];detail=jget(ROOT+"/articles/"+str(aid))
            if not detail:continue
            for f in detail.get("files",[]):
                item={"article_id":aid,"article_title":detail.get("title"),"doi":detail.get("doi"),"file_id":f.get("id"),"name":f.get("name"),"bytes":f.get("size"),"md5":f.get("computed_md5") or f.get("supplied_md5"),"url":f.get("downloadUrl") or f.get("download_url") or ("https://ndownloader.figshare.com/files/"+str(f["id"]) if f.get("id") else None)}
                report["files"].append(item)
                if not item["url"] or (item["bytes"] or LIMIT+1)>LIMIT:continue
                b=get(item["url"])
                if not b:continue
                if item["md5"] and hashlib.md5(b).hexdigest()!=item["md5"]:
                    item["status"]="digest_mismatch";continue
                name=str(aid)+"_"+pathlib.Path(item["name"]).name
                (out/name).write_bytes(b)
                item.update(status="verified_bytes",sha256=sha(b))
                if name.lower().endswith(".docx") and zipfile.is_zipfile(io.BytesIO(b)):
                    with zipfile.ZipFile(io.BytesIO(b)) as z:
                        doc=ET.fromstring(z.read("word/document.xml"))
                    ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
                    def txt(node):return "".join(x.text or "" for x in node.findall(".//w:t",ns))
                    tables=[[[txt(cell) for cell in row.findall("./w:tc",ns)] for row in table.findall("./w:tr",ns)] for table in doc.findall(".//w:tbl",ns)]
                    item["docx_table_shapes"]=[[len(t),max(map(len,t),default=0)] for t in tables]
                    (out/(name+".tables.json")).write_text(json.dumps(tables,ensure_ascii=False,indent=2)+"\n")
                    # Report complete tables in logs, capped only for very large tables.
                    for i,t in enumerate(tables):
                        if len(t)<=60:
                            print("BRIOLAT_SUPPLEMENT_TABLE",json.dumps({"name":name,"table":i,"rows":t},ensure_ascii=False),flush=True)
    # Dryad older public version directly referenced by file metadata; check identity.
    dm=jget("https://datadryad.org/api/v2/versions/4898")
    if dm:report["old_dryad_version_check"]={"title":dm.get("title"),"version":dm.get("versionNumber"),"links":dm.get("_links")}
    url="https://datadryad.org/stash/downloads/download_resource/4898"
    b=get(url)
    expected={"Data_Moth_Foraging.txt":"19fbaa06f0a9907d78a3f8a18ce10a81","Model_Moth_Foraging.R":"4fbfcb866fdd8fec2fadd47e3cb872d0"}
    recovered={}
    if b and zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for f in z.infolist():
                name=pathlib.Path(f.filename).name
                if name in expected and f.file_size<1_000_000:
                    q=z.read(f);md5=hashlib.md5(q).hexdigest()
                    if md5==expected[name]:
                        (out/name).write_bytes(q);recovered[name]=sha(q)
    report["vanlangevelde_old_version_recovered"]=recovered
    (out/"receipt.json").write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n")
    print("BRIOLAT_SOURCE_RECEIPT",json.dumps(report,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
