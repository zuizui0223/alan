"""Bounded recovery preflight of original public sources, NOT the life-history test.

Do not download occurrence rows or open late outcomes. Check the exact historical
snapshot's listing, file footers, original coordinate mapping, and whether the
audited lifespan workbook is recoverable. No alternative edition or inferred
species-level records may be used in the locked test.
"""
import hashlib
import io
import json
import re
import subprocess
from pathlib import Path
from urllib.parse import urljoin,urlsplit
import pandas as pd
import pyarrow.fs as fs
import pyarrow.parquet as pq
import requests
from bs4 import BeautifulSoup

ROOT=Path(__file__).resolve().parent
OUT=ROOT/"input_recovery_preflight"
SNAP="gbif-open-data-eu-central-1/occurrence/2026-11-01/occurrence.parquet"
PIN="bc915f25e2f10655fe70fe0729635166fe2be2b843fd371041c18fa47da0a899"
SOURCES={
 "panel":("0b7eac0fefc1eb37af9a993b8426061a194b9df6",
 "manuscript/mechanism_comparison/unselected_annual_panel.csv.gz","18254eb9c334de78c760bdbae46d61a222374863"),
 "geo":("7366cf122de489f8583caa9cbaeac645d3965b07",
 "manuscript/mechanism_comparison/nonuk_transfer_20261204/geographic_assignment.csv","f3bea3de8ca190a041059e0b665b98c8db8765b2")}
def source(k,columns):
    ref,path,blob=SOURCES[k];obj=ref+":"+path
    assert subprocess.check_output(["git","rev-parse",obj],cwd=ROOT).decode().strip()==blob
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","show",obj],cwd=ROOT)),
        compression="gzip" if path.endswith(".gz") else None,usecols=columns)

def snapshot():
    s3=fs.S3FileSystem(anonymous=True,region="eu-central-1",request_timeout=30,connect_timeout=15)
    files=sorted((x for x in s3.get_file_info(fs.FileSelector(SNAP)) if x.base_name.isdigit()),key=lambda x:x.base_name)
    n=len(files)
    z=dict(path=SNAP,files=n,listing_matches_original_count=n==10346,
           first=files[0].base_name if n else None,last=files[-1].base_name if n else None,
           bytes=sum(x.size for x in files))
    if n!=10346:return z
    # Footers only; never read occurrence records, responses or species values.
    samples=[]
    for q in [files[0],files[n//2],files[-1]]:
        with s3.open_input_file(q.path) as f:
            par=pq.ParquetFile(f,pre_buffer=False)
            required={"phylum","specieskey","species","datasetkey","basisofrecord",
                 "occurrencestatus","decimallatitude","decimallongitude","coordinateuncertaintyinmeters",
                 "year","month","day","issue"}
            samples.append(dict(key=q.base_name,rows=par.metadata.num_rows,row_groups=par.metadata.num_row_groups,
                 required_columns_present=required.issubset(set(par.schema_arrow.names))))
    z["footer_samples"]=samples
    z["matching_snapshot_metadata_only"]=all(x["required_columns_present"] for x in samples)
    return z

def workbook():
    sess=requests.Session()
    sess.headers["User-Agent"]="ALAN research reproducibility audit (public trait workbook)"
    page="https://www.floraveg.eu/download/"
    r=sess.get(page,timeout=25);r.raise_for_status()
    soup=BeautifulSoup(r.text,"html.parser")
    # Resolve only links actually advertised by the provider, not guessed paths.
    links=[]
    for a in soup.select("a[href]"):
        href=urljoin(r.url,a["href"])
        txt=" ".join(a.get_text(" ",strip=True).split())
        nearby=" ".join(a.parent.get_text(" ",strip=True).split())[:300]
        if re.search(r"life[\s_%20-]*span",href,re.I) or (re.search(r"life\s*span",txt,re.I) and re.search(r"xlsx|download|file",href,re.I)) or (txt.lower()=="download" and re.search(r"life\s*span",nearby,re.I) and len(nearby)<300):
            if urlsplit(href).scheme=="https" and urlsplit(href).hostname in {"floraveg.eu","www.floraveg.eu","files.ibot.cas.cz"}:
                links.append(href)
    # Some FloraVeg downloads are form/button driven rather than static anchors.
    # Record the exact public control metadata to resolve the provider's route.
    controls=[]
    for node in soup.find_all(string=re.compile(r"life[\s_-]*span",re.I)):
        if len(str(node))>500:continue
        current=node.parent
        for i in range(7):
            if current is None:break
            desc=current.get_text(" ",strip=True)
            if len(desc)>22000:break
            for el in current.select("a,button,form,input,[onclick],[data-url],[data-href]"):
                entry={"tag":el.name,"text":el.get_text(" ",strip=True)[:100],
                       "attributes":{k:str(v)[:500] for k,v in el.attrs.items() if k in {"href","action","onclick","data-url","data-href","data-id","data-file","type","name","value","class","id"}}}
                if entry not in controls:controls.append(entry)
            if any(c["tag"] in ("button","form","input") and c["text"]!="Life span (Dřevojan et al. 2023)" for c in controls):break
            current=current.parent
    # No submission of a protected or registration form. Inspect only published
    # page structure, omitting hidden values or tokens.
    for node in soup.find_all(string=re.compile(r"life\s+span\s+\(D",re.I))[:1]:
        e=node.parent
        for i in range(6):
            if e is None:break
            snippet=str(e)
            if len(snippet)>16000:break
            snippet=re.sub(r'(value|data-sitekey|token|nonce)="[^"]*"',r'\1="[redacted]"',snippet)
            print("LIFESPAN_PUBLIC_HTML_LEVEL",i,snippet[:12000],flush=True)
            e=e.parent
    print("FLORAVEG_PUBLIC_CONTROLS",json.dumps(controls[:30],ensure_ascii=False),flush=True)
    print("FLORAVEG_PUBLIC_ASSETS",json.dumps([urljoin(r.url,a.get("src")) for a in soup.select("script[src]")][:30]),flush=True)
    print("FLORAVEG_TITLE",soup.title.get_text(" ",strip=True) if soup.title else None,"PAGE_LENGTH",len(r.content),flush=True)
    links=list(dict.fromkeys(links))
    checks=[]
    for href in links[:6]:
        try:
            x=sess.get(href,timeout=40,stream=True);x.raise_for_status()
            data=bytearray()
            for block in x.iter_content(1<<16):
                data.extend(block)
                if len(data)>20*(1<<20):raise ValueError("Workbook exceeded recovery preflight limit")
            h=hashlib.sha256(data).hexdigest()
            checks.append(dict(url=href,bytes=len(data),sha256=h,exact_match=h==PIN))
            if h==PIN:
                # The workbook is not republished in the repository. The result
                # is a source receipt; reacquire from the verified original URL.
                break
        except Exception as e:
            checks.append(dict(url=href,error=str(e)[:400]))
    return dict(provider=page,advertised_links=links,expected_sha256=PIN,checks=checks,
                original_workbook_recovered=any(x.get("exact_match") for x in checks))

def coordinates():
    p=source("panel",["site","unit_id","block","y","visits"])
    g=source("geo",["unit_id","block","longitude","latitude"])
    assert len(p)==11110 and p.site.nunique()==1443 and len(g)==5360 and g.unit_id.is_unique
    u=p[["unit_id","block"]].drop_duplicates()
    assert u.unit_id.is_unique
    m=u.merge(g,on=["unit_id","block"],how="left",validate="1:1")
    ok=m.longitude.notna()&m.latitude.notna()
    return dict(panel_rows=len(p),survey_series=p.site.nunique(),target_coordinates=len(u),
                verified_original_coordinate_ids=int(ok.sum()),
                coordinate_missing=int((~ok).sum()),
                shared_coordinate_series=int(p[["site","unit_id"]].drop_duplicates().unit_id.duplicated(keep=False).sum()),
                original_series_key_dataset_basis_available=False,
                note="Coordinates recover from the frozen geography table; dataset/basis source station identity still requires validation.")

def main():
    OUT.mkdir(exist_ok=False)
    r={"status":"RECOVERY_PREFLIGHT_NOT_EMPIRICAL","scientific_test_executed":False,
       "original_series_mapping_verified":False}
    for name,fn in [("coordinates",coordinates),("snapshot",snapshot),("floraveg",workbook)]:
        try:r[name]=fn()
        except Exception as exc:r[name]={"error":str(exc)[:500],"error_type":type(exc).__name__}
        print(name,json.dumps(r[name],ensure_ascii=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    print("Original DB not reconstructed; no life-history result is generated.")

if __name__=="__main__":main()
