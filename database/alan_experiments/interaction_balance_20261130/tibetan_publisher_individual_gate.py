#!/usr/bin/env python3
"""Fetch public links exposed by Nature article. Bounded original source audit."""
import io,json,hashlib,zipfile,sys,re
from pathlib import Path
import requests,pandas as pd
import fitz
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
base='https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-024-52465-5/MediaObjects/'
names=['41467_2024_52465_MOESM1_ESM.pdf','41467_2024_52465_MOESM4_ESM.xlsx','41467_2024_52465_MOESM5_ESM.xlsx','41467_2024_52465_MOESM6_ESM.xlsx','41467_2024_52465_MOESM8_ESM.zip']
def inspect(name,b):
    ext=Path(name).suffix.lower()
    if ext=='.pdf':
        d=fitz.open(stream=b,filetype='pdf')
        # Extract only candidate table and label mapping pages for audit.
        pages=[]
        for i,p in enumerate(d):
            t=p.get_text()
            if re.search(r'(?:Supplementary\s+Table\s*[S]?\s*(?:9|10)\b|Table\s*S(?:9|10)\b)',t,re.I) and re.search('single.visit|effectiveness|bumble|seed|pollinator',t,re.I):
                pages.append({'page':i+1,'text':t[:9000]})
        return {'pages':len(d),'table_candidates':pages}
    if ext in ['.xlsx','.xls']:
        x=pd.ExcelFile(io.BytesIO(b))
        return {'sheets':[{'name':s,'rows':len(d),'columns':list(map(str,d.columns))[:40],'first_rows':d.head(3).fillna('').astype(str).iloc[:,:16].to_dict('records')} for s in x.sheet_names for d in [pd.read_excel(x,sheet_name=s)]]}
    if ext=='.zip':
        out=[]
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for f in z.infolist():
                if f.is_dir():continue
                d={'name':f.filename,'bytes':f.file_size}
                if f.file_size<30*2**20 and Path(f.filename).suffix.lower() in ['.xlsx','.xls']:
                    try:d.update(inspect(f.filename,z.read(f)))
                    except Exception as e:d['error']=repr(e)
                out.append(d)
        return {'members':out}
    return {}
def main():
    res=[]
    for n in names:
        x={'name':n,'url':base+n}
        try:
            r=requests.get(x['url'],timeout=(15,45),stream=True);x['http']=r.status_code;r.raise_for_status()
            b=bytearray()
            for chunk in r.iter_content(2**20):
                b.extend(chunk)
                if len(b)>80*2**20:raise ValueError('80 MiB gate')
            x.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            x.update(inspect(n,bytes(b)));x['verified_format']=True
        except Exception as e:x['error']=repr(e)
        res.append(x)
        print('TIBET_PUBLISHER_FILE='+json.dumps(x,ensure_ascii=True,separators=(',',':')),flush=True)
    (OUT/'publisher_gate.json').write_text(json.dumps(res,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
