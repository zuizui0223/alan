#!/usr/bin/env python3
"""Published supplemental files and table 9 source check.
No inference on single-visit efficacy from the 21-species community fruit archive."""
import requests,hashlib,io,zipfile,json,sys,re
from pathlib import Path
import pandas as pd
import fitz
from xml.etree import ElementTree as ET
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
url='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11408732/supplementaryFiles'
def main():
    r=requests.get(url,timeout=(20,100));r.raise_for_status();b=r.content
    assert len(b)<100*2**20
    out={'url':url,'sha256':hashlib.sha256(b).hexdigest(),'files':[]}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for name in z.namelist():
            if name.endswith('/'):continue
            data=z.read(name);ext=Path(name).suffix.lower();x={'name':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
            if ext=='.pdf' and ('MOESM' in name or 'supp' in name.lower()):
                doc=fitz.open(stream=data,filetype='pdf');x['pages']=len(doc)
                pages=[]
                for i,p in enumerate(doc):
                    text=p.get_text()
                    if re.search(r'(?:Supplementary\s+Table\s*[S]?\s*9\b|Table\s*S9\b)',text,re.I) and re.search(r'single.visit|effectiveness|bumble|seed',text,re.I):
                        pages.append({'page':i+1,'text':text[:12000]})
                x['table9_candidate_pages']=pages
            elif ext in ['.xlsx','.xls']:
                wb=pd.ExcelFile(io.BytesIO(data));x['sheets']=[]
                for sh in wb.sheet_names:
                    d=pd.read_excel(wb,sheet_name=sh)
                    x['sheets'].append({'name':sh,'rows':len(d),'cols':list(map(str,d.columns)),'first_rows':d.head(4).fillna('').astype(str).to_dict('records') if re.search('visit|effic|seed|table.?9',sh,re.I) else []})
            elif ext=='.zip':
                with zipfile.ZipFile(io.BytesIO(data)) as q:x['members']=[{'name':v.filename,'size':v.file_size} for v in q.infolist() if not v.is_dir()]
            out['files'].append(x)
            if ext in ['.pdf','.xlsx','.xls','.zip']:
                print('TIBET_SUPP='+json.dumps(x,ensure_ascii=True,separators=(',',':')),flush=True)
    (OUT/'source_gate.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
