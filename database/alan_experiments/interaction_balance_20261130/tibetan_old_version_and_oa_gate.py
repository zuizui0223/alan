#!/usr/bin/env python3
"""Audit author-linked older Figshare version and NCBI open access distribution.
No private login, no attempt to defeat publisher restrictions. Do not execute author R code.
"""
import io,sys,json,hashlib,zipfile,tarfile,re
from pathlib import Path
from urllib.parse import urlparse
import requests,pandas as pd
from xml.etree import ElementTree as ET
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def get(url,cap=90*2**20):
    with requests.get(url,timeout=(15,60),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(2**20):
            b.extend(c)
            if len(b)>cap:raise ValueError('size gate')
        return bytes(b)
def describe(n,b):
    ext=Path(n).suffix.lower();d={'name':n,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    if ext in ['.csv','.tsv','.txt'] and len(b)<8*2**20:
        try:
            x=pd.read_csv(io.BytesIO(b),sep=None,engine='python')
            d.update(rows=len(x),columns=list(map(str,x.columns))[:100])
        except Exception:pass
    elif ext in ['.xlsx','.xls']:
        try:
            x=pd.ExcelFile(io.BytesIO(b))
            d['sheets']=[{'name':s,'rows':len(z),'columns':list(map(str,z.columns))[:120]} for s in x.sheet_names for z in [pd.read_excel(x,sheet_name=s)]]
        except Exception as e:d['error']=repr(e)
    elif ext=='.r':
        s=b.decode('utf-8',errors='replace')
        d['source_relevant_lines']=[v[:300] for v in s.splitlines() if re.search(r'read\.|read_|plant|species|seed|single|effec|apis|bombus|hbee|site',v,re.I)][:100]
    elif ext=='.zip':
        try:
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                d['members']=[{'name':f.filename,'bytes':f.file_size} for f in z.infolist() if not f.is_dir()]
        except Exception as e:d['error']=repr(e)
    return d
def old():
    m=json.loads(get('https://api.figshare.com/v2/articles/23685879',5*2**20))
    result={'article':{k:m.get(k) for k in ['id','title','doi','version','license']},'files':[]}
    print('OLD_META='+json.dumps(result['article']),flush=True)
    for f in m.get('files',[]):
        q={k:f.get(k) for k in ['id','name','size','download_url','supplied_md5']}
        try:
            b=get(f['download_url']);assert len(b)==f['size'] and hashlib.md5(b).hexdigest()==(f.get('supplied_md5') or f.get('computed_md5'))
            q.update(describe(f['name'],b));q['hash_verified']=True
            if Path(f['name']).suffix.lower()=='.zip':
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    q['selected_members']=[describe(x.filename,z.read(x)) for x in z.infolist() if not x.is_dir() and x.file_size<10*2**20 and re.search('readme|\\.r$|single|effect|species|seed|plant|pollinator|code',x.filename,re.I)][:60]
        except Exception as e:q['error']=repr(e)
        result['files'].append(q)
        # Keep bounded text output.
        print('OLD_FILE='+json.dumps(q,separators=(',',':'),ensure_ascii=True)[:90000],flush=True)
    return result
def oa():
    url='https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC11408732'
    r={'api':url}
    try:
        root=ET.fromstring(get(url,2*2**20))
        links=[x.attrib for x in root.findall('.//record/link')]
        r['links']=links
        tgz=[x['href'] for x in links if x.get('format')=='tgz']
        if len(tgz)!=1:return r
        path=tgz[0].replace('ftp://','https://',1)
        if urlparse(path).hostname!='ftp.ncbi.nlm.nih.gov':raise ValueError('unrecognized OA host')
        b=get(path)
        r.update(url=path,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
        with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tf:
            members=[x for x in tf.getmembers() if x.isfile()]
            r['members']=[{'name':m.name,'size':m.size} for m in members]
            r['supplements']=[]
            for m in members:
                if m.size>35*2**20 or not re.search(r'MOESM|supp|source.data',m.name,re.I):continue
                ext=Path(m.name).suffix.lower()
                if ext not in ['.pdf','.xlsx','.xls','.zip']:continue
                r['supplements'].append(describe(m.name,tf.extractfile(m).read()))
    except Exception as e:r['error']=repr(e)
    return r
def main():
    try:a=old()
    except Exception as e:a={'error':repr(e)}
    b=oa()
    print('OA_RESULT='+json.dumps(b,separators=(',',':'),ensure_ascii=True),flush=True)
    (OUT/'results.json').write_text(json.dumps({'old_figshare':a,'ncbi_oa':b},indent=2,ensure_ascii=False))
if __name__=='__main__':main()
