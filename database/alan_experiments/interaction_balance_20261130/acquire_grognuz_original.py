#!/usr/bin/env python3
"""Public Mendeley data acquisition, metadata/shape audit; no protected routes."""
import json,sys,hashlib,io,re,zipfile
from pathlib import Path
from urllib.parse import urlparse
import requests
import pandas as pd
from xml.etree import ElementTree as ET
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
ROOT=Path(sys.argv[2]);ROOT.mkdir(parents=True,exist_ok=True)
S=requests.Session()
S.headers.update({'User-Agent':'ALAN research reproducibility audit','Accept':'application/json'})
ID='drhzznh4ps'
def request(url,**kw):
    return S.get(url,timeout=(15,40),**kw)
def safe_name(s):
    return re.sub(r'[^A-Za-z0-9._-]','_',s)
def grab():
    attempts=[];files=None
    for url in [f'https://data.mendeley.com/public-api/datasets/{ID}/files?version=1',
                f'https://api.mendeley.com/datasets/{ID}/files?version=1']:
        try:
            r=request(url);attempts.append({'url':url,'status':r.status_code})
            if not r.ok:continue
            z=r.json()
            if isinstance(z,dict):z=z.get('files',z.get('data'))
            if isinstance(z,list) and z and all(isinstance(x,dict) for x in z):files=z;break
        except Exception as e:attempts.append({'url':url,'error':repr(e)})
    out={'dataset':'10.17632/drhzznh4ps.1','attempts':attempts,'files':[]}
    if files is None:return out
    for a in files:
        name=a.get('filename') or a.get('name');fid=a.get('id')
        if not name or not fid:continue
        content=a.get('content_details') or {}
        url=content.get('download_url') or a.get('download_url') or f'https://data.mendeley.com/public-files/datasets/{ID}/files/{fid}/file_downloaded'
        entry={'name':name,'file_id':fid,'metadata':{k:content.get(k) for k in ['sha256_hash','size','content_type']},'url':url}
        try:
            host=urlparse(url).hostname or ''
            if not (host.endswith('.mendeley.com') or host=='mendeley.com'):raise ValueError('unexpected download host')
            r=request(url,stream=True,headers={'Accept':'*/*'});r.raise_for_status()
            b=bytearray()
            for chunk in r.iter_content(2**20):
                b.extend(chunk)
                if len(b)>40*1024*1024:raise ValueError('40MiB gate')
            sha=hashlib.sha256(b).hexdigest()
            expected=content.get('sha256_hash') or a.get('sha256_hash')
            if expected and expected!=sha:raise ValueError('published hash mismatch')
            p=ROOT/safe_name(name);p.write_bytes(b)
            entry.update(bytes=len(b),sha256=sha,hash_verified=bool(expected),downloaded=True)
            def desc(d):
                # Just schema and value counts, no coordinates or personal identifiers.
                return {'rows':len(d),'columns':list(map(str,d.columns)),
                    'nonmissing':{str(k):int(d[k].notna().sum()) for k in d},
                    'categorical':{str(k):{str(v):int(n) for v,n in d[k].value_counts(dropna=False).items()} for k in d if d[k].nunique(dropna=False)<=15}}
            if p.suffix.lower() in ['.xlsx','.xls']:
                x=pd.ExcelFile(p);entry['sheets']={k:desc(pd.read_excel(x,sheet_name=k)) for k in x.sheet_names}
            elif p.suffix.lower() in ['.csv','.tsv','.txt']:
                try:d=pd.read_csv(p,sep=None,engine='python')
                except UnicodeDecodeError:d=pd.read_csv(p,sep=None,engine='python',encoding='latin1')
                entry['table']=desc(d)
            elif p.suffix.lower()=='.zip':
                with zipfile.ZipFile(p) as z:entry['zip_entries']=z.namelist()[:200]
        except Exception as e:entry['error']=repr(e)
        out['files'].append(entry)
        print('GROGNUZ_FILE='+json.dumps(entry,ensure_ascii=True,separators=(',',':')),flush=True)
    return out
def alpine():
    out={'pmcid':'PMC13645961','status':'unknown'}
    try:
        r=request('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13645961/fullTextXML',headers={'Accept':'application/xml'})
        out['http']=r.status_code;r.raise_for_status()
        root=ET.fromstring(r.content)
        art=root.find('.//article-meta')
        out['article_ids']={x.attrib.get('pub-id-type','unknown'):x.text for x in art.findall('article-id')}
        out['title']=''.join(art.find('title-group/article-title').itertext())
        out['doi']=out['article_ids'].get('doi')
        # Capture data repository links and identify design identity with existing Lu programmes.
        out['data_links']=[{'href':x.attrib.get('{http://www.w3.org/1999/xlink}href'),'text':''.join(x.itertext())[:200]} for x in root.findall('.//ext-link') if re.search('dryad|zenodo|figshare|mendeley|github|data',str(x.attrib),re.I)]
        out['design_extracts']=[]
        for p in root.findall('.//body//p'):
            t=' '.join(''.join(p.itertext()).split())
            if re.search(r'\b(202[0-6]|201[5-9])\b',t) and re.search('plot|meadow|field|site|lamp|lighting',t,re.I):
                out['design_extracts'].append(t[:700])
            if len(out['design_extracts'])>=6:break
        out['status']='xml_read'
    except Exception as e:out['error']=repr(e)
    return out
r=grab();r['alpine_article']=alpine()
(OUT/'source_gate.json').write_text(json.dumps(r,indent=2,ensure_ascii=False))
print('GROGNUZ_GATE='+json.dumps({'dataset':r['dataset'],'attempts':r['attempts'],'files':len(r['files']),'downloaded':sum(x.get('downloaded',False) for x in r['files'])},separators=(',',':')),flush=True)
print('ALPINE_GATE='+json.dumps(r['alpine_article'],ensure_ascii=True,separators=(',',':')),flush=True)
