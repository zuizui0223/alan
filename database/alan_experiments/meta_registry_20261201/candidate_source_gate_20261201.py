#!/usr/bin/env python3
"""Public original-data gates and reproducible candidate priority inventory.
No automated final eligibility/exclusion, no author-code execution."""
import csv,io,json,hashlib,zipfile,tarfile,sys,re
from pathlib import Path
from xml.etree import ElementTree as ET
from urllib.parse import urlparse
import requests,pandas as pd
ROOT=Path('database/alan_experiments')
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def get(url,cap=70*2**20):
    with requests.get(url,timeout=(15,45),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(2**20):
            b.extend(c)
            if len(b)>cap:raise ValueError('size gate')
        return bytes(b)
def log(tag,x):print(tag+'='+json.dumps(x,separators=(',',':'),ensure_ascii=True),flush=True)
def describe(name,b):
    out={'name':name,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
    ext=Path(name).suffix.lower()
    if ext in ['.csv','.tsv','.txt','.tab'] and len(b)<60*2**20:
        try:
            d=pd.read_csv(io.BytesIO(b),sep=None,engine='python',low_memory=False) if False else pd.read_csv(io.BytesIO(b),sep=None,engine='python')
            out.update(rows=len(d),columns=list(map(str,d.columns)),first_rows=d.head(2).fillna('').astype(str).to_dict('records'),nonmissing={str(k):int(d[k].notna().sum()) for k in d})
        except Exception as e:out['parse_error']=repr(e)
    elif ext in ['.xlsx','.xls']:
        x=pd.ExcelFile(io.BytesIO(b))
        out['sheets']=[{'name':s,'rows':len(d),'columns':list(map(str,d.columns))[:150],'first_rows':d.head(2).fillna('').astype(str).iloc[:,:20].to_dict('records')} for s in x.sheet_names for d in [pd.read_excel(x,sheet_name=s)]]
    elif ext=='.docx':
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            root=ET.fromstring(z.read('word/document.xml'))
            ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
            tabs=[]
            for tab in root.findall('.//w:tbl',ns):
                rows=[]
                for tr in tab.findall('w:tr',ns):
                    rows.append([' '.join(t.text or '' for t in tc.findall('.//w:t',ns)) for tc in tr.findall('w:tc',ns)])
                tabs.append({'n':len(rows),'header':rows[:2]})
            out['tables']=tabs
            text=' '.join(t.text or '' for t in root.findall('.//w:t',ns))
            out['keywords']=[m.group(0)[:220] for m in re.finditer(r'.{0,70}(?:light pollution|artificial light|Knop|Macgregor|Giavi|Dryad|Zenodo).{0,130}',text,re.I)][:30]
    elif ext=='.zip':
        with zipfile.ZipFile(io.BytesIO(b)) as z:out['members']=[{'name':x.filename,'bytes':x.file_size} for x in z.infolist() if not x.is_dir()]
    elif ext in ['.r','.rmd']:
        s=b.decode('utf-8',errors='replace');out['relevant_lines']=[l[:400] for l in s.splitlines() if re.search(r'read\\.|read_|feeding|buzz|pass|treatment|site|date|pollinat|light',l,re.I)][:80]
    return out
def guenat():
    r={'doi':'10.1002/ece3.9990','pmcid':'PMC10111172','supplements':[]}
    try:
        b=get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10111172/fullTextXML',5*2**20)
        root=ET.fromstring(b)
        r['xml_sha256']=hashlib.sha256(b).hexdigest()
        r['availability']=[' '.join(''.join(s.itertext()).split())[:2500] for s in root.findall('.//sec') if re.search('data availability',str(s.findtext('title','')),re.I)]
        r['links']=[{'href':x.attrib.get('{http://www.w3.org/1999/xlink}href'),'text':''.join(x.itertext())[:200]} for x in root.findall('.//ext-link') if re.search('data|dryad|zenodo|figshare|github|osf',str(x.attrib),re.I)]
        r['light_reference_candidates']=[{'text':' '.join(''.join(x.itertext()).split())[:500],'doi':[p.text for p in x.findall('.//pub-id') if p.attrib.get('pub-id-type')=='doi']} for x in root.findall('.//ref') if re.search(r'light (pollution|at night)|artificial light|nocturnal pollinat|streetlight|nighttime light', ''.join(x.itertext()),re.I)]
        log('GUENAT_XML',r)
    except Exception as e:r['xml_error']=repr(e)
    try:
        b=get('https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10111172/supplementaryFiles',60*2**20)
        r['supplement_archive_sha256']=hashlib.sha256(b).hexdigest()
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for x in z.infolist():
                if x.is_dir():continue
                q={'name':x.filename,'bytes':x.file_size}
                if x.file_size<=25*2**20 and Path(x.filename).suffix.lower() in ['.xlsx','.csv','.docx','.zip','.r','.txt','.tsv']:
                    try:q.update(describe(x.filename,z.read(x)))
                    except Exception as e:q['error']=repr(e)
                r['supplements'].append(q);log('GUENAT_SUPP',q)
    except Exception as e:r['supplement_error']=repr(e)
    return r
def buddendorf():
    doi='10.34894/ISBN94';r={'doi':doi,'files':[]}
    try:
        m=json.loads(get('https://dataverse.nl/api/datasets/:persistentId/?persistentId=doi:'+doi,5*2**20))['data']['latestVersion']
        r['version']=[m.get('versionNumber'),m.get('versionMinorNumber')]
        for v in m['files']:
            f=v['dataFile'];q={'id':f['id'],'name':f['filename'],'size':f.get('filesize'),'checksum':f.get('checksum'),'restricted':v.get('restricted',False)}
            try:
                if q['restricted']:raise ValueError('restricted file; no access attempted')
                if q['size'] and q['size']>60*2**20:raise ValueError('size gate')
                b=get(f'https://dataverse.nl/api/access/datafile/{q["id"]}?format=original')
                ck=q['checksum'] or {};ty=ck.get('type','').lower().replace('-','')
                if ty in hashlib.algorithms_available:assert hashlib.new(ty,b).hexdigest()==ck['value']
                q.update(describe(q['name'],b));q['checksum_verified']=ty in hashlib.algorithms_available
                (OUT/('buddendorf_'+re.sub('[^A-Za-z0-9._-]','_',q['name']))).write_bytes(b)
            except Exception as e:q['error']=repr(e)
            r['files'].append(q);log('BUDDENDORF_FILE',q)
    except Exception as e:r['error']=repr(e)
    return r
def candidates():
    # Record all reports and retain a transparent high-recall lexical ranking.
    # No inferred eligibility from title-only match.
    q=pd.read_csv(ROOT/'search/combined_search_records.csv',keep_default_na=False)
    u=pd.read_csv(ROOT/'search/unified_review_inventory.csv',keep_default_na=False)
    cols=list(q.columns);log('CANDIDATE_SCHEMA',{'records':len(q),'cols':cols,'first':q.head(1).to_dict('records')})
    # Identify explicit record key/title fields, fail rather than use a guessed join.
    title=next((x for x in ['title','article_title'] if x in cols),None)
    key=next((x for x in ['report_key'] if x in cols),None)
    if title is None or key is None:return {'status':'schema_hold','columns':cols}
    terms={'pollination':r'pollinat|flower.visit|seed.set|fruit.set|pollen (transport|deposition|receipt)',
           'predation':r'predat|feeding buzz|forag|prey|herbivor|parasit|food.web|trophic',
           'emergence':r'emergence|aquatic.*insect|insect.*aquatic|chironomid',
           'manipulation':r'experiment|manipulat|treatment|illumination|lighting|artificial light|light at night'}
    rows=[]
    for k,g in q.groupby(key):
        s=' '.join(sorted(set(g[title].astype(str))))
        tags=[n for n,pat in terms.items() if re.search(pat,s,re.I)]
        rows.append({'report_key':k,'titles':s,'tags':';'.join(tags),'priority':int('manipulation' in tags and any(x in tags for x in ['pollination','predation','emergence'])),'pollination_priority':int('pollination' in tags and 'manipulation' in tags)})
    d=u.merge(pd.DataFrame(rows),on='report_key',how='left',validate='1:1')
    d['priority']=d.priority.fillna(0).astype(int);d['pollination_priority']=d.pollination_priority.fillna(0).astype(int)
    d['screening_decision']='priority_only_not_final_eligibility'
    d.to_csv(OUT/'candidate_priority.csv',index=False)
    p=d[d.priority.eq(1)]
    return {'status':'ranked_not_adjudicated','union_reports':len(d),'records_with_title':int(d.titles.notna().sum()),'priority_reports':len(p),'pollination_priority':int(d.pollination_priority.sum()),'pollination_titles':p[p.pollination_priority.eq(1)][['report_key','titles','coverage_status']].to_dict('records')}
def main():
    a=guenat();b=buddendorf();c=candidates()
    (OUT/'gates.json').write_text(json.dumps({'guenat':a,'buddendorf':b,'candidate_priority':c},indent=2,ensure_ascii=False))
    log('GATE_DONE',{'guenat_supplements':len(a['supplements']),'guenat_error':a.get('supplement_error'),'buddendorf_files':len(b['files']),'buddendorf_error':b.get('error'),'candidates':c})
if __name__=='__main__':main()
