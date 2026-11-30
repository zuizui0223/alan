#!/usr/bin/env python3
"""Inspect publicly released source files for Wang et al. 2024 Nature Communications.
No assumption of per-species single-visit data until verified."""
import hashlib,io,json,sys,zipfile,re,time
from pathlib import Path
import requests,pandas as pd
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
API='https://api.figshare.com/v2/articles/24564775'
def get(url):
    for i in range(3):
        try:r=requests.get(url,timeout=(20,60));r.raise_for_status();return r
        except requests.RequestException:
            if i==2:raise
            time.sleep(2**i)
def describe(d):
    return {'rows':len(d),'columns':list(map(str,d.columns)),
       'nonmissing':{str(k):int(d[k].notna().sum()) for k in d},
       'categorical':{str(k):{str(v):int(n) for v,n in d[k].value_counts(dropna=False).items()} for k in d if 0<d[k].nunique(dropna=False)<=30},
       'first_rows':d.head(3).fillna('').astype(str).to_dict('records')}
def inspect(name,b):
    ext=Path(name).suffix.lower()
    if ext in ['.xlsx','.xls']:
        x=pd.ExcelFile(io.BytesIO(b));return {'sheets':{s:describe(pd.read_excel(x,sheet_name=s)) for s in x.sheet_names}}
    if ext in ['.csv','.tsv','.txt']:
        for enc in ['utf-8-sig','gb18030','latin1']:
            try:return {'table':describe(pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding=enc))}
            except (UnicodeError,ValueError,pd.errors.ParserError):pass
    if ext=='.zip':
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            info=[]
            for f in z.infolist():
                if f.is_dir():continue
                x={'name':f.filename,'bytes':f.file_size}
                if f.file_size<=20*2**20 and Path(f.filename).suffix.lower() in ['.xlsx','.csv','.tsv','.txt']:
                    try:x.update(inspect(f.filename,z.read(f)))
                    except Exception as e:x['error']=repr(e)
                info.append(x)
        return {'members':info}
    return {'status':'no_tabular_inspection'}
def main():
    meta=get(API).json()
    out={'article':{k:meta.get(k) for k in ['id','title','doi','version','license','published_date']},'files':[]}
    assert str(meta['id'])=='24564775'
    print('TIBET_META='+json.dumps(out['article'],ensure_ascii=True),flush=True)
    for f in meta['files']:
        e={k:f.get(k) for k in ['id','name','size','supplied_md5','download_url']}
        try:
            if f['size']>80*2**20:raise ValueError('80MiB gate')
            b=get(f['download_url']).content
            assert len(b)==f['size']
            e['sha256']=hashlib.sha256(b).hexdigest()
            md5=hashlib.md5(b).hexdigest()
            assert md5==(f.get('supplied_md5') or f.get('computed_md5'))
            e['verified_bytes']=len(b);e['downloaded']=True
            e.update(inspect(f['name'],b))
        except Exception as x:e['error']=repr(x)
        out['files'].append(e)
        # Log compact schema only; complete table summaries in artifact.
        def compact(x):
            q={k:v for k,v in x.items() if k not in ['first_rows','nonmissing','categorical']}
            if 'sheets' in q:q['sheets']={k:compact(v) for k,v in q['sheets'].items()}
            if 'table' in q:q['table']=compact(q['table'])
            if 'members' in q:q['members']=[compact(z) for z in q['members']]
            return q
        print('TIBET_FILE='+json.dumps(compact(e),ensure_ascii=True,separators=(',',':')),flush=True)
    (OUT/'source_gate.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
