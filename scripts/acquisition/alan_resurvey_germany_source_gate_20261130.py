import csv,io,json,hashlib,zipfile,sys
from pathlib import Path
import requests
import time
import pandas as pd
url='https://idata.idiv.de/ddm/Data/DownloadZip/3514?version=5513'
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
p=Path('/tmp/alan-resurveygermany.zip')
errors=[]
for attempt in range(4):
    try:
        h=hashlib.sha256();n=0
        with requests.get(url,stream=True,timeout=(20,60),headers={'User-Agent':'ALAN vegetation source verification'}) as r:
            r.raise_for_status();print('GERMAN_HTTP='+json.dumps({'url':r.url,'type':r.headers.get('Content-Type'),'length':r.headers.get('Content-Length')}),flush=True)
            with p.open('wb') as f:
                for chunk in r.iter_content(2**20):
                    n+=len(chunk);assert n<300*2**20
                    h.update(chunk);f.write(chunk)
        assert zipfile.is_zipfile(p)
        break
    except (requests.RequestException,AssertionError) as e:
        errors.append(str(e));print('GERMAN_RETRY='+json.dumps({'attempt':attempt+1,'error':str(e)}),flush=True)
        if attempt==3:raise
        time.sleep(2**attempt)
with zipfile.ZipFile(p) as outer:
    nested=[k for k in outer.namelist() if Path(k).name.lower()=='resurveygermany.zip']
    assert len(nested)==1
    payload=outer.read(nested[0]);inner_sha=hashlib.sha256(payload).hexdigest()
with zipfile.ZipFile(io.BytesIO(payload)) as z:
    files=z.namelist();print('GERMAN_FILES='+json.dumps(files),flush=True)
    def load(base):
        matches=[s for s in files if Path(s.replace('\\','/')).name.lower()==base.lower()]
        assert len(matches)==1,(base,matches)
        b=z.read(matches[0])
        for enc in ['utf-8-sig','cp1252','latin1']:
            try:
                return pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding=enc)
            except (UnicodeError,ValueError):continue
        raise ValueError('parse '+base)
    a=load('Header_ReSurveyGermany.csv');v=load('ReSurveyGermany.csv')
    rec={'url':url,'bytes':n,'sha256':h.hexdigest(),'inner_sha256':inner_sha,'files':files,'header_rows':len(a),'species_rows':len(v),'header_columns':a.columns.tolist(),'species_columns':v.columns.tolist()}
    for k in ['YEAR','LOC_METHOD','PRECISION','MANIPULATE','SURF_AREA','RS_PROJECT','PROJECT_ID','RS_SITE','RS_PLOT','LONGITUDE','LATITUDE']:
        if k in a:
            rec[k]={'known':int(a[k].notna().sum()),'unique':int(a[k].nunique())}
            if k in ['YEAR','LOC_METHOD','PRECISION','MANIPULATE']:rec[k]['counts']={str(x):int(y) for x,y in a[k].value_counts(dropna=False).items()}
    for k in ['LAYER','TaxonName','Cover_Perc']:
        if k in v:rec[k]={'known':int(v[k].notna().sum()),'unique':int(v[k].nunique())}
    req=['RS_PROJECT','RS_SITE','RS_PLOT','YEAR','SURF_AREA','LONGITUDE','LATITUDE','PROJECT_ID_RELEVE_NR']
    if set(req)<=set(a.columns):
        q=a.dropna(subset=req).copy();q['YEAR']=pd.to_numeric(q.YEAR,errors='coerce')
        keys=['RS_PROJECT','RS_SITE','RS_PLOT']
        # Count exact one-to-one observations, stable plot size, same published location.
        groups=[]
        for k,g in q.groupby(keys,dropna=False):
            t=g[g.YEAR.between(1992,2024)].sort_values('YEAR')
            if len(t)<2 or t.YEAR.nunique()<2:continue
            if t.duplicated('YEAR').any():continue
            if t.SURF_AREA.nunique()!=1:continue
            if t.LONGITUDE.nunique()!=1 or t.LATITUDE.nunique()!=1:continue
            if 'MANIPULATE' in t and t.MANIPULATE.astype(str).str.upper().isin(['Y','YES','TRUE','1']).any():continue
            groups.append({'project':str(k[0]),'span':float(t.YEAR.max()-t.YEAR.min()),'early':float(t.YEAR.min()),'late':float(t.YEAR.max()),'n':len(t),'permanent':bool('LOC_METHOD' in t and t.LOC_METHOD.astype(str).str.replace(r'\.0$','',regex=True).str.zfill(2).eq('01').all())})
        rec['pair_support']={str(span):{'plots':sum(x['span']>=span for x in groups),'projects':len(set(x['project'] for x in groups if x['span']>=span)),'permanent':sum(x['span']>=span and x['permanent'] for x in groups)} for span in [5,10,15,20]}
        rec['supported_late_years']={str(y):sum(x['late']==y for x in groups) for y in sorted(set(x['late'] for x in groups))}
print('GERMAN_GATE='+json.dumps(rec,separators=(',',':'),allow_nan=False),flush=True)
(out/'german_gate.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
