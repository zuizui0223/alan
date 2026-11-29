#!/usr/bin/env python3
"""Check the two author-distributed European EIV formats; never infer an unverified column."""
from pathlib import Path
import hashlib,json,time,sys
import requests,pandas as pd,openpyxl
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
urls={'csv':'https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv',
      'zenodo':'https://zenodo.org/records/7427088/files/Indicator.values-tables-2022-11-07-Zenodo.v2.xlsx?download=1'}
def get(url,path):
    for attempt in range(2):
        try:
            r=requests.get(url,timeout=(15,45));r.raise_for_status()
            b=r.content
            if len(b)>30*1024*1024:raise ValueError('size gate')
            path.write_bytes(b)
            return b
        except Exception:
            if attempt:raise
            time.sleep(2)
data={}
for key,url in urls.items():
    try:
        p=Path('/tmp')/('eiv.csv' if key=='csv' else 'eiv.xlsx');b=get(url,p)
        rec={'url':url,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'md5':hashlib.md5(b).hexdigest()}
        if key=='csv':
            x=pd.read_csv(p,index_col=0,encoding='latin1')
            rec.update(rows=len(x),columns=x.columns.tolist(),numeric_moist=int(pd.to_numeric(x.MOIST,errors='coerce').between(1,12).sum()),
                        prior_sha_match=rec['sha256']=='ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba')
        else:
            assert rec['md5']=='3519d41639647dde8d80042fc98b2ef5'
            wb=openpyxl.load_workbook(p,read_only=True,data_only=True)
            rec['sheets']=[{'name':s.title,'rows':s.max_row,'cols':s.max_column,
                'first_rows':[[str(v) if v is not None else '' for v in row] for row in s.iter_rows(min_row=1,max_row=7,min_col=1,max_col=min(16,s.max_column),values_only=True)]} for s in wb.worksheets]
        data[key]=rec
    except Exception as e:data[key]={'url':url,'error':repr(e)}
    print('EIV_SOURCE_'+key.upper()+'='+json.dumps(data[key],separators=(',',':')),flush=True)
(out/'original_gate.json').write_text(json.dumps(data,indent=2))
