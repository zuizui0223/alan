#!/usr/bin/env python3
"""Author-linked exact v1 archive and supplementary taxonomy inventory.
Read public data only. Do not execute R code or fabricate code mappings."""
import requests,hashlib,io,zipfile,json,sys,re
from pathlib import Path
import pandas as pd
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
def get(u):
    r=requests.get(u,timeout=(15,45));r.raise_for_status()
    if len(r.content)>60*1024**2:raise ValueError('size gate')
    return r.content
def audit():
    out=[]
    for u in ['https://api.figshare.com/v2/articles/23685879/versions/1','https://api.figshare.com/v2/articles/24564775/versions/1']:
        a={'url':u,'files':[]}
        try:
            m=json.loads(get(u));a['meta']={k:m.get(k) for k in ['id','title','doi','version']}
            for f in m.get('files',[]):
                v={k:f.get(k) for k in ['id','name','size','download_url','supplied_md5']}
                try:
                    b=get(f['download_url'])
                    assert len(b)==f['size'] and hashlib.md5(b).hexdigest()==(f.get('supplied_md5') or f.get('computed_md5'))
                    v['sha256']=hashlib.sha256(b).hexdigest()
                    ext=Path(f['name']).suffix.lower()
                    if ext=='.zip':
                        with zipfile.ZipFile(io.BytesIO(b)) as z:v['members']=[x.filename for x in z.infolist() if not x.is_dir()]
                    elif ext in ['.csv','.tsv','.txt']:
                        try:
                            d=pd.read_csv(io.BytesIO(b),sep=None,engine='python')
                            v.update(rows=len(d),columns=list(d.columns))
                        except Exception:pass
                    elif ext=='.r':
                        s=b.decode('utf-8',errors='replace')
                        # Explicit source mapping lines only.
                        v['potential_mapping_lines']=[l[:400] for l in s.splitlines() if re.search(r'Apis|mellifera|Bombus|species.name|taxon|ratesbee|seed21species|\\bH1\\b',l,re.I)][:100]
                except Exception as e:v['error']=repr(e)
                a['files'].append(v)
        except Exception as e:a['error']=repr(e)
        out.append(a);print('VERSION_AUDIT='+json.dumps(a,separators=(',',':'),ensure_ascii=True),flush=True)
    return out
if __name__=='__main__':(OUT/'results.json').write_text(json.dumps(audit(),indent=2))
