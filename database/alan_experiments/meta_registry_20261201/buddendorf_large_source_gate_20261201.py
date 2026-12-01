#!/usr/bin/env python3
"""Large public archive acquisition with published SHA1 and bounded schema audit.
Do not execute author code. Do not infer detector-night non-detections from
absence of rows. Original source files remain outside Git."""
import sys,hashlib,json,re
from pathlib import Path
import requests,pandas as pd
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
RAW=Path('/tmp/alan-buddendorf');RAW.mkdir(exist_ok=True)
FILES={
'df_bat_buzzes_raw.csv':(478273,137683673,'9c8209749febf14494021a79d9e91dd557d939ac'),
'LoN_species.csv':(478278,304388360,'1004a6bc6e7bd86294f07c3dbcf10cc75daf0a74'),
'02_load_and_clean_raw_data.R':(478263,34323,'65c8d821caf5cfe05d98f74dbdf1aee5e747338d'),
'06_GLMM_total_feeding_buzz_activity.R':(478270,3856,'2042ebc933d53ee829ac31aa915feea5a51b9b22')}
def acquire(name):
    fid,size,expected=FILES[name]
    path=RAW/name;sha1=hashlib.sha1();sha256=hashlib.sha256();n=0
    with requests.get(f'https://dataverse.nl/api/access/datafile/{fid}?format=original',stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        with path.open('wb') as f:
            for b in r.iter_content(2**20):
                n+=len(b)
                if n>size:raise ValueError('size exceeds original metadata')
                f.write(b);sha1.update(b);sha256.update(b)
    assert n==size and sha1.hexdigest()==expected,(name,n,sha1.hexdigest())
    return path,{'name':name,'id':fid,'bytes':n,'sha1':expected,'sha256':sha256.hexdigest()}
def log(k,v):print(k+'='+json.dumps(v,ensure_ascii=True,separators=(',',':')),flush=True)
def main():
    out={}
    # Read complete author code in bounded chunks, identify actual deployment
    # and denominator logic before deciding the estimand. No external execution.
    for name in ['02_load_and_clean_raw_data.R','06_GLMM_total_feeding_buzz_activity.R','df_bat_buzzes_raw.csv','LoN_species.csv']:
        try:
            p,q=acquire(name)
            if name.endswith('.R'):
                s=p.read_text(encoding='utf-8',errors='replace').splitlines()
                q['line_count']=len(s)
                q['relevant_ranges']=[]
                if name.startswith('02'):
                    # Report exact short windows around deployment and zero
                    # construction; preserve source line numbers.
                    hits=[i for i,x in enumerate(s) if re.search('deployments|fail_flag|df_buzz_perc|df_buzz <-|df_buzz_complete|df_sono <-|complete\\(|replace_na|nights.*0|confidence.*[0-9]|Pipistrellus pipistrellus|Pipistrellus_pipistrellus',x,re.I)]
                    use=sorted({j for i in hits for j in range(max(0,i-4),min(len(s),i+8))})
                    q['relevant_ranges']=[[i+1,s[i][:500]] for i in use[:220]]
                else:q['relevant_ranges']=[[i+1,x[:500]] for i,x in enumerate(s)]
                (OUT/name).write_bytes(p.read_bytes())
            else:
                # Count actual rows and category frequencies with chunks.
                # No dataset rows copied into repository. Headers and first two
                # source rows only for schema identification.
                from collections import Counter
                d0=pd.read_csv(p,nrows=2)
                q['columns']=list(d0.columns);q['first_rows']=d0.fillna('').astype(str).to_dict('records')
                cols=[k for k in d0 if re.search(r'category|species|confidence|order|taxon|type|class',k,re.I)]
                counts={k:Counter() for k in cols};n=0
                for d in pd.read_csv(p,chunksize=150000,usecols=cols or [d0.columns[0]],low_memory=False):
                    n+=len(d)
                    for k in cols:counts[k].update(d[k].fillna('<NA>').astype(str))
                q['rows']=n;q['category_counts']={k:dict(v.most_common(30)) for k,v in counts.items()};q['category_levels']={k:len(v) for k,v in counts.items()}
            out[name]=q;log('BUD_LARGE',q)
        except Exception as e:
            out[name]={'name':name,'error':repr(e)};log('BUD_LARGE',out[name])
    (OUT/'source_gate.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
if __name__=='__main__':main()
