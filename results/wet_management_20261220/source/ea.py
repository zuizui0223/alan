import requests,json,concurrent.futures as cf,numpy as np,pandas as pd,os
from scipy.spatial import cKDTree
from pyproj import Transformer
def xy(x):
    return np.array(Transformer.from_crs(4326,3035,always_xy=True).transform(x.lon,x.lat)).T/1000
g=pd.DataFrame(json.load(open('ea.json'))['items']).dropna(subset=['lat','long']).rename(columns={'long':'lon'}).reset_index(drop=True)
x=pd.read_csv('../UK_private.csv')
d,i=cKDTree(xy(g)).query(xy(x));g=g.iloc[np.unique(i[d<=10])]
jobs=[]
for r in g.itertuples():
 for m in r.measures:
    u=m['@id'].replace('http:','https:')
    if '-gw-' in u and 'mAOD-qualified' in u:jobs.append((d[i==r.Index].min(),r.notation,u))
def worker(job):
    _,station,u=job
    p={'mineq-date':'1992-01-01','max-date':'2025-01-01','_limit':15000}
    if 'logged' in u:p['time']='09:00:00'
    file='raw/'+u.split('/')[-1]+'.csv'
    if os.path.exists(file):return
    try:
        r=requests.get(u+'/readings.json',params=p,timeout=45);r.raise_for_status()
        a=pd.DataFrame(r.json()['items'])
        if len(a)>=15000:
            parts=[]
            for start in [1992,2000,2008,2016,2024]:
                param=dict({**p,'time':'09:00:00'},**{'mineq-date':str(start)+'-01-01','max-date':str(min(start+8,2025))+'-01-01'})
                resp=requests.get(u+'/readings.json',params=param,timeout=60);resp.raise_for_status()
                z=resp.json()['items'];assert len(z)<15000
                parts.extend(z)
            a=pd.DataFrame(parts)
        if len(a):a=a[a.quality.eq("Good")].copy()
        if not len(a):a=pd.DataFrame(columns=['date','value'])
        a['station']=station;a['series']=u.split('/')[-1]
        a[['station','series','date','value']].to_csv(file,index=False)
        print('ok',len(a),flush=True)
    except Exception as e:print('fail',str(e)[:60],flush=True)
print(len(jobs),flush=True)
with cf.ThreadPoolExecutor(6) as pool:list(pool.map(worker,sorted(jobs)))
