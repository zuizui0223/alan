import os,glob,json
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from pyproj import Transformer
from be import g as be
def xy(x):
    return np.array(Transformer.from_crs(4326,3035,always_xy=True).transform(x.lon,x.lat)).T/1000
uk=pd.DataFrame(json.load(open('ea.json'))['items']).dropna(subset=['lat','long']).rename(columns={'long':'lon','notation':'station'})
def process(C,g):
    files=glob.glob('raw/be????-*.csv' if C=='BE' else 'raw/*-gw-*.csv')
    rows=[]
    for f in sorted(files):
        a=pd.read_csv(f)
        if not len(a):continue
        if C=='BE':a=a[~a.quality.isin(['twijfelachtig','slecht','onbetrouwbaar'])]
        t=pd.to_datetime(a.date,errors='coerce')
        a=a.assign(y=t.dt.year,m=t.dt.month,v=pd.to_numeric(a.value,errors='coerce')).query('1992<=y<=2024 and -100<v<1000')
        if a.empty:continue
        z=a.groupby(['y','m']).v.median().reset_index()
        z['r']=z.v-z.groupby('m').v.transform('median')
        for n in [3,6,9]:
            q=z.groupby('y').r.agg(['median','count']).query('count>=@n')
            if len(q)<10 or np.ptp(q.index.values)<15:continue
            slope=np.polyfit(q.index.values-2000,q['median'],1)[0]*10
            rows.append([a.station.iloc[0],n,len(q),q.index.min(),q.index.max(),slope,os.path.basename(f)])
    z=pd.DataFrame(rows,columns='station n years first last slope src'.split()).sort_values(['years','src'],ascending=[False,True]).drop_duplicates(['station','n']).merge(g[['station','lon','lat']])
    print(C,len(files),z.groupby('n').slope.describe(),flush=True)
    x=pd.read_csv('../'+C+'_private.csv')
    for n,r in z.groupby('n'):
        d,i=cKDTree(xy(r)).query(xy(x))
        x[f'd{n}']=d
        x[f'level{n}']=r.slope.values[i]
        x[f'well{n}']=i
        x[f'last{n}']=r['last'].values[i]
        x[f'first{n}']=r['first'].values[i]
        print(n,[(k,int((d<=k).sum()),len(set(i[d<=k]))) for k in [1,3,5,10,20]])
    x.drop(columns=['ix','lon','lat']).to_csv(C+'gw.csv',index=False)
if __name__=='__main__':
 process('UK',uk);process('BE',be)
