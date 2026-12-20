from scipy.spatial import cKDTree
from pyproj import Transformer
import pandas as pd,numpy as np,zipfile,time,os
tf=Transformer.from_crs(4326,3035,always_xy=True)
def xy(d):
 return np.array(tf.transform(d.th_long,d.th_lat)).T/1000
def records(y):
 f=f'raw/L{y}.zip'
 while not zipfile.is_zipfile(f):time.sleep(3)
 cols='point_id nuts0 th_lat th_long obs_type lc1 grazing'.split()
 a=pd.read_csv(f,usecols=cols,low_memory=False,encoding='latin1')
 a=a[a.nuts0.isin(['UK','BE']) & a.grazing.isin(['Signs of grazing','No signs of grazing']) & a.obs_type.str.startswith('In situ <',na=False)].copy()
 a['g']=a.grazing.eq('Signs of grazing').astype(float)
 a['yr']=y
 print(y,a.groupby('nuts0').g.agg(['size','mean']),flush=True)
 return a
z=pd.concat([records(y) for y in [2009,2012,2015,2018]])
for c in ['BE','UK']:
 x=pd.read_csv('../'+c+'_private.csv').rename(columns={'lat':'th_lat','lon':'th_long'})
 X=xy(x)
 for sub,dat in [('all',z[z.nuts0==c]),('grass',z[(z.nuts0==c)&z.lc1.str.startswith('E',na=False)])]:
    y=dat.groupby(['point_id','yr']).g.mean().unstack()
    pts=dat.groupby('point_id')[['th_lat','th_long']].mean()
    early=y[[2009,2012]].mean(axis=1)
    late=y[[2015,2018]].mean(axis=1)
    keep=early.notna()&late.notna()
    d=pts[keep].assign(base=early[keep],trend=late[keep]-early[keep])
    print(c,sub,len(d),flush=True)
    tree=cKDTree(xy(d))
    for rad in [3,5,10]:
        q=tree.query_ball_point(X,rad)
        x[sub+str(rad)+'n']=[len(p) for p in q]
        for k in ['base','trend']:
            a=d[k].values
            x[sub+str(rad)+k]=[a[p].mean() if len(p) else np.nan for p in q]
    print(x[sub+'5n'].describe(),flush=True)
 x.drop(columns=['ix','th_lat','th_long']).to_csv(c+'graze.csv',index=False)
