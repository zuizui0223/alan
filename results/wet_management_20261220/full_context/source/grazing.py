from scipy.spatial import cKDTree
from pyproj import Transformer
import pandas as pd,numpy as np,zipfile,time,os
tf=Transformer.from_crs(4326,3035,always_xy=True)
def xy(d):
 return np.array(tf.transform(d.th_long,d.th_lat)).T/1000
def records(y):
 parts=[]
 for c in ['BE','UK']:
    a=pd.read_csv(f'raw/{c}{y}.csv',low_memory=False)
    a=a.rename(columns=str.lower)
    if y!=2018: a=a.rename(columns={'land_mngt':'grazing'})
    if y==2009: a['th_long']=a.th_long.abs()*np.where(a.th_ew=='W',-1,1)
    a=a[a.nuts0.eq(c)&a.obs_type.eq(1)&a.grazing.isin([1,2])].copy()
    a['grazing']=a.grazing.map({1:'Signs of grazing',2:'No signs of grazing'})
    parts.append(a[['point_id','nuts0','th_lat','th_long','lc1','grazing']])
 a=pd.concat(parts,ignore_index=True)
 a['g']=a.grazing.eq('Signs of grazing').astype(float)
 a['yr']=y
 print(y,a.groupby('nuts0').g.agg(['size','mean']),flush=True)
 return a
z=pd.concat([records(y) for y in [2009,2012,2015,2018]])
import sys
for c in sys.argv[1:] or ['BE','UK']:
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
