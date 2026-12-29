"""Fixed common pixels for both periods and both seasons, native 30m NDMI."""
from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'ndmi30'))
from metrics import make_masks,read_layers
d=pd.read_csv(P.parent/'ndmi30/site_index.csv')
masks=make_masks(); layers=read_layers('ndwi.gao')
years={'matched5':([2000,2001,2003,2004,2005],[2017,2018,2020,2021,2022]),'endpoint':([2000],[2022])}
rows=[]
for period,(old,new) in years.items():
 for spec,a,b in [('may_vs_jul',[5],[7])]+([('spring_vs_summer',[3],[5,7])] if period=='endpoint' else []):
  # Every pixel must have >=ceil(nYears/2) per individual bimonth, both eras.
  means={};common=np.ones_like(next(iter(masks.values())),bool)
  for e,ys in enumerate([old,new]):
   for month in a+b:
    v=np.stack([layers[y,month] for y in ys]); valid=v<=250; n=valid.sum(0)
    common &= n>=int(np.ceil(len(ys)/2))
    means[e,month]=(np.divide(np.where(valid,v,0).sum(0),n,out=np.full(n.shape,np.nan),where=n>0)-125)/125
  for mask in ['nonperm','wetveg']:
   M=masks[mask]; valid=M&common; n=valid.sum((1,2));nbase=M.sum((1,2))
   vals=[]
   for monthset in [a,b]:
    for e in [0,1]:
     u=np.mean([means[e,k] for k in monthset],axis=0)
     vals.append(np.divide(np.where(valid,u,0).sum((1,2)),n,out=np.full(len(n),np.nan),where=n>0))
   for i,r in enumerate(d.itertuples()):rows.append([r.country,r.j,period,spec,mask,nbase[i],n[i],*[v[i] for v in vals]])
q=pd.DataFrame(rows,columns='country j period timing mask base_pixels common_pixels early0 early1 late0 late1'.split())
q.to_csv(P/'site_metrics.csv',index=False)
q=q[(q.base_pixels>=10)&(q.common_pixels>=.5*q.base_pixels)].copy()
q['early_loss']=q.early0-q.early1;q['late_loss']=q.late0-q.late1
q['mean_loss']=(q.early_loss+q.late_loss)/2;q['timing_shift']=q.late_loss-q.early_loss
q['late_more_dry']=(q.timing_shift>0).astype(float)
q.groupby(['country','period','timing','mask']).agg(sites=('j','size'),early_loss=('early_loss','mean'),late_loss=('late_loss','mean'),mean_loss=('mean_loss','mean'),timing_shift=('timing_shift','mean'),late_more_dry=('late_more_dry','mean')).reset_index().to_csv(P/'landscape.csv',index=False)
