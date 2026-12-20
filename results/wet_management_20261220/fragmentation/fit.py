import sys
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
p=Path(__file__).resolve().parent
roster=pd.read_csv('roster.csv').query('rh and spread>0').set_index('sp')
controls='temp rain temp0 rain0 built built0 effort days start span years spring summer autumn'.split()
rows=[];support=[]
for c in (sys.argv[1:] or ['UK','BE']):
 x=pd.read_csv('UK_/'+c+'_exact.csv').merge(pd.read_csv(c+'_water.csv'),on='j',validate='m:1').merge(pd.read_csv('UK_/'+c.lower()+'_rates.csv')[['sp','j']+controls],on=['j','sp'],validate='1:1')
 x=x.merge(pd.read_csv('ctx/fragment_'+c+'.csv').query('country==@c'),on='j',validate='m:1')
 x=x.merge(pd.read_csv('ctx/'+c+'graze.csv'),on='j',validate='m:1')
 x=x[x.grass10n>=2].copy()
 x=x[x.sp.isin(roster.index)&(x.valid>=.8)].copy()
 x=x[x.groupby('cell').up.transform('nunique')==2].copy()
 n=x.groupby(['cell','up']).j.transform('size')
 x['w']=n.groupby(x.cell).transform('min')/n
 assert set(x.sp)==set(roster.index)
 for sample,exposure in [('split','split'),('split_omit_grasses','split'),('split_omit_iris_mentha','split'),('loss_omit_grasses','sloss'),('loss_omit_iris_mentha','sloss'),('split_wide','widesplit'),('loss','sloss'),('wet_loss','sloss'),('fraction','t0'),('small','t0'),('near_loss','near_sloss'),('near_small','near_t0')]:
  s=x.copy()
  if 'omit_' in sample:
   excluded=['Glyceria maxima','Phalaris arundinacea'] if sample.endswith('grasses') else ['Iris pseudacorus','Mentha aquatica']
   s=s[~s.sp.isin(excluded)].copy()
  if sample in ['fraction','wet_loss']:
   s=s[s.s0>0].copy()
   s=s[s.groupby('cell').up.transform('nunique')==2].copy()
   counts=s.groupby(['cell','up']).j.transform('size')
   s['w']=counts.groupby(s.cell).transform('min')/counts
  if sample=='wet_loss':
   assert s.s0.min()>0
  if sample.startswith('split'):
   initial='wide0' if sample=='split_wide' else 'veg0'
   s=s[s[initial]>0].copy()
   s=s[s.groupby('cell').up.transform('nunique')==2].copy()
   counts=s.groupby(['cell','up']).j.transform('size');s['w']=counts.groupby(s.cell).transform('min')/counts
  space='near_' if sample.startswith('near') else ''
  # Binary exposures keep the interaction in recording-rate units.
  e=(s[exposure]>0).astype(float); u=s.up
  if sample=='fraction':e=s.t0/s.s0
  area=np.log1p(10*s[space+'s0'])
  X={'y':s.change}
  for trait in ['spread','F','wind','height','offspring']:
   a=roster[trait]
   if trait in ['spread','height','offspring']:a=np.log(a)
   z=s.sp.map((a-a.mean())/a.std(ddof=0))
   for name,v in dict(light=u,exposure=e,overlap=e*u,area=area,area_light=area*u).items():X[trait+name]=z*v
   initial='wide0' if sample=='split_wide' else 'veg0'
   loss='wideloss' if sample=='split_wide' else 'vegloss'
   for k in [initial,loss]:
    X[trait+k]=z*np.log1p(10*s[k]);X[trait+k+'light']=X[trait+k]*u
   if sample.startswith(('split','loss')) or sample in ['wet_loss','near_loss']:
    other=(s.sloss>0).astype(float) if sample.startswith('split') else (s.split>0).astype(float)
    X[trait+'other']=z*other; X[trait+'other_light']=z*other*u
   for k in ['grass10base','grass10trend']:
    X[trait+k]=z*s[k];X[trait+k+'light']=X[trait+k]*u
   if trait in ['spread','F']:
    for k in controls:X[trait+k]=z*s[k]
  m=np.column_stack(list(X.values()));w=s.w.values
  for _ in range(4000):
   change=0
   for col in ['j','cell']:
    ix=pd.factorize(s[col])[0];den=np.bincount(ix,weights=w)
    for v in m.T:
     shift=np.bincount(ix,weights=w*v)/den
     change=max(change,abs(shift).max());v-=shift[ix]
   if change<1e-9:break
  assert change<1e-9
  b=s.block.values
  m*=np.sqrt(w[:,None])
  blocks=np.unique(b)
  for h,group in enumerate([None,*blocks]):
   a=m if group is None else m[b!=group]
   y=a[:,0];Z=a[:,1:];k=list(X).index('spreadoverlap')-1
   cov=np.delete(Z,k,axis=1);v=Z[:,k]
   r=v-cov@np.linalg.lstsq(cov,v,rcond=1e-10)[0]
   if r@r<=1e-6:r[:]=np.nan
   rows.append([sample,c,h,r@r,r@y])
   if sample in ['loss','split','wet_loss']:
    # Exposure coefficient at each light condition. Reparameterize the
    # exposure-by-light column to center light at the chosen arm.
    j=list(X).index('spreadexposure')-1
    for arm,name in [(0,'dim'),(1,'bright')]:
     H=Z.copy();H[:,k]-=arm*H[:,j]
     V=np.delete(H,j,axis=1);b0=H[:,j]
     residual=b0-V@np.linalg.lstsq(V,b0,rcond=1e-10)[0]
     if residual@residual<=1e-6:residual[:]=np.nan
     rows.append([sample+'_'+name,c,h,residual@residual,residual@y])
  sites=s.assign(exposed=e).drop_duplicates('j')
  support.append([sample,c,len(sites),len(s),len(blocks),*[(sites.up.eq(i)&sites.exposed.gt(0).eq(j)).sum() for i in [0,1] for j in [0,1]]])
pd.DataFrame(rows,columns='sample country deletion xx xy'.split()).to_csv(p/'moments.csv',index=False)
pd.DataFrame(support,columns='sample country sites series regions dim0 dim1 up0 up1'.split()).to_csv(p/'support.csv',index=False)
