"""Londo field-derived groundwater affinity, separate from Ellenberg F.
W/F obligate vs V/K/P non-obligate; H hydrophytes excluded primary, included sensitivity.
No inference for unclassified species; same support before/after adjustment."""
from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent))
from ndmi30.fit import join,balance,matrix,gram,moment,T
trait=pd.read_csv(P/'groundwater_traits.csv').set_index('sp').londo_category
p=pd.read_csv(P/'site_metrics.csv').query("period=='matched5' and timing=='may_vs_jul'")
p=p[(p.base_pixels>=10)&(p.common_pixels>=.5*p.base_pixels)].copy()
p['ndmi0']=(p.early0+p.late0)/2;p['ndmi1']=(p.early1+p.late1)/2
p['tim0']=p.early0-p.late0;p['tim1']=p.early1-p.late1
b={c:join(c).merge(pd.read_csv(f'moisture/{c}_moisture.csv').query("variant=='main'")[['j','soil0','soil1','earlysoil0','earlysoil1','latesoil0','latesoil1']],on='j',validate='m:1') for c in ['UK','BE']}
rows=[];support=[]
for aquatic in [False,True]:
 pool=trait[trait.isin(list('WFVKP')+(['H'] if aquatic else []))].index
 z=trait.isin(['W','F']+(['H'] if aquatic else [])).astype(float)
 for mask in ['nonperm','wetveg']:
  for mode in ['full','broad']:
   name=f"{'include_H' if aquatic else 'exclude_H'}_{mask}_{mode}"
   samples={}
   for c,x in b.items():
    x=x[x.sp.isin(pool)].merge(p[(p.country==c)&(p['mask']==mask)].drop(columns='country'),on='j',validate='m:1')
    if mode=='full':x=x[x.grass10n>=2]
    samples[c]=balance(x)
   while True:
    common=set.intersection(*(set(x.sp) for x in samples.values()))
    samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
    if all(set(x.sp)==common for x in samples.values()):break
   for c,x in samples.items():
    for adjust in [False,True]:
     if adjust:T['gwd']=z.reindex(T.index)
     A=matrix(x,mode,True,False,False)
     # Same timing model as preceding analysis, now with groundwater affinity interactions.
     for tr in T.columns:
      v=x.sp.map(T[tr]);L=x.light/10
      for term,u in [('season_base',x.tim0*10),('season_shift',(x.tim1-x.tim0)*10),('soil_season_base',x.earlysoil0-x.latesoil0),('soil_season_shift',(x.earlysoil1-x.latesoil1)-(x.earlysoil0-x.latesoil0))]:
       A[tr+'_'+term]=v*u;A[tr+'_'+term+'_light']=v*u*L
     if adjust:T.drop(columns='gwd',inplace=True)
     keys=list(A);V=np.column_stack(list(A.values()));assert np.isfinite(V).all()
     blocks=np.stack([gram(x.iloc[i],V[i]) for i in x.groupby('block').indices.values()]);M=sum(blocks)
     targets={'spread_timing':'spread_season_shift_light','spread_mean':'spread_ndmi_shortening_light'}
     if adjust:targets.update({'gwd_timing':'gwd_season_shift_light','gwd_mean':'gwd_ndmi_shortening_light'})
     for label,key in targets.items():
      ix=keys.index(key)
      for deletion,N in enumerate([M]+[M-r for r in blocks]):
       xx,xy=moment(N,ix);rows.append([name,'adjusted' if adjust else 'baseline',label,c,deletion,xx,xy])
     support.append([name,'adjusted' if adjust else 'baseline',c,len(common),int(z[list(common)].sum()),x.j.nunique(),len(x),len(blocks)])
     print(support[-1],flush=True)
pd.DataFrame(rows,columns='sample model metric country deletion xx xy'.split()).to_csv(P/'gw_moments.csv',index=False)
pd.DataFrame(support,columns='sample model country species obligate sites series blocks'.split()).to_csv(P/'gw_support.csv',index=False)
