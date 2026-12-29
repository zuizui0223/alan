"""Joint early/late change model, estimating seasonal redistribution independent of mean loss."""
from pathlib import Path
import sys,io,base64
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent))
from ndmi30.fit import join,balance,matrix,gram,moment,T
p=pd.read_csv(P/'site_metrics.csv')
p=p[(p.base_pixels>=10)&(p.common_pixels>=.5*p.base_pixels)].copy()
# baseline NDMI level & seasonal contrast; loss = decrease (positive drying).
p['ndmi0']=(p.early0+p.late0)/2;p['ndmi1']=(p.early1+p.late1)/2
p['tim0']=p.early0-p.late0;p['tim1']=p.early1-p.late1
b={c:join(c).merge(pd.read_csv(f'moisture/{c}_moisture.csv').query("variant=='main'")[['j','soil0','soil1','earlysoil0','earlysoil1','latesoil0','latesoil1']],on='j',validate='m:1') for c in ['UK','BE']}
out=[];support=[];omit=[];names=[]
for (period,timing,mask),q in p.groupby(['period','timing','mask']):
 for mode in ['full','broad']:
  name=f'{period}_{timing}_{mask}_{mode}'
  samples={}
  for c,x in b.items():
   x=x.merge(q[q.country==c].drop(columns='country'),on='j',validate='m:1')
   if mode=='full':x=x[x.grass10n>=2]
   samples[c]=balance(x)
  while True:
   common=set.intersection(*(set(x.sp) for x in samples.values()))
   samples={c:balance(x[x.sp.isin(common)]) for c,x in samples.items()}
   if all(set(x.sp)==common for x in samples.values()):break
  for c,x in samples.items():
   if x.empty:raise RuntimeError('no support')
   A=matrix(x,mode,True,False,False)
   # 0.1 NDMI units; positive delta means late-season drying became stronger than early.
   for tr in T.columns:
    z=x.sp.map(T[tr]);L=x.light/10
    for term,v in [('season_base',x.tim0*10),('season_shift',(x.tim1-x.tim0)*10),
                   ('soil_season_base',x.earlysoil0-x.latesoil0),
                   ('soil_season_shift',(x.earlysoil1-x.latesoil1)-(x.earlysoil0-x.latesoil0))]:
     A[tr+'_'+term]=z*v;A[tr+'_'+term+'_light']=z*v*L
   keys=list(A);target=keys.index('spread_season_shift_light');mean=keys.index('spread_ndmi_shortening_light')
   V=np.column_stack(list(A.values()));assert np.isfinite(V).all()
   blocks=np.stack([gram(x.iloc[i],V[i]) for i in x.groupby('block').indices.values()]);M=sum(blocks)
   for metric,ix in [('timing',target),('mean',mean)]:
    for deletion,N in enumerate([M]+[M-r for r in blocks]):
     xx,xy=moment(N,ix);out.append([name,metric,c,deletion,xx,xy])
   xx,_=moment(M,target);s=x.drop_duplicates('j');shift=s.tim1-s.tim0
   support.append([name,c,len(common),len(s),len(x),len(blocks),int((shift>0).sum()),int(((shift>0)&(s.up==1)).sum()),xx/M[target,target] if M[target,target]>0 else np.nan])
   if period=='matched5' and mode=='full':
    i,j=np.triu_indices(len(keys));buf=io.BytesIO();np.savez_compressed(buf,tri=blocks[:,i,j],n=len(keys),target=target,mean=mean)
    enc=base64.b64encode(buf.getvalue()).decode()
    for k in range(0,len(enc),50000):(P/f'gram_{name}_{c}_{k//50000:03}.b64').write_text(enc[k:k+50000])
   if period=='matched5':
    for sp in sorted(common):
     k=x.sp.ne(sp).to_numpy();sub=x[k];vv=V[k];N=sum(gram(sub.iloc[i],vv[i]) for i in sub.groupby('block').indices.values())
     xx,xy=moment(N,target);omit.append([name,c,sp,xx,xy])
   print(support[-1],flush=True)
pd.DataFrame(out,columns='sample metric country deletion xx xy'.split()).to_csv(P/'moments.csv',index=False)
pd.DataFrame(support,columns='sample country species sites series blocks later_drying bright_later_drying residual_information_fraction'.split()).to_csv(P/'support.csv',index=False)
pd.DataFrame(omit,columns='sample country omitted xx xy'.split()).to_csv(P/'omit.csv',index=False)
