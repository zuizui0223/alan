import os,sys
from pathlib import Path
p=Path(__file__).resolve().parent
os.chdir(p.parent)
sys.path.insert(0,'ctx')
from water_model import common,fit,reweight,np,pd
data={}
for c,x in zip(['BE','UK'],common('valid>=.8')):
    x=x.merge(pd.read_csv('ctx/veg.csv').query('c==@c'),on='j',validate='m:1')
    data[c]=x.merge(pd.read_csv('ctx/'+c+'graze.csv'),on='j',validate='m:1')
water=['s0','sloss','sdry']
veg=['wet0','wetloss','wetgain']
for x in data.values():
    for k in water+veg:x[k]=np.log1p(10*x[k])
t=pd.read_csv(p/'traits.csv')
out=[];support=[];omit=[]
for key,n in [('grass10',2),('grass5',1),('all10',5)]:
 z={c:reweight(x[x[key+'n']>=n]) for c,x in data.items()}
 names=set(z['BE'].sp)&set(z['UK'].sp)
 full=water+veg+[key+'base',key+'trend']
 for group in ('pool','sedge','deep','rich','tall','reed','ends','target') if key=='grass10' else ('sedge',):
    sp=names&set(t.loc[t[group],'sp'])
    for c,x in z.items():
        s=x[x.sp.isin(sp)].copy()
        assert (s.F==s.sp.map(t.set_index('sp').F)).all()
        nf=s.groupby('j').F.nunique().gt(1)
        tag=key+'_'+group
        support.append([tag,c,len(sp),s.F.min(),s.F.max(),len(s),s.j.nunique(),nf.sum(),s.block.nunique(),s[s.j.isin(nf[nf].index)].block.nunique(), '|'.join(sorted(sp))])
        if s.F.nunique()<2:continue
        r=fit(s,{k:s[k].values for k in full},dict(base=[],full=full),out,tag,c)
        print(tag,c,support[-1][2:-1],r['full'].round(2))
        if tag=='grass10_sedge':
            for drop in sorted(sp):
                h=s[s.sp!=drop]
                tmp=[];a=fit(h,{k:h[k].values for k in full},dict(full=full),tmp,tag,c)
                omit.append([drop,c,a['full'][0],next((b[4] for b in tmp if b[3]==0),np.nan)])
pd.DataFrame(support,columns='sample country species Fmin Fmax series sites multiF blocks multiF_blocks taxa'.split()).to_csv(p/'support.csv',index=False)
pd.DataFrame(out,columns='sample country model deletion xx xy regions'.split()).to_csv(p/'moments.csv',index=False)
pd.DataFrame(omit,columns=['omitted','country','beta','xx']).to_csv(p/'omit.csv',index=False)
