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
g=pd.read_csv('orig/guild.csv')
i=g['Pollination syndrome'].str.contains('insect-pollination',na=False)
w=g['Pollination syndrome'].str.contains('wind-pollination',na=False)
gr=g.species.str.split().str[0].isin('Eriophorum Carex Rhynchospora Schoenoplectus Eleocharis Isolepis Trichophorum Cladium Blysmus Scirpoides Cyperus Calamagrostis Alopecurus Glyceria Polypogon Poa Phragmites Phalaris Catabrosa Leersia'.split())
guilds={'insect':set(g.species[i&~w]),'wind':set(g.species[w&~i&gr])}
assert not guilds['insect']&guilds['wind']
omit=[];out=[];support=[];taxa=[]
for tag,n in [('grass10',2),('grass5',1),('all10',5),('all5',3),('overlap',2)]:
    key='grass10' if tag=='overlap' else tag
    z={c:reweight(x[x[key+'n']>=n]) for c,x in data.items()}
    names=set(z['BE'].sp)&set(z['UK'].sp)
    graze=[key+'base',key+'trend']
    if tag=='overlap':
        for x in z.values():names &= set(x[x.F.between(8.4,9.9)].sp)
    model=dict(base=[],water=water,veg=water+veg,full=water+veg+graze)
    for group,sp in guilds.items():
        taxa.extend([tag,group,s] for s in sorted(names&sp))
        for c,x in z.items():
            s=x[x.sp.isin(names&sp)].copy()
            ids={b:j+1 for j,b in enumerate(sorted(x.block.unique()))}
            lookup=[0]+[ids[b] for b in sorted(s.block.unique())]
            multi=s.groupby('j').F.nunique().gt(1)
            support.append([tag,group,c,s.sp.nunique(),s.F.min(),s.F.max(),len(s),s.j.nunique(),s[s.up==1].j.nunique(),multi.sum(),s.block.nunique(),s[s.j.isin(multi[multi].index)].block.nunique()])
            if tag=='grass10':
                for drop in sorted(s.sp.unique()):
                    h=s[s.sp!=drop]
                    val=fit(h,{k:h[k].values for k in model['full']},{'full':model['full']},[],tag,c)['full'][0]
                    omit.append([group,c,drop,val])
            temp=[]
            r=fit(s,{k:s[k].values for k in model['full']},model,temp,tag,c)
            print(tag,group,c,support[-1][3:],r['full'].round(2),flush=True)
            for _,_,m,d,xx,xy,nb in temp:out.append([tag,group,c,m,lookup[d],xx,xy,nb])
pd.DataFrame(support,columns='sample guild country species Fmin Fmax series sites brighter multiF blocks multiF_blocks'.split()).to_csv(p/'support.csv',index=False)
pd.DataFrame(out,columns='sample guild country model deletion xx xy regions'.split()).to_csv(p/'moments.csv',index=False)
pd.DataFrame(taxa,columns=['sample','guild','species']).to_csv(p/'species.csv',index=False)
pd.DataFrame(omit,columns=['guild','country','omitted','beta']).to_csv(p/'omit.csv',index=False)
