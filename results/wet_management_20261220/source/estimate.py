from water_model import *
import os
os.chdir(Path(__file__).resolve().parent.parent)
p=Path('ctx')
a,b=common('valid>=.8')
def attach(x,c):
    s=x.merge(pd.read_csv(p/'veg.csv').query("c==@c"),on='j',validate='m:1')
    for ext in ['gw','graze']:
        file=p/(c+ext+'.csv')
        if file.exists():s=s.merge(pd.read_csv(file),on='j',validate='m:1')
    for k in ['wet0','wetloss','wetgain','short0','shortloss','shortgain','persistloss','s0','sloss','sdry','develop','woody','broad0','broadloss','broadgain']:
        s[k]=np.log1p(10*s[k])
    if 'd6' in s:
        for n in [3,6,9]:
            h=s['level'+str(n)]
            s['fall'+str(n)]=np.arcsinh(-h/.1)
        s['declining']=(s.level6<0).astype(float)
        s['fallRaw']=-s.level6
    return s
A,B=attach(a,'BE'),attach(b,'UK')
water=['s0','sloss','sdry']
veg=['wet0','wetloss','wetgain']
sums=[];samples=[];runs=[];overlap=[]
def run(tag,cond,models):
    a,b=[reweight(x.query(cond)) for x in (A,B)]
    names=set(a.sp)&set(b.sp)
    a,b=[s[s.sp.isin(names)].copy() for s in (a,b)]
    features=sorted(set(sum(models.values(),[])))
    for c,s in [('BE',a),('UK',b)]:
        sites=s.drop_duplicates('j')
        samples.append([tag,c,len(names),len(s),s.block.nunique(),s.cell.nunique(),len(sites),int(sites.up.sum()),sites['well'+('9' if tag=='gw9months' else '3' if tag=='gw3months' else '6')].nunique() if tag.startswith(('joint','gw')) else 0])
    print(tag,samples[-2:],flush=True)
    if min(a.block.nunique(),b.block.nunique())<4 or len(names)<10:return
    for c,s in [('BE',a),('UK',b)]:
        out=fit(s,{k:s[k].values for k in features},{'base':[],**models},sums,tag,c)
        for k in models:
            out['shift_'+k]=out[k]-out['base']
            if k!='water':out['afterWater_'+k]=out[k]-out['water']
        for k,v in out.items():
            for i,f in enumerate(v):runs.append([tag,c,k,i,f])
        for k in features:
            m=[np.average(g[k],weights=g.w) for _,g in s.groupby('up')]
            overlap.append([tag,c,k,*m,m[1]-m[0]])
run('vegetation','valid>=.8',dict(water=water,veg=water+veg,short=water+['short0','shortloss','shortgain'],broad=water+['broad0','broadloss','broadgain'],persistence=water+['wet0','persistloss'],trend=water+['wet0','wettrend'],conversion=water+['short0','woody','develop'],alone=veg))
run('vegetated','wet0>0',dict(water=water,veg=water+veg))
if 'd6' in A:
    for tag,n,r in [('gw1',6,1),('gw3',6,3),('gw5',6,5),('gw10',6,10),('gw9months',9,5),('gw3months',3,5)]:
        k='fall'+str(n)
        m={'water':water,'gw':water+[k],'vegGW':water+veg+[k]}
        if n==6:m.update(raw=water+['fallRaw'],binary=water+['declining'])
        run(tag,f'd{n}<={r}',m)
if 'all5n' in A:
    for k,n in [('all3',1),('all5',3),('all10',5),('grass5',1),('grass10',2)]:
        f=[k+'base',k+'trend']
        run(k,k+'n>='+str(n),dict(water=water,grazing=water+f,vegGrazing=water+veg+f))
    for r in [5,10]:
        for k in ['all5','grass5','grass10','all10']:
            g=[k+'base',k+'trend']
            run('joint'+str(r)+k,f'd6<={r} and {k}n>={dict(all5=3,grass5=1,grass10=2,all10=5)[k]}',dict(water=water,veg=water+veg,gw=water+['fall6'],grazing=water+g,joint=water+veg+['fall6']+g))
pd.DataFrame(samples,columns='sample country species rows blocks cells sites up wells'.split()).to_csv(p/'support.csv',index=False)
pd.DataFrame(runs,columns='sample country term deletion estimate'.split()).to_csv(p/'fits.csv',index=False)
pd.DataFrame(overlap,columns='sample country term dim bright diff'.split()).to_csv(p/'context.csv',index=False)

pd.DataFrame(sums,columns='sample country model deletion xx xy regions'.split()).to_csv(p/'moments.csv',index=False)
