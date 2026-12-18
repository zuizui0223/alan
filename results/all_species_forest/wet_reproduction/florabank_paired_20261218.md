# 同じ種・同じ100 km区画での湿潤性×増光・暗化

2026-12-18。ベルギー北部Florabank1の公開記録を再集計した部分復元。元の世界データベースの完全復元ではない。

## 結果

先行解析145種から増光・暗化双方に記録された113種、7区画、546種×区画、増光384・暗化876地点、29,290種地点。増光で湿潤種ほど強く減る予測は交互作用が負。区画内で種ごとに増光側と暗化側の記録率傾きを平均し、その差を湿潤性で回帰した（区画固定効果、各種×区画等重み）。平均は増光−2.24、暗化−2.17ポイント/10年。湿潤性1単位あたりの傾きは増光+0.674、暗化−0.077、差+0.751（両側p=.219）。

種×区画固定効果と地点固定効果を入れた種地点等重みの交互作用は−0.103（p=.484）。さらに初期光・気候・市街化・調査時期・努力などと湿潤性の交互作用を加えると−0.105（p=.594）。光変化量10 DN/10年を連続で使うと−0.363（p=.250）。1区画ずつ外すと調整後の二値交互作用は−0.271～+0.027。区画ごとに別々に全調整して等重みにすると+0.009（5区画負、2区画正）。pは区画単位のスコア符号を全128通り反転した探索的な近似値。独立性と対称性を仮定し、処置無作為化ではない。7区画のため不確実性が大きい。

## 復元と検証

[Florabank1](https://www.gbif.org/dataset/271c444f-f8d8-4986-b748-e7367755c0c1) の [INBO公開DwC-A](https://ipt.inbo.be/archive.do?r=florabank1-occurrences)（CC0、2026-12-09版、SHA256 f6550d9b467c7a39ad86c5793fe65becd2c7df3a54484c68388219f886bca76d）。1992–2024年、位置不確実性1 km以内、1月1日除外、資料種別・座標ごとに二名法で5種以上の日を調査日、5調査年以上・期間20年以上。学名は先頭2語で近似し、元のGBIF種キーと異なる可能性がある。期間中に記録された種について調査済み未検出年はゼロ、調査なしは欠測。年別の検出日数/調査日数を年に回帰し1000倍。

1,445系列中、[既存の長期光台帳](https://github.com/zuizui0223/alan/blob/03706d4/results/all_species_forest/seven_moth/matched_coordinates.csv.gz) のlongと100 km区画、開始年、期間、調査年数、対数調査日数と春夏秋の調査割合の各変化率（小数7桁）で一対一の照合ができた1,283系列。これは元IDの直接復元ではない。元台帳自体が特定の7種のいずれかと参照種が記録された地点に限定される。2地点は光変化ほぼゼロ、21地点は暗化のみの区画。過去の集計で対象7種群の傾きは1,283地点、参照群は1,279地点で一致。種数に基づく努力指標の傾きは相関.9996だが一致は69地点。両群の傾きも照合に使うと調整係数−0.107（p=.578）、努力指標まで要求すると52種で+0.585（p=.688）。照合結果の確度と標本の違いに注意する。特定7種を検定から外しても−0.242（p=.266）。

## 再抽出と検定コード

pyprojも使用。flora.zip は上記原本、seven.gz は長期光台帳、repro.csv は wet_reproduction/species.csv、hab.csv.gz は seven_moth/habitat_optima.csv.gz、moisture_evidence.csv.gz は decline_traits の同名ファイル、forest/all_species.csv.gz は alan b780370 の results/all_species_forest/all_species.csv.gz、EIV_Europe.csv は https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv 。一時ファイルは非公開で扱う。


### extract.py

```python
import zipfile,sys,pickle,collections,os
from collections import defaultdict
obs=defaultdict(dict)
with zipfile.ZipFile('flora.zip') as z:
 with z.open('occurrence.txt') as f:
    header=next(f).decode().strip().split('\t')
    assert header[17]=='eventDate' and header[30]=='scientificName'
    n=0
    for ln in f:
        v=ln.split(b'\t')
        if len(v)!=len(header): continue
        dt=v[17]
        if len(dt)!=10 or not b'1992'<=dt[:4]<=b'2024' or dt.endswith(b'01-01'):continue
        if v[11].lower() not in [b'humanobservation',b'preservedspecimen',b'observation']:continue
        if not v[26] or not 0<=float(v[26])<=1000 or not v[23] or not v[24]:continue
        sp=v[30].split()
        if len(sp)<2:continue
        sp=sys.intern(b' '.join(sp[:2]).decode('utf8','replace'))
        key=(v[23],v[24],v[11])
        obs[key].setdefault(dt,set()).add(sp)
        n+=1
print('filtered',n,len(obs))
obs={k:{d:s for d,s in dates.items() if len(s)>=5} for k,dates in obs.items() if len(dates)>=5}
obs={k:dates for k,dates in obs.items() if len({d[:4] for d in dates})>=5 and int(max(dates)[:4])-int(min(dates)[:4])>=20}
print('eligible',len(obs))
pickle.dump(obs,open('local.bin','wb'))
```

### match.py

```python
import pickle, numpy as np,pandas as pd
from pyproj import Transformer
from collections import defaultdict,Counter
obs=pickle.load(open('local.bin','rb'))
t=Transformer.from_crs(4326,6933,always_xy=True)
m=pd.read_csv('repro.csv')
f=set(m[m.candidate & m.documented_transport].species)
ref=set(m[m['Pollination syndrome'].str.contains('insect-pollination',na=False)].species)-f
e=pd.read_csv('EIV_Europe.csv',index_col=0,encoding='latin1').apply(pd.to_numeric,errors='coerce').MOIST.dropna().to_dict()
e.update(dict(zip(m.species,m.indicator)))
rates=[];meta=[]
for j,((lat,lon,basis),dates) in enumerate(obs.items()):
    east,north=t.transform(float(lon),float(lat));block=int(east//1e5*1000+north//1e5)
    grouped=defaultdict(list)
    for dt,plants in dates.items():grouped[int(dt[:4])].append((int(dt[5:7]),plants))
    years=np.array(sorted(grouped))
    v=np.array([len(grouped[y]) for y in years])
    w=10*(years-years.mean())/np.sum((years-years.mean())**2)
    months=np.array([[sum((mo in seq) for mo,sp in grouped[y]) for seq in (range(3,6),range(6,9),range(9,12))] for y in years])/v[:,None]
    rich=np.array([sum(len(sp) for mo,sp in grouped[y]) for y in years])/v
    slopes=Counter()
    for y,weight in zip(years,100*w/v):
        for mo,plants in grouped[y]:
            for sp in plants:slopes[sp]+=weight
    def avg(s):
        a=[slopes[k] for k in s&slopes.keys()]
        return np.mean(a) if a else np.nan
    meta.append([j,block,years.min(),np.ptp(years),len(v),w@np.log(v),*(w@months),w@np.log(rich),avg(f),avg(ref)])
    rates.extend((j,k,e[k],b) for k,b in slopes.items() if k in e)
keys='block start span years days spring summer autumn effort focal reference'.split()
data=pd.DataFrame(meta,columns=['j']+keys)
old=pd.read_csv('seven.gz').query("panel=='long'").copy()
def match(keys):
    left=data[['j']+keys].dropna().round(7)
    right=old[['unit_id']+keys].dropna().round(7)
    pairs=left.merge(right,on=keys)
    return pairs[~pairs.j.duplicated(False)&~pairs.unit_id.duplicated(False)][['j','unit_id']].merge(old,on='unit_id')
for n in (8,9,10,11):
    a=match(keys[:n])
    print(n,len(a),'positive negative',(a.light>1e-8).sum(),(a.light< -1e-8).sum())
    if n==8:
        for k in keys[8:]:
            b=a[['j',k]].merge(data[['j',k]],on='j')
            print(k,np.isclose(b[k+'_x'],b[k+'_y'],atol=1e-7).sum())
g=pd.DataFrame(rates,columns=['j','sp','F','change'])
print(len(data),len(g),len(e))
g.to_pickle('rates.tmp');data.to_pickle('meta.tmp')
b=match(keys[:8]).merge(data[['j','effort']],on='j',suffixes=('','_new'))
print((b.effort-b.effort_new).describe(),b[['effort','effort_new']].corr())
print('no effort',len(match(keys[:8]+keys[-2:])))
print('naming',len(set(e)&set(m.species)))
```

### testint.py

```python
import numpy as np,pandas as pd
from itertools import product
def contrast(s):
    s=s.copy()
    s['up']=s.light.gt(0)
    p=s.groupby(['block','sp','F','up']).change.mean().unstack().dropna().reset_index()
    p['delta']=p[True]-p[False]
    p=p[p.groupby('block').F.transform('nunique')>1].copy()
    if not len(p):return
    within=p[['F','delta']]-p.groupby('block')[['F','delta']].transform('mean')
    a=(within.F*within.delta).groupby(p.block).sum()
    b=(within.F**2).groupby(p.block).sum()
    beta=a.sum()/b.sum()
    null=np.array(list(product([-1,1],repeat=len(a))))@a
    pv=(abs(null)>=abs(a.sum())-1e-8).mean()
    loo=(a.sum()-a)/(b.sum()-b)
    return [len(p),p.sp.nunique(),len(a),round(beta,3),round(pv,5),round(loo.min(),3),round(loo.max(),3),sum(a<0)]
from match import *
ref145=pd.read_csv('moisture_evidence.csv.gz')
h=set(pd.read_csv('hab.csv.gz').sp)
v=m['Pollination syndrome'].fillna('')
i=v.str.contains('insect-pollination')
w=v.str.contains('wind-pollination')
gr=m.species.str.split().str[0].isin('Eriophorum Carex Rhynchospora Schoenoplectus Eleocharis Isolepis Trichophorum Cladium Blysmus Scirpoides Cyperus Calamagrostis Alopecurus Glyceria Polypogon Poa Phragmites Phalaris Catabrosa Leersia'.split())
O=pd.read_csv('forest/all_species.csv.gz').set_index('sp').observed_at_brightening
target=set(m[m.sp.isin(h)&m.sp.map(O).notna()&((i&~w)|(w&~i&gr))].species)
print('target',len(target))
for label,k in [('primary',keys[:8]),('audit',keys[:8]+keys[-2:]),('strict',keys)]:
    frame=match(k).query('abs(light)>1e-8')
    s=frame.merge(g,on='j')
    print(label,len(frame),frame.light.gt(0).sum(),frame.block.nunique(),len(s))
    for group,sub in [('145',s[s.sp.isin(target)]),('363',s[s.sp.isin(m.species)]),('wet',s[s.F>7]),('all',s),('nonfocus',s[~s.sp.isin(f)])]:
        print(group,contrast(sub))
frame=match(keys[:8]).query('abs(light)>1e-8')
s=frame.merge(g,on='j')
print('primary records',len(s),frame.light.gt(0).sum())
print('mismatched',[(a,b,e.get(a)) for a,b in zip(m.species,m.indicator) if a in target and e.get(a)!=b])
print('sites',pd.crosstab(frame.block,frame.light>0))
def matched(s):
    s=s.copy()
    s['up']=s.light.gt(0).astype(float)
    s['sb']=s.groupby(['sp','block']).ngroup()
    return s[s.groupby('sb').up.transform('nunique')==2].copy()
def arm(s):
    p=s.groupby(['block','sp','F','up']).change.mean().unstack()
    p.columns=['dark','bright']
    p=p.reset_index()
    print('matched units,records,bright units',s.j.nunique(),len(s),s[s.up==1].j.nunique())
    v=p[['F','dark','bright']]-p.groupby('block')[['F','dark','bright']].transform('mean')
    print('slopes dark bright',v.F@v[['dark','bright']]/(v.F@v.F))
    print('paired mean',p[['dark','bright']].mean())
    print('support',p.groupby('block').size())
def fe(s,adjust=False,cont=False):
    # Residualize interactions and recording slopes on species-by-block and survey-site effects.
    c=['light' if cont else 'up']
    if adjust:c+=('light0 temp rain temp0 rain0 built built0 effort days start span years spring summer autumn').split()
    D=s[c].to_numpy(float)
    if cont:D[:,0]/=10
    A=np.column_stack((s.change.to_numpy(),D*(s.F.to_numpy()[:,None]-7)))
    ids=[pd.factorize(s[k])[0] for k in ['sb','j']]
    for step in range(3000):
        mx=0
        for ix in ids:
            n=np.bincount(ix)
            for col in A.T:
                shift=np.bincount(ix,weights=col)/n
                mx=max(mx,abs(shift).max())
                col-=shift[ix]
        if mx<1e-9:break
    assert mx<1e-9
    y=A[:,0];v=A[:,1]
    if adjust:v=v-A[:,2:]@np.linalg.lstsq(A[:,2:],v,rcond=None)[0]
    B=pd.factorize(s.block)[0]
    a=np.bincount(B,weights=v*y)
    b=np.bincount(B,weights=v*v)
    null=np.array(list(product([-1,1],repeat=len(a))))@a
    return np.round([a.sum()/b.sum(),(abs(null)>=abs(a.sum())-1e-8).mean()],5)
for key,dsub in [('145',s[s.sp.isin(target)]),('363',s[s.sp.isin(m.species)]),('all',s)]:
    y=matched(dsub)
    print('FE',key)
    arm(y)
    print('site FE',fe(y),fe(y,True),fe(y,True,True))
    if key=='145':
        print('adjusted loo',np.round([fe(y[y.block!=b],True)[0] for b in sorted(y.block.unique())],3))
        for cut in [1,2]:
            yy=matched(dsub[dsub.light.abs()>cut])
            print('threshold',cut,contrast(yy),fe(yy,True))
        yy=matched(dsub[~dsub.sp.isin(f)])
        print('omit 7',contrast(yy),fe(yy,True))
from pathlib import Path
out=Path('deliver')
out.mkdir(exist_ok=True)
ss=s[s.sp.isin(target)].copy()
rr=matched(ss)
p=rr.groupby(['block','sp','F','up']).change.mean().unstack()
p.columns=['dark','bright'];p['delta']=p.bright-p.dark
p.to_csv(out/'pairs.csv')
ss=ss.copy()
ss['verified']=ss.j.isin(match(keys[:8]+keys[-2:]).j)
ss['strict']=ss.j.isin(match(keys).j)
ss['matched']=ss.index.isin(rr.index)
cols=['j','block','sp','F','change','light','verified','strict','matched']+'light0 temp rain temp0 rain0 built built0 effort days start span years spring summer autumn'.split()
ss[cols].to_csv(out/'rates.csv',index=False)
rows=[]
for j,dates in enumerate(obs.values()):
    sub=ss[ss.j.eq(j)]
    if sub.empty:continue
    visits=Counter(int(dt[:4]) for dt in dates)
    for sp in sub.sp:
        cnt=Counter(int(dt[:4]) for dt,plants in dates.items() if sp in plants)
        for year,total in visits.items():rows.append((j,sp,year,cnt[year],total))
ann=pd.DataFrame(rows,columns=['j','sp','year','hits','visits'])
ann.to_csv(out/'annual.csv',index=False)
print('annual',len(ann),len(ss))
for k in ['verified','strict']:
    w=matched(ss[ss[k]])
    print(k,contrast(w),fe(w,True))
```

## 集計結果

```text
primary [546, 113, 7, np.float64(0.751), np.float64(0.21875), np.float64(0.469), np.float64(1.066), 3] [-0.10463  0.59375]
matched units,records,bright units 1260 29290 384
slopes dark bright dark     -0.077041
bright    0.673516
Name: F, dtype: float64
paired mean dark     -2.174814
bright   -2.238942
dtype: float64
support block
2057     57
3056     77
3057     80
4056     86
4057    100
5056     90
5057     56
dtype: int64
continuous [-0.36325  0.25   ]
verified [546, 113, 7, np.float64(0.758), np.float64(0.21875), np.float64(0.476), np.float64(1.072), 3] [-0.10715  0.57812]
strict [157, 52, 6, np.float64(1.624), np.float64(0.28125), np.float64(0.904), np.float64(3.589), 1] [0.58471 0.6875 ]
blockwise [-0.31667 -0.18418 -0.2743   0.44012 -0.55461 -0.66836  1.61904] 0.00872000000000003 1.0
```
