# 湿潤性8.8と9.0で昆虫媒割合の群間差が逆転する理由

[先行比較](moisture_85_90_mechanisms_20261218.md)を受けた事後探索。**候補・参照のどちらに風媒の多い科が集まるかが交代する**。適地の違いだけからはこの逆転を安定して予測できなかった。湿潤性の閾値、夜間光への応答機構、進化的因果はいずれも未確定。

## 入れ替わる系統群

元の標準化可能な種集合のうち8.8と9.0は32種。[送粉様式](../wet_reproduction/species.csv)が既知の21種を全対象とし、[内陸湿地](../wet_annual/README.md)の名簿に含まれる既知16種を主比較とした。昆虫媒を含む種数を分子とし、併用を認める。

|対象|湿潤性|候補|参照|候補−参照|
|---|---:|---:|---:|---:|
|内陸湿地|8.8|4/4|0/4|+100点|
|内陸湿地|9.0|0/2|4/6|−66.7点|
|全対象|8.8|4/5|1/6|+63.3点|
|全対象|9.0|0/3|4/7|−57.1点|

点はパーセントポイント。送粉不明の全種を最も不利に割り当てても内陸では+80点と−57.1点。全対象では9.0の差が最大+13.3点になり得る。

内陸で両指標値に現れる科を照合した。同科で指標値の異なる6対すべてが昆虫媒の有無で一致する。カヤツリグサ科の3対は9.0側の同じ1種を共有する。

|科|8.8|9.0|昆虫媒|
|---|---|---|---|
|シソ|候補 Mentha aquatica|参照 Scutellaria galericulata|両者あり、7地点共有|
|セリ|候補 Thysselinum palustre|参照 Cicuta virosa|両者あり、1地点共有|
|キンポウゲ|候補 Ranunculus sceleratus|参照 Caltha palustris|両者あり、3地点共有|
|カヤツリグサ|参照 Carex demissa、C. lepidocarpa、Isolepis setacea|候補 Eriophorum vaginatum|全てなし|

8.8の残りは候補 Vaccinium oxycoccos と参照 Rumex palustris。9.0のもう1候補はイネ科 Calamagrostis canescens。1科ずつ外しても方向が保たれる。科は属名から割り付け、分類群は[既存候補表](cohort.csv)と照合可能。例として [KewのIsolepis setacea](https://powo.science.kew.org/taxon/urn%3Alsid%3Aipni.org%3Anames%3A309559-1) を参照。3科はカヤツリグサ・イネ・イグサを指す。全イネ目を表す変数ではない。

## 組成を固定した検定

統計量Dを「8.8の候補−参照差」から「9.0の候補−参照差」を引いた値とした。各層内の昆虫媒種数を保つ全配置を列挙し、条件付き期待値からの絶対偏差を両側検定した。種単位の名目pであり、事後選択を補正していない。

|範囲|D|指標値のみ固定|指標値と3科該当を固定した期待値|残差|条件付きp|
|---|---:|---:|---:|---:|---:|
|内陸湿地|166.7点|p=.0061（4,900通り）|126.7点|40.0点|.200（25通り）|
|全対象|120.5点|p=.0209（97,020通り）|64.3点|56.2点|.111（90通り）|

科を個別に固定すると両方で1通りしかなく検定不能。内陸で同じ指標値・同科の候補対参照は8.8で0対、9.0で1対のみ。系統樹・枝長を使った補正は行っていない。3科の区分は観測後に選んだため、期待値を因果的な説明率とみなせない。

## 生育環境と予測の比較

- 同じ地点に両群が記録されたのは8.8で8地点、9.0で2地点。両指標値を同時に比較できる唯一の地点10915でも+100点と−75点。ここでは夜間光は低下（−2.32 DN/10年）。泥炭地を外しても方向は同じだが9.0候補は1種。名簿は期間内の記録で同年の共存を要求しない。
- [Pladiasの適地](../seven_moth/habitat_optima.csv.gz)の細分類が1つ以上共通の対では8.8の6対全てで候補のみ、9.0の5対全てで参照のみが昆虫媒を含む。ただし3科該当もそろうのは1対と0対。対には同じ種が繰り返し現れる。
- 両指標値を外した送粉既知193種では3科で3/39、その他で111/154が昆虫媒。この頻度と内陸16種の構成だけから+48.3点と−53.7点を予測した。
- 適地既知の他の165種でL2正則化ロジスティック回帰（C=1）を学習し、対象21種の昆虫媒有無を予測した。説明変数は適地コードごとの有無と3科該当。候補区分や湿潤性は入力しない。Brierは21種の二乗誤差平均で小さいほど良い。群間差の予測は内陸16種の予測確率を平均した。

|入力|Brier|8.8予測差|9.0予測差|対象と同属も除外したBrier（126種学習）|
|---|---:|---:|---:|---:|
|定数|.279|0|0|—|
|適地|.249|+23.0|+4.9|.320|
|3科該当|.119|+42.9|−47.7|.136|
|両方|.102|+61.0|−52.6|.153|

同属除外後も3科該当で+35.9点と−39.9点。適地の追加利得は同属除外後に消える。Cを0.1、10に変えても3科を含むモデルの逆転は保たれる。適地は現地の水位や管理の実測とは異なる。ここで予測したのは送粉形質であり、候補入りや記録率の低下ではない。

## 再現

下記を同じディレクトリに .py として保存して実行する。gram は上記3科、i は昆虫媒を含む指標。出力中の3列の対比は8.8、9.0、Dの順で比率単位。全配置1通りの数値pは解釈しない。

```python
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).parent
f=pd.read_csv(root/'moisture_evidence.csv.gz')
c=pd.read_csv(root/'cohort.csv')
assert len(f)==3901 and len(c)==283 and set(c.sp)==set(f.loc[f.candidate,'sp'])
keys=['site_region','island_band','site_band']
f=f.dropna(subset=['indicator',*keys])
g=f.groupby(keys).candidate
f=f[g.transform('min')!=g.transform('max')].copy()
f['stratum']=f.groupby(keys).ngroup()
f['ref']=f.indicator.where(~f.candidate).groupby(f.stratum).transform('mean')
f['contrast']=f.indicator-f.ref
a=f[f.candidate].merge(c[['sp','sites','family']],on='sp',validate='1:1')
assert len(a)==158 and len(f)==1577 and a.stratum.nunique()==49
assert np.isclose(a.contrast.mean(),.5922104455502863)
base=root.parent
from itertools import combinations
d=f.merge(pd.read_csv(base/'wet_reproduction/species.csv'),on=['sp','candidate','species','indicator'],validate='1:1')
d['genus']=d.species.str.split().str[0]
fam={'Cyperaceae':'Blysmus Carex Cyperus Eleocharis Eriophorum Isolepis Schoenoplectus Trichophorum','Poaceae':'Calamagrostis Glyceria Leersia Phalaris Phragmites Poa Polypogon','Juncaceae':'Juncus','Ranunculaceae':'Caltha Ranunculus Thalictrum','Apiaceae':'Angelica Berula Chaerophyllum Cicuta Oenanthe Selinum Thysselinum','Lamiaceae':'Mentha Scutellaria Stachys Teucrium','Ericaceae':'Vaccinium Rhododendron','Polygonaceae':'Rumex Persicaria Reynoutria','Brassicaceae':'Cardamine Rorippa Nasturtium','Elatinaceae':'Elatine','Plantaginaceae':'Veronica Callitriche Hippuris Limosella'}
d['family']=d.genus.map({g:k for k,v in fam.items() for g in v.split()})
d['gram']=d.family.isin(list(fam)[:3])
p=d['Pollination syndrome']
d['i']=p.str.contains('insect',na=False).astype(float).where(p.notna())
d['only']=p.eq('insect-pollination').astype(float).where(p.notna())
h=pd.read_csv(base/'seven_moth/habitat_optima.csv.gz').dropna(subset=['optimum'])
d['opts']=d.sp.map(h.optimum.str.split().str[0].groupby(h.sp).agg(set))
r=pd.read_csv(base/'wet_annual/roster.csv.gz').merge(pd.read_csv(base/'wet_annual/site_trends.csv'),on='unit_id',validate='m:1')
d['sites']=d.sp.map(r.groupby('sp').unit_id.agg(set)).map(lambda x:x if isinstance(x,set) else set())
d['inland']=d.sites.map(bool)
scores=[8.8,9.]
all32=d[d.indicator.isin(scores)]
assert len(all32)==32
known=all32.dropna(subset=['i']).copy()
assert known.family.notna().all() and known.opts.notna().all()
z=known[known.inland].copy()
for name,x in [('all',all32),('inland',all32[all32.inland])]:
    print(name,x.groupby(['indicator','candidate']).i.agg(['size','count','sum']))
for name,x in [('other scores',d[~d.indicator.isin(scores)]),('other scores inland',d[~d.indicator.isin(scores)&d.inland])]:
    print(name,x.groupby('gram').i.agg(['count','sum','mean']))
for name,x in [('inland',z),('all',known)]:
    print(name)
    for _,row in x.sort_values(['indicator','candidate']).iterrows():
        print(row.indicator,int(row.candidate),row.species,row.family,int(row.i),','.join(sorted(row.opts)),len(row.sites))
    for score in scores:
        pairs=[(a,b) for a in x[x.indicator.eq(score)&x.candidate].itertuples() for b in x[x.indicator.eq(score)&~x.candidate].itertuples()]
        for key,fn in [('site',lambda a,b:a.sites&b.sites),('opt',lambda a,b:a.opts&b.opts),('group',lambda a,b:a.gram==b.gram),('family',lambda a,b:a.family==b.family),('site+group',lambda a,b:a.gram==b.gram and a.sites&b.sites),('opt+group',lambda a,b:a.gram==b.gram and a.opts&b.opts)]:
            v=[a.i-b.i for a,b in pairs if fn(a,b)]
            print(score,key,len(v),sum(v))
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import MultiLabelBinarizer
from sklearn.metrics import brier_score_loss
def contrasts(x,values):
    delta=[]
    for score in scores:
        b=x.indicator.eq(score)
        delta.append(values[b & x.candidate].mean()-values[b & ~x.candidate].mean())
    return np.array([*delta,delta[0]-delta[1]])
def exact(x,cols):
    weights=x.groupby(['indicator','candidate']).i.transform('size').rdiv(1.)*np.where(x.candidate,1,-1)*np.where(x.indicator.eq(8.8),1,-1)
    sim=np.zeros(1)
    for _,q in x.groupby(cols):
        sim=np.add.outer(sim,[sum(t) for t in combinations(weights.loc[q.index],int(q.i.sum()))]).ravel()
    obs=weights@x.i
    mu=sim.mean()
    print(cols,len(sim),round(mu,5),round(obs-mu,5),round((abs(sim-mu)>=abs(obs-mu)-1e-9).mean(),6))
train=d[~d.indicator.isin(scores)].dropna(subset=['i'])
for label,x in [('inland',z),('whole',known)]:
    print(label)
    for k in ['i','only','gram']:
        print(k,contrasts(x,x[k]))
    for keys in [['indicator'],['indicator','gram'],['indicator','family']]:
        exact(x,keys)
    rates=train.groupby('gram').i.mean()
    print('group prediction',contrasts(x,x.gram.map(rates)))
    print('sites 411 only')
    sites=set(r.loc[r.habitat.eq(411),'unit_id'])
    y=x[x.sites.map(lambda s:bool(s&sites))]
    print(y.groupby(['indicator','candidate']).i.agg(['count','sum']))
    print('site overlap by score')
    for score in scores:
        q=x[x.indicator.eq(score)]
        for site in sorted(set.union(*q.sites)):
            ss=q[q.sites.map(lambda s:site in s)]
            if ss.candidate.nunique()==2:
                print(score,site,ss[ss.candidate].i.mean()-ss[~ss.candidate].i.mean())
    for family in x.family.unique():
        y=x[x.family.ne(family)]
        if y.groupby(['indicator','candidate']).ngroups==4:
            print('omit',family,contrasts(y,y.i).round(3))
u=d.dropna(subset=['i','opts']).copy()
tr=~u.indicator.isin(scores)
print('train/heldout',tr.sum(),(~tr).sum())
H=MultiLabelBinarizer().fit_transform(u.opts)
G=u[['gram']].to_numpy(float)
for name,features in [('constant',G*0),('habitat',H),('group',G),('both',np.c_[G,H])]:
    for C in [.1,1,10]:
        model=LogisticRegression(C=C,solver='lbfgs',tol=1e-10,max_iter=1000).fit(features[tr],u.i[tr])
        pr=pd.Series(model.predict_proba(features[~tr])[:,1],index=u[~tr].index)
        print(name,C,round(brier_score_loss(u.i[~tr],pr),4),contrasts(z,pr.loc[z.index]).round(4),contrasts(known,pr.loc[known.index]).round(4))
for label,x in [('inland',all32[all32.inland]),('whole',all32)]:
    sign=(x.candidate==x.indicator.eq(8.8))
    print('missing bounds',label,contrasts(x,x.i.fillna((~sign).astype(float))),contrasts(x,x.i.fillna(sign.astype(float))))
tg=tr & ~u.genus.isin(known.genus)
for name,features in [('habitat',H),('group',G),('both',np.c_[G,H])]:
    model=LogisticRegression(C=1,solver='lbfgs',tol=1e-10,max_iter=1000).fit(features[tg],u.i[tg])
    pr=pd.Series(model.predict_proba(features[~tr])[:,1],index=u[~tr].index)
    print('exclude genera',name,tg.sum(),round(brier_score_loss(u.i[~tr],pr),4),contrasts(z,pr.loc[z.index]).round(4))
for a in z[z.indicator.eq(8.8)].itertuples():
    for b in z[z.indicator.eq(9.)].itertuples():
        if a.family==b.family:
            print('cross',a.species,b.species,a.i,b.i,sorted(a.opts&b.opts),len(a.sites&b.sites))
print(r[r.unit_id.eq(10915)].light.unique())
```

```text
all                      size  count  sum
indicator candidate                  
8.8       False         7      6  1.0
          True          5      5  4.0
9.0       False        15      7  4.0
          True          5      3  0.0
inland                      size  count  sum
indicator candidate                  
8.8       False         5      4  0.0
          True          4      4  4.0
9.0       False         7      6  4.0
          True          2      2  0.0
other scores        count    sum      mean
gram                         
False    154  111.0  0.720779
True      39    3.0  0.076923
other scores inland        count   sum      mean
gram                        
False     81  61.0  0.753086
True      24   3.0  0.125000
inland
8.8 0 Isolepis setacea Cyperaceae 0 3C,4H,6G 3
8.8 0 Carex lepidocarpa Cyperaceae 0 5D 3
8.8 0 Rumex palustris Polygonaceae 0 4I 3
8.8 0 Carex demissa Cyperaceae 0 5D,5E,5H 11
8.8 1 Vaccinium oxycoccos Ericaceae 1 12P,12Q,12R,5F,5G,5H 3
8.8 1 Ranunculus sceleratus Ranunculaceae 1 4B,4C,4H,4I 5
8.8 1 Mentha aquatica Lamiaceae 1 12A,4A,4D,4E,4G,5D 9
8.8 1 Thysselinum palustre Apiaceae 1 11I,12A,12Q,4A,4G,5E,5F,5H 5
9.0 0 Caltha palustris Ranunculaceae 1 11I,11J,12A,12B,4F,4G,4K,5B,5D,5E,5F,6E 6
9.0 0 Elatine hexandra Elatinaceae 0 3C,4H 1
9.0 0 Cicuta virosa Apiaceae 1 12A,4A,4F,4G 1
9.0 0 Scutellaria galericulata Lamiaceae 1 11I,12A,4G,5E,5F 7
9.0 0 Glyceria declinata Poaceae 0 4H,4I 2
9.0 0 Veronica catenata Plantaginaceae 1 4E 4
9.0 1 Eriophorum vaginatum Cyperaceae 0 12P,12Q,12R,5F,5H 5
9.0 1 Calamagrostis canescens Poaceae 0 11I,12A,4A,4F,5F 2
8.8 site 15 15.0
8.8 opt 6 6.0
8.8 group 4 4.0
8.8 family 0 0
8.8 site+group 4 4.0
8.8 opt+group 1 1.0
9.0 site 5 -4.0
9.0 opt 5 -5.0
9.0 group 2 0.0
9.0 family 1 0.0
9.0 site+group 0 0
9.0 opt+group 0 0
all
8.8 0 Isolepis setacea Cyperaceae 0 3C,4H,6G 3
8.8 0 Carex lepidocarpa Cyperaceae 0 5D 3
8.8 0 Carex elongata Cyperaceae 0 11I,12A,4F 0
8.8 0 Cardamine amara Brassicaceae 1 11J,12A,12B,4E,4K,5A,6E 0
8.8 0 Rumex palustris Polygonaceae 0 4I 3
8.8 0 Carex demissa Cyperaceae 0 5D,5E,5H 11
8.8 1 Vaccinium oxycoccos Ericaceae 1 12P,12Q,12R,5F,5G,5H 3
8.8 1 Ranunculus sceleratus Ranunculaceae 1 4B,4C,4H,4I 5
8.8 1 Carex davalliana Cyperaceae 0 5A,5E,6F 0
8.8 1 Mentha aquatica Lamiaceae 1 12A,4A,4D,4E,4G,5D 9
8.8 1 Thysselinum palustre Apiaceae 1 11I,12A,12Q,4A,4G,5E,5F,5H 5
9.0 0 Caltha palustris Ranunculaceae 1 11I,11J,12A,12B,4F,4G,4K,5B,5D,5E,5F,6E 6
9.0 0 Juncus alpinoarticulatus Juncaceae 0 5E,5H 0
9.0 0 Elatine hexandra Elatinaceae 0 3C,4H 1
9.0 0 Cicuta virosa Apiaceae 1 12A,4A,4F,4G 1
9.0 0 Scutellaria galericulata Lamiaceae 1 11I,12A,4G,5E,5F 7
9.0 0 Glyceria declinata Poaceae 0 4H,4I 2
9.0 0 Veronica catenata Plantaginaceae 1 4E 4
9.0 1 Eriophorum vaginatum Cyperaceae 0 12P,12Q,12R,5F,5H 5
9.0 1 Calamagrostis canescens Poaceae 0 11I,12A,4A,4F,5F 2
9.0 1 Elatine triandra Elatinaceae 0 3C,4H 0
8.8 site 15 15.0
8.8 opt 12 7.0
8.8 group 12 4.0
8.8 family 4 0.0
8.8 site+group 4 4.0
8.8 opt+group 4 1.0
9.0 site 5 -4.0
9.0 opt 8 -5.0
9.0 group 9 -4.0
9.0 family 2 0.0
9.0 site+group 0 0
9.0 opt+group 2 0.0
inland
i [ 1.         -0.66666667  1.66666667]
only [ 0.75       -0.33333333  1.08333333]
gram [-0.75        0.83333333 -1.58333333]
['indicator'] 4900 -0.0 1.66667 0.006122
['indicator', 'gram'] 25 1.26667 0.4 0.2
['indicator', 'family'] 1 1.66667 -0.0 1.0
group prediction [ 0.48289211 -0.53654679  1.01943889]
sites 411 only
                     count  sum
indicator candidate            
8.8       False          4  0.0
          True           4  4.0
9.0       False          6  4.0
          True           1  0.0
site overlap by score
8.8 1864 1.0
8.8 7816 1.0
8.8 9819 1.0
8.8 9986 1.0
8.8 10340 1.0
8.8 10915 1.0
8.8 12039 1.0
8.8 13357 1.0
9.0 10607 -1.0
9.0 10915 -0.75
omit Cyperaceae [ 1.    -0.667  1.667]
omit Poaceae [ 1.  -0.8  1.8]
omit Ranunculaceae [ 1.  -0.6  1.6]
omit Elatinaceae [ 1.  -0.8  1.8]
omit Ericaceae [ 1.    -0.667  1.667]
omit Apiaceae [ 1.  -0.6  1.6]
omit Lamiaceae [ 1.  -0.6  1.6]
omit Plantaginaceae [ 1.  -0.6  1.6]
omit Polygonaceae [ 1.    -0.667  1.667]
whole
i [ 0.63333333 -0.57142857  1.2047619 ]
only [ 0.6        -0.28571429  0.88571429]
gram [-0.46666667  0.38095238 -0.84761905]
['indicator'] 97020 0.0 1.20476 0.020924
['indicator', 'gram'] 90 0.64286 0.5619 0.111111
['indicator', 'family'] 1 1.20476 0.0 1.0
group prediction [ 0.3004662  -0.24527853  0.54574473]
sites 411 only
                     count  sum
indicator candidate            
8.8       False          4  0.0
          True           4  4.0
9.0       False          6  4.0
          True           1  0.0
site overlap by score
8.8 1864 1.0
8.8 7816 1.0
8.8 9819 1.0
8.8 9986 1.0
8.8 10340 1.0
8.8 10915 1.0
8.8 12039 1.0
8.8 13357 1.0
9.0 10607 -1.0
9.0 10915 -0.75
omit Cyperaceae [ 0.5   -0.571  1.071]
omit Poaceae [ 0.633 -0.667  1.3  ]
omit Ranunculaceae [ 0.583 -0.5    1.083]
omit Juncaceae [ 0.633 -0.667  1.3  ]
omit Elatinaceae [ 0.633 -0.667  1.3  ]
omit Ericaceae [ 0.583 -0.571  1.155]
omit Apiaceae [ 0.583 -0.5    1.083]
omit Lamiaceae [ 0.583 -0.5    1.083]
omit Plantaginaceae [ 0.633 -0.5    1.133]
omit Brassicaceae [ 0.8   -0.571  1.371]
omit Polygonaceae [ 0.6   -0.571  1.171]
train/heldout 165 21
constant 0.1 0.2786 [ 0.  0. -0.] [0. 0. 0.]
constant 1 0.2786 [ 0.  0. -0.] [0. 0. 0.]
constant 10 0.2786 [ 0.  0. -0.] [0. 0. 0.]
habitat 0.1 0.2504 [ 0.0717 -0.0126  0.0843] [ 0.0441 -0.003   0.047 ]
habitat 1 0.2493 [0.2295 0.0492 0.1803] [0.1907 0.0679 0.1228]
habitat 10 0.2838 [0.3411 0.1564 0.1846] [0.3083 0.1577 0.1506]
group 0.1 0.1799 [ 0.2008 -0.2231  0.424 ] [ 0.125 -0.102  0.227]
group 1 0.1185 [ 0.4288 -0.4765  0.9053] [ 0.2668 -0.2178  0.4846]
group 10 0.111 [ 0.492  -0.5466  1.0386] [ 0.3061 -0.2499  0.556 ]
both 0.1 0.1592 [ 0.2717 -0.2341  0.5058] [ 0.1717 -0.1112  0.2829]
both 1 0.1016 [ 0.6104 -0.5255  1.1359] [ 0.4099 -0.2397  0.6496]
both 10 0.1069 [ 0.7524 -0.7016  1.454 ] [ 0.5343 -0.3116  0.8459]
missing bounds inland [ 0.8        -0.57142857  1.37142857] [ 1.         -0.71428571  1.71428571]
missing bounds whole [0.51428571 0.13333333 0.38095238] [ 0.65714286 -0.8         1.45714286]
exclude genera habitat 126 0.32 [0.1378 0.0359 0.102 ]
exclude genera group 126 0.1356 [ 0.3592 -0.3991  0.7582]
exclude genera both 126 0.153 [ 0.4294 -0.2521  0.6815]
cross Isolepis setacea Eriophorum vaginatum 0.0 0.0 [] 0
cross Ranunculus sceleratus Caltha palustris 1.0 1.0 [] 3
cross Carex lepidocarpa Eriophorum vaginatum 0.0 0.0 [] 0
cross Mentha aquatica Scutellaria galericulata 1.0 1.0 ['12A', '4G'] 7
cross Thysselinum palustre Cicuta virosa 1.0 1.0 ['12A', '4A', '4G'] 1
cross Carex demissa Eriophorum vaginatum 0.0 0.0 ['5H'] 3
[-2.32307692]
```
