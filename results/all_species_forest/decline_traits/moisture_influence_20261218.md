# 湿潤性の差は調査地点数の多い種に集中するか

[元の比較](../wet_environment/environment.csv)の frozen 行を再現した。候補158種、参照1,419種、49層、主要調査地域12。候補ごとに同じ地域・島割合区分・地点数区分の参照平均を引き、等重みで平均した。地点数は調査への寄与規模で、現地の個体数や出現頻度を表さない。気候など4変数を追加した +0.534 の再推定にはリポジトリ外の地点表が必要である。

|比較|残存候補|差|地域ジャックナイフ近似95%区間|
|---|---:|---:|---:|
|全体|158|+0.592|+0.191〜+0.994|
|地点数上位20候補を除く|138|+0.551|+0.137〜+0.964|
|1,000地点以下の層|124|+0.609|+0.102〜+1.116|
|300地点以下の層|93|+0.452|−0.314〜+1.217|
|層内差の両端20候補ずつを除く|118|+0.457|+0.084〜+0.831|

地点数上位20種と層内差が正に大きい上位20種で共通するのは2種。候補・参照を1種ずつ除いた全1,577通りで符号は維持された。層内差が正の候補は84/158、中央値は+0.217。正の寄与だけを狙って落とすと上位20種で差は+0.013まで縮み、21種で初めて非正になる。これは候補のみを除外し、層定義と参照集合を固定したときの最小数である。結果を使った選択なので、効果がその21種だけにあるとはいえない。

候補を除いたときは候補の残る層だけを使用。参照を除いたときは該当層の平均を再計算し、参照がなくなった層は除外した。地域別に削除する際は選ばれた種集合を固定。区間は地域間の変動の目安で、候補選択、トリミングの順位、系統や共有地点の依存、多重比較は扱っていない。種の除外は感度分析である。

## 再現

このフォルダに次のコードを audit.py として置き Python 3、pandas、NumPy、SciPy で実行。入力は [候補表](cohort.csv) と [湿潤性表](moisture_evidence.csv.gz)。出力の比較行は候補数、参照数、地域数、差、下限、上限の順。

```python
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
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
a=f[f.candidate].merge(c[['sp','sites']],on='sp',validate='1:1')
assert len(a)==158 and len(f)==1577 and a.stratum.nunique()==49
assert np.isclose(a.contrast.mean(),.5922104455502863)
def report(label,d):
    regions=d.groupby('site_region').contrast.agg(['size','sum'])
    n=len(regions)
    z=(d.contrast.sum()-regions['sum'])/(len(d)-regions['size'])
    half=t.ppf(.975,n-1)*np.sqrt((n-1)/n*((z-z.mean())**2).sum())
    b=d.contrast.mean()
    print(label,len(d),len(f[(~f.candidate)&f.stratum.isin(d.stratum)]),n,*np.round([b,b-half,b+half],4))
report('baseline',a)
for cap in [1000,300,100,30,10]:
    report('sites<='+str(cap),a[a.sites<=cap])
for col in ['sites','contrast']:
    d=a.sort_values(col,ascending=False)
    print(col,'top',list(d.species.head(5)))
    for k in [1,5,10,15,20]:
        report(col+' omit '+str(k),d.iloc[k:])
    if col=='contrast':
        print('minimum deletions for nonpositive mean',np.flatnonzero(d.contrast.cumsum().values>=d.contrast.sum())[0]+1)
print('positive,zero',sum(a.contrast>1e-10),sum(abs(a.contrast)<1e-10))
print('candidate deletion range',((a.contrast.sum()-a.contrast)/157).agg(['min','max']).values)
print('by band',a.groupby('site_band').contrast.agg(['size','mean','sum']))
# Rebalance each stratum after a reference deletion. Drop unsupported candidates.
r=f[~f.candidate].copy()
r['m']=r.groupby('stratum').sp.transform('size')
r['n']=r.stratum.map(a.groupby('stratum').size())
r['new']=np.where(r.m>1,a.contrast.mean()+r.n*r.contrast/((r.m-1)*len(a)),
    (a.contrast.sum()-r.stratum.map(a.groupby('stratum').contrast.sum()))/(len(a)-r.n))
print('reference deletion range',r.new.min(),r.new.max(),'max candidates lost',r.loc[r.m==1,'n'].max())
for idx in [r.new.idxmin(),r.new.idxmax()]:
    v=f.drop(idx)
    ref=v[~v.candidate].groupby('stratum').indicator.mean()
    assert np.isclose((a.indicator-a.stratum.map(ref)).mean(),r.loc[idx,'new'])
print('top sites ties at cutoffs',[(k,int((a.sites==a.sites.nlargest(k).min()).sum())) for k in (1,5,10,15,20)])
for k in [5,10,20]:
    report('trim each tail '+str(k),a.sort_values('contrast').iloc[k:-k])
print('median',a.contrast.median())
print('top20 overlap',len(set(a.nlargest(20,'sites').sp)&set(a.nlargest(20,'contrast').sp)))
```

```text
baseline 158 1419 12 0.5922 0.1909 0.9935
sites<=1000 124 1308 12 0.609 0.1024 1.1155
sites<=300 93 1124 12 0.4517 -0.3138 1.2173
sites<=100 73 937 10 0.382 -0.4363 1.2004
sites<=30 50 587 10 0.6635 -0.5059 1.8328
sites<=10 27 295 10 0.533 -0.4208 1.4868
sites top ['Juncus effusus', 'Senecio vulgaris', 'Epilobium hirsutum', 'Ficaria verna', 'Solanum dulcamara']
sites omit 1 157 1419 12 0.5828 0.1939 0.9717
sites omit 5 153 1419 12 0.5734 0.1914 0.9554
sites omit 10 148 1419 12 0.6 0.1721 1.0278
sites omit 15 143 1419 12 0.6032 0.1621 1.0443
sites omit 20 138 1419 12 0.5508 0.1372 0.9644
contrast top ['Myriophyllum verticillatum', 'Oenanthe fluviatilis', 'Ceratophyllum demersum', 'Vaccinium oxycoccos', 'Nymphaea candida']
contrast omit 1 157 1419 12 0.5564 0.2023 0.9106
contrast omit 5 153 1395 11 0.4256 0.0878 0.7634
contrast omit 10 148 1395 11 0.2771 0.0308 0.5235
contrast omit 15 143 1394 11 0.1416 -0.1037 0.3869
contrast omit 20 138 1394 11 0.0129 -0.1896 0.2153
minimum deletions for nonpositive mean 21
positive,zero 84 0
candidate deletion range [0.55643233 0.63897612]
by band            size      mean        sum
site_band                           
0            27  0.532978  14.390405
1            23  0.816649  18.782934
2            23 -0.229775  -5.284820
3            20  0.706189  14.123777
4            31  1.080655  33.500299
5            34  0.531078  18.056656
reference deletion range 0.5615875821461473 0.605501584790792 max candidates lost 1
top sites ties at cutoffs [(1, 1), (5, 1), (10, 1), (15, 1), (20, 1)]
trim each tail 5 148 1390 11 0.5753 0.2292 0.9215
trim each tail 10 138 1373 11 0.5311 0.1201 0.9422
trim each tail 20 118 1346 10 0.4574 0.0843 0.8306
median 0.2169240669240673
top20 overlap 2
```
