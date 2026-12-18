# 湿潤植物の生育地3群と送粉様式ごとの記録率変化

2026-12-18。[種別応答の先行分析](vector_trends_20261218.md)の昆虫媒123種と風媒のカヤツリグサ科・イネ科44種に、既存の3群定義（alan_habitats_20261218.zip の test.py）を適用。候補入りを条件にしない。事後探索であり別標本での再現ではない。

## 増光地点における種ごとの平均記録率変化

[Pladiasの適地](../seven_moth/habitat_optima.csv.gz)が既知の149種のうち増光地点での値がある145種が対象。下表は種間中央値（ポイント/10年）。「他」はその適地コードを含まない適地既知種。群は重複し、地点の実測環境ではない。

|適地|昆虫媒 該当 / 他|風媒2科 該当 / 他|調整後の平均差と属クラスタ95%区間|
|---|---:|---:|---:|
|水草・ヨシ群落等 3A/B/C、4A/D/E|−3.45 / −4.65|−3.23 / −4.90|+2.48 [−0.19, +5.15]|
|泥質岸・湿性一年草群落等 4C/F/H/I/J、6G|−4.78 / −3.22|−4.28 / −5.07|−1.12 [−2.68, +0.44]|
|湿原・泥炭地 5E/F/G/H|−5.52 / −3.17|−7.13 / −1.38|−2.32 [−5.33, +0.69]|

湿原・泥炭地を適地に含む種は昆虫媒26/29、風媒15/19が減少。他は51/76と12/21。線形確率モデルの調整差は+14.4ポイント [−3.5, +32.3]。泥質岸等で共通した減少の上乗せは確認できない。

## 調整と感度

種等重み。3適地と送粉群を同時に入れた湿原・泥炭地の差は−4.34。主要5度区画固定効果、地点数の対数、島割合階級（数値）、湿潤性を加えると−2.32（名目p=.129）。全24順序で変数追加時の係数変化を平均すると地点数+0.99、地域+0.55、湿潤性+0.51、島割合−0.04。これは係数変化の記述であり原因の寄与率ではない。地点数は種の分布の広さと観察機会の両方に関係し得る。

1属ずつ除くと−2.88～−1.18、主要地域を1つずつ外すと−3.81～−1.50。Carexを除くと−1.18、30地点以上で−2.20、3適地のうち複数に該当する種を除くと−3.74。

増光地点での変化Oと光応答の各推定L（RF、外れ値のため百分位順位）、Y（年変動）、T（同月長期比較）を別々に評価した。0は交互作用なしの適地係数、1は3適地×風媒を追加した場合の交互作用。各モデルの3項目、計24項目をHolm補正した。最小補正p=.542（Lの湿原×風媒）。Oの湿原×風媒は−2.56 [−7.77,+2.65]。適地ごとの光応答の違いを支持する明瞭な証拠は得られない。種別推定の誤差・地点共有はモデル化できていない。水位、管理、現地の植生遷移の情報は含まない。

## 再現方法

[先行分析](vector_trends_20261218.md)と同じ5入力に seven_moth/habitat_optima.csv.gz を加え、同じ配置で実行。wind=0は昆虫媒、1は風媒2科。

```python
from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).parent
a=pd.read_csv(root/'all_species.csv.gz').query("status=='evaluated'")
d=pd.read_csv(root/'wet_reproduction/species.csv').merge(a,on=['sp','species'],validate='1:1')
p=d['Pollination syndrome'].fillna('')
i=p.str.contains('insect-pollination')
w=p.str.contains('wind-pollination')
d['genus']=d.species.str.split().str[0]
cy=d.genus.isin('Eriophorum Carex Rhynchospora Schoenoplectus Eleocharis Isolepis Trichophorum Cladium Blysmus Scirpoides Cyperus'.split())
po=d.genus.isin('Calamagrostis Alopecurus Glyceria Polypogon Poa Phragmites Phalaris Catabrosa Leersia'.split())
I=i&~w
W=w&~i&(cy|po)
d['L']=10*d.light_response
d['O']=d.observed_at_brightening
d['G']=d.gain_light
d['J']=(d.L.lt(0)&d.O.lt(0)).where(d.L.notna()&d.O.notna()).astype(float)
from scipy.stats import binomtest
assert len(a)==3901 and len(d)==363 and d.indicator.min()>7 and not (I&W).any()
for file,key in [('long','T'),('year','Y')]:
    t=pd.read_csv(root/(file+'.csv.gz')).set_index('sp')
    assert d.sp.isin(t.index).all()
    for col in ['slope','q','lo','hi']:
        d[key if col=='slope' else key+col]=d.sp.map(t[col])
m=pd.read_csv(root/'decline_traits/moisture_evidence.csv.gz').set_index('sp')
d['region']=d.sp.map(m.site_region)
h=pd.read_csv(root/'seven_moth/habitat_optima.csv.gz')
d['hab']=d.sp.map(h.optimum.str.split().str[0].groupby(h.sp).agg(set))
sets={'water':set('3A 3B 3C 4A 4D 4E'.split()),'banks':set('4C 4F 4H 4I 4J 6G'.split()),'mires':set('5E 5F 5G 5H'.split())}
d['wind']=W.astype(int)
d['size']=np.log(d.sites)
d['islands']=d.sp.map(m.island_band)
x=d[(I|W)&d.hab.notna()].copy()
for name,codes in sets.items():
    x[name]=x.hab.map(lambda v:int(bool(v&codes)))
print(x.groupby('wind')[['water','banks','mires','O','L','Y','T']].count())
for k in sets:
    print(k,x.groupby(['wind',k])[['O','L','Y','T']].median().round(3))
    print(x.groupby(['wind',k])[['O','L','Y','T']].count())
print(x.groupby(['wind','region']).size().unstack().to_string())
from scipy.stats import t
def fit(z,key,inter=False,rank=False,adj=True):
    z=z.dropna(subset=[key]).copy()
    cols=['water','banks','mires','wind']
    if inter:
        for c in list(sets):
            z[c+'W']=z[c]*z.wind
            cols.append(c+'W')
    if adj:cols+=['indicator','size','islands']
    if rank:z[key]=100*(z[key].rank()-.5)/len(z)
    a=z[cols+[key]]
    a=a-a.groupby(z.region).transform('mean') if adj else a-a.mean()
    X=a[cols].to_numpy()
    y=a[key].to_numpy()
    assert np.linalg.matrix_rank(X)==len(cols)
    P=np.linalg.pinv(X)
    b=P@y
    scores=pd.DataFrame((P*(y-X@b)).T).groupby(z.genus.values).sum().values
    G=len(scores)
    se=np.linalg.norm(scores,axis=0)*np.sqrt(G/(G-1)*(len(z)-1)/(len(z)-len(cols)-(z.region.nunique() if adj else 1)))
    half=t.ppf(.975,G-1)*se
    return pd.DataFrame(dict(b=b,low=b-half,high=b+half,p=2*t.sf(abs(b/se),G-1)),index=cols)
out={}
for key in ['O','L','Y','T']:
    rank=key=='L'
    for inter in [False,True]:
        rows=[c+('W' if inter else '') for c in sets]
        out[key+str(int(inter))]=fit(x,key,inter,rank).loc[rows]
r=pd.concat(out)
r["holm"]=np.minimum(1,np.maximum.accumulate(r.p.sort_values()*np.arange(len(r),0,-1)))
print(r.round(4))
for rank,adj in [(False,False),(False,True),(True,True)]:
    print('O',rank,adj,fit(x,'O',rank=rank,adj=adj).iloc[:3].round(3))
for k in ['genus','region']:
    s=pd.DataFrame([fit(x[x[k]!=v],'O').b for v in x[k].unique()])
    print(k,s.mires.min(),s.mires.max())
for tag,z in [('no Carex',x[x.genus!='Carex']),('sites30',x[x.sites>=30]),('no mixed',x[x[list(sets)].sum(axis=1)<2])]:
    print(tag,len(z),fit(z,'O').loc['mires'].round(3).values)
print(x[x.mires.eq(1)&x.O.notna()].groupby('wind').O.agg(['size',lambda a:(a<0).sum()]))
from itertools import permutations
z=x.dropna(subset=['O']).copy()
z['decline']=z.O.lt(0).astype(float)
print(z.groupby(['wind','mires']).decline.agg(['size','sum']))
print('decline',fit(z,'decline').loc['mires'])
D=pd.get_dummies(z.region,drop_first=True,dtype=float)
groups={'region':D,'sites':z[['size']],'island':z[['islands']],'indicator':z[['indicator']]}
def coef(keys):
    X=pd.concat([z[['mires','water','banks','wind']]]+[groups[k] for k in keys],axis=1)
    return np.linalg.lstsq(X-X.mean(),z.O-z.O.mean(),rcond=None)[0][0]
deltas={k:[] for k in groups}
for perm in permutations(groups):
    for j,k in enumerate(perm):
        deltas[k].append(coef(perm[:j+1])-coef(perm[:j]))
print('average shift', {k:round(np.mean(v),4) for k,v in deltas.items()})
print('mires by genus')
print(z[z.mires.eq(1)].groupby('genus').O.agg(['size','median']).round(2).sort_values('size',ascending=False).head())
print(z.groupby(['wind','mires'])['sites'].median())
```

```text
      water  banks  mires    O    L   Y   T
wind                                       
0       109    109    109  105  109  95  37
1        40     40     40   40   40  38  12
water                 O      L      Y      T
wind water                            
0    0     -4.654  0.214 -0.029 -2.307
     1     -3.448 -0.022 -0.058  0.174
1    0     -4.901 -0.338  0.492  4.215
     1     -3.227 -0.049  0.392  6.210
             O   L   Y   T
wind water                
0    0      51  55  43  23
     1      54  54  52  14
1    0      32  32  30   8
     1       8   8   8   4
banks                 O      L      Y      T
wind banks                            
0    0     -3.222  0.193  0.283  2.377
     1     -4.778 -0.113 -0.502 -1.128
1    0     -5.069 -0.466  0.542  9.779
     1     -4.276  0.018  0.026  4.122
             O   L   Y   T
wind banks                
0    0      70  73  62  23
     1      35  36  33  14
1    0      27  27  25   4
     1      13  13  13   8
mires                 O      L      Y      T
wind mires                            
0    0     -3.171  0.037 -0.016 -1.620
     1     -5.521  0.214 -0.129  3.783
1    0     -1.384  0.308  0.631  4.122
     1     -7.129 -1.142  0.442  8.200
             O   L   Y   T
wind mires                
0    0      76  80  66  20
     1      29  29  29  17
1    0      21  21  21   8
     1      19  19  17   4
region  3429  3525  3528  3628  3728  3729  3827  3829  4030
wind                                                        
0          6     1    36    42     6     1     8     1     8
1          5     2     7    11     3     1     3     1     7
                 b      low     high       p    holm
O0 water    2.4808  -0.1892   5.1507  0.0682  1.0000
   banks   -1.1214  -2.6821   0.4393  0.1570  1.0000
   mires   -2.3210  -5.3285   0.6865  0.1288  1.0000
O1 waterW  -2.3080  -6.5143   1.8983  0.2787  1.0000
   banksW  -1.7677  -7.0721   3.5368  0.5097  1.0000
   miresW  -2.5591  -7.7715   2.6533  0.3321  1.0000
L0 water   -8.0747 -21.1854   5.0361  0.2244  1.0000
   banks    1.4082 -11.2774  14.0937  0.8260  1.0000
   mires  -10.9571 -22.7024   0.7883  0.0671  1.0000
L1 waterW  -5.9590 -43.1498  31.2319  0.7511  1.0000
   banksW   4.1055 -17.9841  26.1951  0.7129  1.0000
   miresW -22.3181 -41.4287  -3.2075  0.0226  0.5419
Y0 water    0.0808  -1.0033   1.1648  0.8826  1.0000
   banks   -0.5608  -1.4135   0.2919  0.1945  1.0000
   mires   -0.1681  -1.1555   0.8194  0.7359  1.0000
Y1 waterW   0.4194  -2.0758   2.9145  0.7390  1.0000
   banksW   0.9148  -0.8337   2.6633  0.3011  1.0000
   miresW  -0.2395  -1.8842   1.4053  0.7729  1.0000
T0 water   -4.5953 -12.6065   3.4158  0.2532  1.0000
   banks    1.4046  -8.0445  10.8536  0.7654  1.0000
   mires    1.6146  -4.7883   8.0175  0.6131  1.0000
T1 waterW   8.8650  -7.7594  25.4893  0.2876  1.0000
   banksW   4.6466  -7.2379  16.5311  0.4341  1.0000
   miresW   0.3388 -12.1399  12.8175  0.9565  1.0000
O False False            b    low   high      p
water -0.908 -3.819  2.004  0.537
banks -1.462 -3.587  0.663  0.175
mires -4.336 -7.094 -1.578  0.002
O False True            b    low   high      p
water  2.481 -0.189  5.151  0.068
banks -1.121 -2.682  0.439  0.157
mires -2.321 -5.328  0.687  0.129
O True True             b     low    high      p
water  10.126   0.443  19.809  0.041
banks  -6.152 -12.822   0.518  0.070
mires  -8.826 -19.790   2.138  0.113
genus -2.881646514053698 -1.182671460142526
region -3.812612953123806 -1.4965341095923097
no Carex 132 [-1.183 -3.417  1.052  0.296]
sites30 127 [-2.199 -4.775  0.376  0.093]
no mixed 108 [-3.74  -8.368  0.887  0.111]
      size  <lambda_0>
wind                  
0       29          26
1       19          15
            size   sum
wind mires            
0    0        76  51.0
     1        29  26.0
1    0        21  12.0
     1        19  15.0
decline b       0.143916
low    -0.035184
high    0.323016
p       0.113935
Name: mires, dtype: float64
average shift {'region': np.float64(0.5499), 'sites': np.float64(0.9884), 'island': np.float64(-0.035), 'indicator': np.float64(0.5115)}
mires by genus
               size  median
genus                      
Carex            10   -6.26
Eriophorum        3   -7.13
Trichophorum      2  -14.28
Calamagrostis     2  -11.33
Pedicularis       2  -10.92
wind  mires
0     0        190.0
      1        388.0
1     0        179.0
      1        138.0
Name: sites, dtype: float64
```
