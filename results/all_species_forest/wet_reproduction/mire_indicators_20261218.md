# 湿原・泥炭地48種の生育地指標と増光地点での記録率変化

2026-12-18。[前回の48種](vector_habitat_trends_20261218.md)を固定した探索。増光地点の種別平均記録率変化O（ポイント/10年）を応答とする。欧州生育地指標は種の適地を表し、現地の環境変化を測っていない。土壌反応値は低い側が酸性でpHの単位ではない。日照要求性は夜間光とは別の尺度。

## 結果

土壌反応値が低い順に三分するとOの中央値は−9.13（15種）、−6.52（13種）、−4.74（14種）。酸性側で低下が大きい。土壌反応値とOの順位相関は昆虫媒+0.46、風媒2科+0.24。未調整の係数は+1.92、4項目Holm補正p=.017。以下は地域固定効果、調査地点数の対数、島割合階級、送粉群を調整した各1単位あたりの傾き。区間は属クラスタ近似95%。

|項目|既知数|個別モデル|4項目のHolm補正p|同時投入37種|同時投入の属ジャックナイフ名目p|
|---|---:|---:|---:|---:|---:|
|湿潤性|48|−0.83 [−2.66, +1.00]|1|+0.10|.966|
|養分|43|−0.02 [−2.42, +2.37]|1|−4.38|.015|
|土壌反応|42|+1.16 [−0.27, +2.59]|.429|+2.97|.134|
|日照要求性|47|+0.56 [−1.87, +2.99]|1|−0.50|.807|

4指標完備の37種・24属に限っても養分を単独で入れると−0.42。土壌反応も入れると−4.21。両指標の偏相関は+0.71。湿潤性と日照要求性を加えたモデルで、同程度の土壌反応なら養分指標の高い種ほど減る。単純な貧栄養種の選択的減少の予測と合わない。1属除外で養分−4.98～−3.26、土壌反応+1.53～+3.32。1地域除外でも方向は同じ。ただし属ジャックナイフで4項目をHolm補正すると最小pは約.059。その他の湿潤植物と比較した湿原区分との交互作用は養分p=.277、土壌反応p=.371。湿原特有かは不明。

属単位の交差検証で、地域・送粉・調査条件・湿潤性・日照要求性に養分と土壌反応を加えるとOの平均絶対誤差は7.08→6.63（37種）。同地点の年別光応答Yは2.30→2.31（学習側に同地域が残る34種）。光応答の予測改善は再現せず。地点共有と種別推定誤差を直接モデル化できず、増光の因果効果とは解釈できない。

[内陸湿地名簿](../wet_annual/README.md)に32種・17地点。既存の[観測井対応表](../wet_shore/well_support.csv)との共通地点は0。高層湿原5Gが適地の8種は中央値−9.79、他40種は−5.31だが調整差+0.66。水源・地下水依存性は判定できず、乾燥化、富栄養化、被陰の特定には現地の経年データを要する。

## 再現

[前回](vector_habitat_trends_20261218.md)の入力に [EIV_Europe.csv](https://www.sci.muni.cz/botany/juice/NET/sources/EIV_Europe.csv)、wet_shore/well_support.csv、wet_annual/roster.csv.gz、wet_annual/site_trends.csv を追加。学名、次いで受容名で湿潤性が一致する場合に接続。x・空欄は欠測。LはRF光応答の百分位、Yは年別光応答、Tは同月長期比較。追加モデルのpは明示したもの以外は探索的な名目値。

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
import hashlib
f=root/'EIV_Europe.csv'
assert hashlib.sha256(f.read_bytes()).hexdigest()=='ffeb2a5f45c95886625f970734e431098587c65baad7def786d35364a761dbba'
e=pd.read_csv(f,index_col=0,encoding='latin1').apply(pd.to_numeric,errors='coerce')
traits=['F','NUTRI','REACT','LIGHT']
x['F']=x.indicator
for k in traits[1:]:
    x[k]=x.species.map(e[k]).where(x.species.map(e.MOIST).eq(x.F))
    x[k]=x[k].fillna(x.accepted.map(e[k]).where(x.accepted.map(e.MOIST).eq(x.F)))
z=x[x.mires.eq(1)&x.O.notna()].copy()
assert len(z)==48
print(z[['O','L','Y','T']+traits].count())
print(z[['O','L','Y','T']+traits].corr(method='spearman').round(2))
print(z.loc[z[traits].isna().any(axis=1),['species','accepted']+traits])
print(z.groupby('region').size())
print(z.hab.map(lambda a:','.join(sorted(a&sets['mires']))).value_counts())
from scipy.stats import t
def fit(df,cols,y='O',adj=True):
    a=df.dropna(subset=cols+[y]).copy()
    if y=='L':a[y]=a[y].rank(pct=True)*100
    names=cols+(['wind','size','islands'] if adj else [])
    mat=a[names+[y]]
    mat=mat-mat.groupby(a.region).transform('mean') if adj else mat-mat.mean()
    X=mat[names].values
    Y=mat[y].values
    P=np.linalg.pinv(X)
    b=P@Y
    scores=pd.DataFrame((P*(Y-X@b)).T).groupby(a.genus.values).sum().values
    G=len(scores)
    se=np.linalg.norm(scores,axis=0)*np.sqrt(G/(G-1)*(len(a)-1)/(len(a)-np.linalg.matrix_rank(X)-(a.region.nunique() if adj else 1)))
    h=t.ppf(.975,G-1)*se
    return pd.DataFrame(dict(n=len(a),g=G,b=b,lo=b-h,hi=b+h,p=2*t.sf(abs(b/se),G-1)),index=names).loc[cols]
for adj in [False,True]:
    r=pd.concat([fit(z,[k],adj=adj) for k in traits])
    r['holm']=np.minimum(1,np.maximum.accumulate(r.p.sort_values()*np.arange(4,0,-1)))
    print(adj,r.round(4))
print('joint',fit(z,traits).round(3))
for k in ['NUTRI','REACT']:
    for var in ['region','genus']:
        bs=[fit(z[z[var]!=v],[k]).b.iloc[0] for v in z[var].unique()]
        print(k,var,min(bs),max(bs))
    print(k,z.groupby('wind')[[k,'O']].apply(lambda a:a.corr(method='spearman').iloc[0,1]))
    print(k,'other habitat',fit(x[x.mires.eq(0)],[k]).round(3))
    for y in ['L','Y']:
        print(y,fit(z,[k],y).round(3))
    print(z.groupby(pd.qcut(z[k],3),observed=True).O.agg(['size','median',lambda s:(s<0).sum()]))
z['bog']=z.hab.map(lambda a:int('5G' in a))
print(z.groupby('bog').O.agg(['size','median',lambda s:(s<0).sum()]))
print(fit(z,['bog']))
wells=pd.read_csv(root/'wet_shore/well_support.csv')
roster=pd.read_csv(root/'wet_annual/roster.csv.gz').merge(pd.read_csv(root/'wet_annual/site_trends.csv'),on='unit_id')
r=roster[roster.sp.isin(z.sp)]
print('sites',r.unit_id.nunique(),r.sp.nunique())
for w in [wells,wells[(wells.matched_years>=5)&(wells.last_y-wells.first_y>=20)]]:
    q=r.merge(w,on='unit_id')
    print('wells',q.unit_id.nunique(),q.sp.nunique(),q.station.nunique(),q.light.gt(0).sum())
complete=z.dropna(subset=traits)
print('same sample')
for subset in [['NUTRI'],['REACT'],['NUTRI','REACT']]:
    print(fit(complete,subset).round(3))
for key in ['genus','region','species']:
    bs=pd.DataFrame({v:fit(complete[complete[key]!=v],traits).b for v in complete[key].unique()}).T
    print(key,bs[['NUTRI','REACT']].agg(['min','max']).round(3))
    print(bs.nlargest(2,'NUTRI').round(3))
print('rank',fit(complete.assign(O=complete.O.rank(pct=True)*100),traits).round(3))
print('outside',fit(x[x.mires.eq(0)],traits).round(3))
print('RF',fit(complete,traits,'L').round(3))
print('annual',fit(complete,traits,'Y').round(3))
print('raw corr',complete[['NUTRI','REACT']].corr().iloc[0,1])
print('partial corr')
V=complete[traits+['size','islands','wind']]
V=V-V.groupby(complete.region).transform('mean')
A=V.drop(columns=['NUTRI','REACT']).values
B=V[['NUTRI','REACT']].values
print(np.corrcoef((B-A@np.linalg.pinv(A)@B).T))
def jk(s,y):
    s=s.dropna(subset=traits+[y]).copy()
    rows=[]
    for g in s.genus.unique():
        rows.append(fit(s[s.genus!=g],traits,y).b)
    a=pd.DataFrame(rows)
    G=len(a)
    b=fit(s,traits,y).b
    se=a.std()*((G-1)/np.sqrt(G))
    print(y,'jackknife',pd.DataFrame(dict(b=b,se=se,p=2*t.sf(abs(b/se),G-1))).round(4))
for y in ['O','Y']:jk(complete,y)
for y in ['O','Y']:
    for k in traits:x[k+'M']=x[k]*x.mires
    print('interaction',fit(x,traits+['mires']+[k+'M' for k in traits],y).tail(4).round(4))
for y in ['O','Y']:
    s=complete.dropna(subset=[y])
    ok=s.region.map(s.groupby('region').genus.nunique())>1
    for names in [['wind','size','islands','F','LIGHT'],['wind','size','islands']+traits]:
        X=pd.concat([s[names],pd.get_dummies(s.region,dtype=float)],axis=1).to_numpy()
        errs=[]
        for g in s.genus.unique():
            tr=s.genus!=g
            te=~tr&ok
            errs.extend(X[te]@np.linalg.lstsq(X[tr],s[y][tr],rcond=None)[0]-s[y][te].values)
        print(y,names,len(errs),np.mean(np.abs(errs)),np.sqrt(np.mean(np.square(errs))))
```

```text
O        48
L        48
Y        46
T        21
F        48
NUTRI    43
REACT    42
LIGHT    47
dtype: int64
          O     L     Y     T     F  NUTRI  REACT  LIGHT
O      1.00  0.30  0.06  0.07 -0.02   0.17   0.33   0.04
L      0.30  1.00  0.20  0.41  0.02   0.14   0.04   0.09
Y      0.06  0.20  1.00  0.25  0.01  -0.10  -0.04   0.15
T      0.07  0.41  0.25  1.00  0.29  -0.00  -0.21   0.12
F     -0.02  0.02  0.01  0.29  1.00   0.02  -0.12   0.30
NUTRI  0.17  0.14 -0.10 -0.00  0.02   1.00   0.67  -0.55
REACT  0.33  0.04 -0.04 -0.21 -0.12   0.67   1.00  -0.23
LIGHT  0.04  0.09  0.15  0.12  0.30  -0.55  -0.23   1.00
                  species              accepted     F  NUTRI  REACT  LIGHT
14   Dactylorhiza majalis  Dactylorhiza majalis   8.3    2.0    NaN    7.8
28       Cirsium palustre      Cirsium palustre   8.1    NaN    4.0    7.3
68            Geum rivale           Geum rivale   7.5    NaN    5.4    6.3
70        Mentha arvensis       Mentha arvensis   7.5    NaN    5.9    7.1
113      Caltha palustris      Caltha palustris   9.0    NaN    4.8    NaN
164     Utricularia minor     Utricularia minor  11.4    2.0    NaN    8.0
198   Parnassia palustris   Parnassia palustris   8.2    2.0    NaN    8.1
214  Trichophorum alpinum  Trichophorum alpinum   9.5    2.0    NaN    8.0
225   Pinguicula vulgaris   Pinguicula vulgaris   8.5    2.1    NaN    8.1
239     Succisa pratensis     Succisa pratensis   7.2    2.0    NaN    7.2
244       Crepis paludosa       Crepis paludosa   7.9    NaN    6.3    6.9
region
3429     8
3528    16
3628     7
3728     4
3729     2
3827     3
3829     2
4030     6
dtype: int64
hab
5E             15
5E,5F,5H        9
5E,5F           8
5E,5H           5
5G              3
5F              2
5G,5H           2
5F,5H           1
5E,5G           1
5E,5F,5G,5H     1
5F,5G           1
Name: count, dtype: int64
False         n   g       b      lo      hi       p    holm
F      48  34  0.7858 -1.3054  2.8769  0.4500  0.9000
NUTRI  43  29  1.2117 -0.5392  2.9625  0.1673  0.5020
REACT  42  29  1.9170  0.6537  3.1804  0.0043  0.0172
LIGHT  47  33  0.6855 -3.5909  4.9619  0.7462  0.9000
True         n   g       b      lo      hi       p    holm
F      48  34 -0.8278 -2.6560  1.0003  0.3636  1.0000
NUTRI  43  29 -0.0214 -2.4174  2.3747  0.9856  1.0000
REACT  42  29  1.1585 -0.2680  2.5850  0.1074  0.4294
LIGHT  47  33  0.5563 -1.8737  2.9864  0.6441  1.0000
joint         n   g      b     lo     hi      p
F      37  24  0.098 -2.911  3.107  0.947
NUTRI  37  24 -4.382 -6.943 -1.822  0.002
REACT  37  24  2.971  0.963  4.979  0.006
LIGHT  37  24 -0.503 -3.348  2.342  0.718
NUTRI region -1.707315617919294 1.0338001731630166
NUTRI genus -1.707315617919293 0.6264577977462722
NUTRI wind
0    0.332981
1    0.069091
dtype: float64
NUTRI other habitat         n   g      b     lo     hi     p
NUTRI  80  58  0.574 -0.973  2.121  0.46
L         n   g      b     lo      hi      p
NUTRI  43  29  4.353 -4.521  13.228  0.324
Y         n   g      b     lo    hi     p
NUTRI  41  29  0.121 -0.898  1.14  0.81
              size    median  <lambda_0>
NUTRI                                   
(0.999, 2.0]    23 -7.128943          19
(2.0, 2.4]       6 -2.973753           4
(2.4, 6.1]      14 -5.257677          13
REACT region 0.03418002868531467 2.273912529211617
REACT genus 0.03418002868531495 1.4550505717300604
REACT wind
0    0.462242
1    0.243928
dtype: float64
REACT other habitat         n   g      b    lo     hi      p
REACT  87  62  0.429 -2.31  3.168  0.755
L         n   g      b     lo     hi      p
REACT  42  29  0.932 -4.105  5.968  0.708
Y         n   g      b     lo     hi      p
REACT  40  29  0.086 -0.432  0.605  0.736
                           size    median  <lambda_0>
REACT                                                
(1.5990000000000002, 3.9]    15 -9.132190          13
(3.9, 5.733]                 13 -6.515721          11
(5.733, 8.2]                 14 -4.737616          11
     size    median  <lambda_0>
bog                            
0      40 -5.305731          34
1       8 -9.792249           7
      n   g         b        lo        hi         p
bog  48  34  0.656585 -3.652143  4.965312  0.758488
sites 17 32
wells 0 0 0 0
wells 0 0 0 0
same sample
        n   g      b     lo     hi      p
NUTRI  37  24 -0.422 -3.036  2.192  0.741
        n   g      b     lo     hi      p
REACT  37  24  1.332 -0.284  2.947  0.102
        n   g      b    lo     hi      p
NUTRI  37  24 -4.207 -6.27 -2.144  0.000
REACT  37  24  2.923  1.26  4.587  0.001
genus      NUTRI  REACT
min -4.978  1.534
max -3.257  3.315
                  F  NUTRI  REACT  LIGHT
Carex        -1.806 -3.257  1.785  0.783
Rhynchospora -0.228 -3.821  3.004 -0.144
region      NUTRI  REACT
min -7.331  1.534
max -3.425  4.076
          F  NUTRI  REACT  LIGHT
3429 -0.229 -3.425  3.806  0.055
3728 -0.071 -3.780  3.080 -0.494
species      NUTRI  REACT
min  -5.15  1.534
max  -3.43  3.247
                       F  NUTRI  REACT  LIGHT
Carex dioica      -0.740 -3.430  3.231  0.277
Rhynchospora alba -0.228 -3.821  3.004 -0.144
rank         n   g       b      lo      hi      p
F      37  24  -1.283 -14.654  12.088  0.844
NUTRI  37  24 -13.110 -23.318  -2.903  0.014
REACT  37  24   5.760  -0.959  12.479  0.089
LIGHT  37  24   3.899  -6.212  14.010  0.433
outside         n   g      b     lo     hi      p
F      72  55 -1.632 -2.866 -0.398  0.010
NUTRI  72  55  0.840 -1.209  2.890  0.415
REACT  72  55 -0.069 -3.499  3.362  0.968
LIGHT  72  55  0.536 -1.511  2.582  0.602
RF         n   g       b      lo      hi      p
F      37  24  13.502  -9.244  36.248  0.232
NUTRI  37  24   5.051 -10.115  20.216  0.498
REACT  37  24   2.270  -5.709  10.249  0.562
LIGHT  37  24  19.576   7.250  31.901  0.003
annual         n   g      b     lo     hi      p
F      35  24  0.281 -1.311  1.874  0.718
NUTRI  35  24 -0.883 -1.717 -0.050  0.039
REACT  35  24  0.699  0.050  1.347  0.036
LIGHT  35  24 -0.258 -0.871  0.354  0.392
raw corr 0.5906866562811519
partial corr
[[1.         0.70972993]
 [0.70972993 1.        ]]
O jackknife             b      se       p
F      0.0975  2.2751  0.9662
NUTRI -4.3824  1.6630  0.0148
REACT  2.9708  1.9097  0.1335
LIGHT -0.5028  2.0318  0.8067
Y jackknife             b      se       p
F      0.2811  1.1546  0.8098
NUTRI -0.8835  0.6818  0.2079
REACT  0.6987  0.4593  0.1418
LIGHT -0.2585  0.4936  0.6055
interaction           n   g       b      lo      hi       p
FM      109  76  1.7050 -1.2681  4.6780  0.2569
NUTRIM  109  76 -1.5916 -4.4839  1.3007  0.2765
REACTM  109  76  1.7081 -2.0738  5.4901  0.3711
LIGHTM  109  76 -1.5701 -5.8933  2.7531  0.4716
interaction          n   g       b      lo      hi       p
FM      98  68  0.2657 -0.6302  1.1616  0.5559
NUTRIM  98  68 -0.2148 -0.8896  0.4599  0.5273
REACTM  98  68  0.5987 -0.2450  1.4424  0.1613
LIGHTM  98  68 -0.7250 -1.4252 -0.0249  0.0426
O ['wind', 'size', 'islands', 'F', 'LIGHT'] 37 7.076158398390552 10.466504990760466
O ['wind', 'size', 'islands', 'F', 'NUTRI', 'REACT', 'LIGHT'] 37 6.626099462171878 9.737178945255557
Y ['wind', 'size', 'islands', 'F', 'LIGHT'] 34 2.2983726638456337 2.9994727985374396
Y ['wind', 'size', 'islands', 'F', 'NUTRI', 'REACT', 'LIGHT'] 34 2.3119601093065603 3.001447660304144
```
