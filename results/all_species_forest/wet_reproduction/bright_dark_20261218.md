# 増光・暗化地点の比較と湿潤性勾配の識別範囲

2026-12-18。[前回](mire_hydrology_20261218.md)の145種の勾配について、暗化地点の種別傾きは保存された集計から復元できない。そこで地点集計と種別集計を分けた。暗化地点にも湿潤植物の平均記録率の低下がある。暗化側にも同じ湿潤性勾配があるかは未判定。

## 同じ地域での地点比較

[水面照合パネル](https://github.com/zuizui0223/alan/tree/b780370/results/all_species_forest/wet_water)の1999–2024年。湿潤性7超の候補58種と参照305種を起点に、両群が記録された座標を利用。期間中の名簿は地点によって異なる。光傾きの絶対値が1e−8 DN/10年以下の66地点を除いた。単位は記録率のポイント/10年。

|群|増光331地点の平均|暗化1,310地点の平均|区画内調整差（増光−暗化）と95%区間|
|---|---:|---:|---:|
|候補|−5.33|−1.96|−1.15 [−3.03,+0.72]|
|参照|−4.03|−1.41|−0.06 [−1.62,+1.51]|
|候補−参照|−1.30|−0.55|−1.09 [−3.05,+0.87]|
|各群の平均種数で加重した合成値|−4.47|−1.54|−0.49 [−1.89,+0.92]|

調整差は両方向のそろう100 kmの31区画、増光286・暗化1,124地点で推定。区画固定効果、初期光・気温・降水・建物被覆と後者3項目の変化、島区分、調査努力・期間・季節、群別種数、水面積・水検出頻度の初期値と変化を調整。区画クラスタ近似区間。地点等重み。合成値は資料別原データを復元した値ではない。区画固定効果のみの合成差は+0.04。全調整で1区画ずつ外すと−0.86～−0.13。光変化の絶対値1超、2超に限ると−0.80、−0.94で両区間は0を含む。候補は増光側の低下などで選抜済みであり独立検証には使えない。

## 種ごとの湿潤性1単位あたりの係数

[既存の種別推定](vector_trends_20261218.md)の1992–2024年。送粉様式・適地既知という制約を外し、湿潤性7超の363種から応答別に有効な種を使用。主要5度区画固定効果、対数地点数、島割合階級を調整。種等重み、属クラスタ近似95%区間。

|応答|有効種|傾き [95%区間]|全手法で共通の76種|
|---|---:|---:|---:|
|O 増光地点での変化|351|−1.43 [−2.07,−0.78]|−0.64 [−1.40,+0.13]|
|L RF光応答の百分位|362|−1.49 [−4.11,+1.13]|−3.63 [−11.51,+4.25]|
|T 同じ月の長期光応答|76|+0.19 [−2.09,+2.47]|同左|
|Y 同地点での年別光応答|294|−0.04 [−0.50,+0.43]|−0.24 [−0.49,+0.02]|

Oは光変化の強度との交互作用ではない。Lは各比較内で順位化。Tは10 DN/10年の増光速度差、Yは10 DNの明るさの差に対する応答。共通種は調査条件の厳しい部分集合。種別の推定誤差・座標共有は未反映。種別×座標別の all_species_rf_sites.parquet が得られた場合には同種・同区画で両方向がそろう比較により、光変化方向×湿潤性を検証できる。

## 再現

[種別分析](vector_trends_20261218.md)と同じ all_species.csv.gz、year.csv.gz、long.csv.gz、decline_traits/moisture_evidence.csv.gz に [coordinate_trends.csv.gz](https://github.com/zuizui0223/alan/blob/b780370/results/all_species_forest/wet_water/coordinate_trends.csv.gz) を coord.csv.gz として追加する。出力のallは種別で湿潤性7超の制約を外した参考値。地点別の表は順に区画のみ、環境・調査条件、水面情報も追加したモデル。

```python
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import t
root=Path(__file__).parent
d=pd.read_csv(root/'coord.csv.gz')
assert len(d)==d.unit_id.nunique()==1707
d['up']=(d.light>1e-8).astype(float)
d['down']=(-d.light).clip(lower=0)/10
d['rise']=d.light.clip(lower=0)/10
d['pooled']=(d.nc*d.candidate_rate+d.nr*d.reference_rate)/(d.nc+d.nr)
resp=['candidate_rate','reference_rate','rate_difference','pooled']
base='light0 temp0 rain0 temp_trend rain_trend built0 built effort days start span years spring summer autumn island nc nr'.split()
hyd='area0 freq0 area_trend freq_trend'.split()
def select(d,cut=1e-8):
    s=d[d.light.abs()>cut]
    g=s.groupby('block').up
    return s[g.transform('nunique')==2].copy()
def fit(s,cols,ys=resp,cluster='block'):
    c=cols+ys
    a=s[c]-s.groupby(cluster)[c].transform('mean')
    X=a[cols].values;Y=a[ys].values
    N=len(s);G=s[cluster].nunique()
    P=np.linalg.pinv(X);B=P@Y
    res=Y-X@B
    ans=[]
    for j in range(len(ys)):
        score=pd.DataFrame((P*res[:,j]).T).groupby(s[cluster].values).sum().values
        se=np.linalg.norm(score,axis=0)*np.sqrt(G/(G-1)*(N-1)/(N-G-np.linalg.matrix_rank(X)))
        h=t.ppf(.975,G-1)*se
        for k in range(min(2 if cols[0]=='rise' else 1,len(cols))):
            b=B[k,j]
            ans.append([ys[j],cols[k],b,b-h[k],b+h[k],2*t.sf(abs(b/se[k]),G-1)])
    return pd.DataFrame(ans,columns=['response','term','b','lo','hi','p']).set_index(['response','term'])
for cut in [1e-8,1,2]:
    s=select(d,cut)
    print('cut',cut,len(s),s.block.nunique(),s.up.sum())
    if cut==1e-8:
        print('all',d[d.light.abs()>cut].groupby('up')[resp].mean())
        print('common',s.groupby('up')[resp].mean())
        for v in [[],base]:
            print(fit(s,['up']+v).round(3))
    print(fit(s,['up']+base+hyd).round(3))
s=select(d)
print(fit(s,['rise','down']+base+hyd).round(3))
bs=pd.concat([fit(s[s.block!=g],['up']+base+hyd).b for g in s.block.unique()],axis=1)
print('omit block',bs.min(axis=1),bs.max(axis=1))
m=pd.read_csv(root/'decline_traits/moisture_evidence.csv.gz').dropna(subset=['indicator'])
a=pd.read_csv(root/'all_species.csv.gz').query("status=='evaluated'")
q=m.merge(a,on=['sp','species'],validate='1:1')
q['genus']=q.species.str.split().str[0]
q['O']=q.observed_at_brightening
q['L']=q.light_response
q['size']=np.log(q.sites)
q['F']=q.indicator
for k,f in [('Y','year'),('T','long')]:
    q[k]=q.sp.map(pd.read_csv(root/(f+'.csv.gz')).set_index('sp').slope)
def species_test(x,key):
    x=x.dropna(subset=[key,'site_region','island_band','F','size']).copy()
    if key=='L':x[key]=100*x[key].rank(pct=True)
    cols=['F','island_band','size',key]
    v=x[cols]-x.groupby('site_region')[cols].transform('mean')
    X=v[cols[:-1]].values
    Y=v[key].values
    P=np.linalg.pinv(X)
    b=P@Y
    r=pd.Series(P[0]*(Y-X@b),index=x.index).groupby(x.genus).sum()
    G=len(r);n=len(x)
    h=t.ppf(.975,G-1)*np.sqrt((r@r)*G/(G-1)*(n-1)/(n-x.site_region.nunique()-3))
    return [n,G,*np.round([b[0],b[0]-h,b[0]+h],4).tolist()]
for name,x in [('wet',q[q.F>7]),('all',q)]:
    for k in ['O','L','T','Y']:
        print(name,k,species_test(x,k))
    same=x.dropna(subset=['O','L','T','Y'])
    for k in ['O','L','T','Y']:
        print(name,'same',k,species_test(same,k))
```

```text
cut 1e-08 1410 31 286.0
all      candidate_rate  reference_rate  rate_difference    pooled
up                                                            
0.0       -1.964540       -1.413167        -0.551373 -1.541485
1.0       -5.329311       -4.032283        -1.297028 -4.465630
common      candidate_rate  reference_rate  rate_difference    pooled
up                                                            
0.0       -2.284718       -1.512565        -0.772154 -1.690469
1.0       -3.881646       -2.740482        -1.141164 -3.110208
                          b     lo     hi      p
response        term                            
candidate_rate  up   -0.499 -2.744  1.746  0.653
reference_rate  up    0.426 -1.304  2.157  0.619
rate_difference up   -0.925 -2.401  0.551  0.210
pooled          up    0.043 -1.757  1.843  0.961
                          b     lo     hi      p
response        term                            
candidate_rate  up   -1.236 -3.029  0.557  0.170
reference_rate  up   -0.218 -1.696  1.260  0.765
rate_difference up   -1.018 -2.912  0.876  0.281
pooled          up   -0.606 -1.939  0.728  0.361
                          b     lo     hi      p
response        term                            
candidate_rate  up   -1.151 -3.026  0.724  0.220
reference_rate  up   -0.057 -1.621  1.507  0.941
rate_difference up   -1.094 -3.054  0.866  0.263
pooled          up   -0.486 -1.893  0.921  0.486
cut 1 1134 24 151.0
                          b     lo     hi      p
response        term                            
candidate_rate  up   -1.921 -4.146  0.304  0.087
reference_rate  up   -0.249 -2.415  1.917  0.814
rate_difference up   -1.672 -3.678  0.335  0.098
pooled          up   -0.796 -2.802  1.209  0.420
cut 2 899 19 83.0
                          b     lo     hi      p
response        term                            
candidate_rate  up   -2.118 -5.108  0.872  0.154
reference_rate  up   -0.464 -3.605  2.677  0.760
rate_difference up   -1.653 -4.282  0.975  0.203
pooled          up   -0.943 -3.854  1.968  0.505
                          b     lo     hi      p
response        term                            
candidate_rate  rise -1.897 -6.488  2.694  0.405
                down  0.957 -0.205  2.119  0.103
reference_rate  rise  0.646 -2.793  4.085  0.704
                down  0.231 -0.582  1.044  0.566
rate_difference rise -2.543 -7.333  2.248  0.287
                down  0.726 -0.363  1.815  0.184
pooled          rise -0.697 -3.948  2.555  0.665
                down  0.483 -0.344  1.310  0.242
omit block response         term
candidate_rate   up     -1.669490
reference_rate   up     -0.364235
rate_difference  up     -1.798430
pooled           up     -0.857072
dtype: float64 response         term
candidate_rate   up     -0.867712
reference_rate   up      0.311938
rate_difference  up     -0.636770
pooled           up     -0.134645
dtype: float64
wet O [351, 182, -1.4251, -2.0656, -0.7846]
wet L [362, 188, -1.491, -4.114, 1.132]
wet T [76, 57, 0.1901, -2.0931, 2.4734]
wet Y [294, 159, -0.0362, -0.4981, 0.4256]
wet same O [76, 57, -0.6355, -1.3963, 0.1254]
wet same L [76, 57, -3.6305, -11.507, 4.246]
wet same T [76, 57, 0.1901, -2.0931, 2.4734]
wet same Y [76, 57, -0.2371, -0.4896, 0.0155]
all O [1876, 809, -0.4857, -0.6783, -0.2932]
all L [1903, 817, -0.5262, -1.228, 0.1756]
all T [217, 168, 0.148, -0.4516, 0.7476]
all Y [1157, 607, 0.0513, -0.0824, 0.1851]
all same O [217, 168, -0.5248, -0.7753, -0.2743]
all same L [217, 168, 0.0985, -2.0142, 2.2112]
all same T [217, 168, 0.148, -0.4516, 0.7476]
all same Y [217, 168, -0.0174, -0.1023, 0.0675]
```
