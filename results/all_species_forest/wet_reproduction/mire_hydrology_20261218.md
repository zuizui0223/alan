# 湿原植物48種と水文変化、湿潤性勾配の検証

2026-12-18。[48種の生育地指標](mire_indicators_20261218.md)と alan_hydrology_20261218.zip の regions.csv・sites.csv を照合した。事後探索。記録率低下を湿地の水源や乾燥化に帰属する根拠は得られなかった。

## 適地の重複

Pladias適地で水源に関係しうる群落を識別。雨水・地下水・河川水の寄与率は測定していない。種ごとの増光地点での平均記録率変化O（ポイント/10年）について、3区分を同時投入し、湿潤性、主要調査5度区画、送粉群、対数地点数、島割合階級を調整。種等重みで属クラスタ近似95%区間を付した。

|適地コード|減少種|O中央値|該当と非該当の調整差|
|---|---:|---:|---:|
|高層湿原 5G|7/8|−9.79|+3.04 [−4.66,+10.75]|
|低層湿原・泥炭草地 5D/E|34/40|−5.30|+7.13 [−3.20,+17.46]|
|河川沿い・沖積地 4D/J/L、6D、11J、12B|12/12|−4.91|−0.61 [−6.53,+5.32]|

河川沿いの12種は全て低層湿原群にも該当し、うち8種の主要区画は3528。減少割合は残りの29/36と比較してFisher両側p=.169。高層湿原も3種が低層湿原群と重なる。適地の非該当を野外での不在と同一視しない。

## 水文変化

1999–2023年のNOAA CPCモデル土壌水分（0.5度格子を5度区画内で面積加重、mm/10年）を照合。主要調査区画と種全体のOの対応であり、その区画だけの応答ではない。8区画中3729を除く7区画46種が対応。区画等重みでSpearmanの全順列検定を行った。夏の水分傾向と湿原種の区画別O中央値はρ=−.321（p=.498）。他の湿潤植物もいる6区画で中央値の差を取るとρ=−.314（p=.564）。春・4–9月と1992–2024年夏でも明瞭な関連なし。空間相関未調整。

内陸17地点で4–9月の開放水面検出月数の変化（有効面積の0.1%以上を水面と判定した月数の傾向）を照合。高層湿原適地種の記録地点14、低層湿原群17、河川群16で、検出月数変化の中央値は順に0、+0.085、+0.149月/10年。各群が同じ唯一の増光地点を共有。名簿に対象48種のうち32種があり、種別の地点年記録率がないため、個別種の減少と局所の冠水変化の回帰には使用していない。

## 湿潤性そのものの追加検証

元の送粉2群で適地とOがある145種に拡張。湿潤性1単位当たりOは−1.38 [−2.46,−0.29]。湿原48種を外しても−1.79、1属ずつ除いて−1.62～−1.05、1地域ずつ除いて−1.56～−1.17。湿潤性9以下では−0.73 [−3.16,+1.70]。土壌反応・養分・日照も含めた109種では−1.23 [−2.50,+0.03]。

湿潤性7超8.5以下、8.5超9以下、9超のO中央値は−2.33、−4.72、−4.85。既探索の8.5で二分すると調整差−3.13、名目p=.0018。ただし8.5での傾き変化はp=.720。地域を1つずつ外し、区画内平均からの偏差を予測した平均絶対誤差は湿潤性なし4.80、連続4.68、二分4.74。区画平均を既知とした相対比較で、未知地域の絶対減少幅の予測ではない。閾値の証拠は弱い。

湿潤性1単位当たりRFの光応答百分位Lは−5.91（p=.012）だが年別応答Yは−0.10（p=.670）、同月長期応答Tは+0.68（p=.790）。名目pは探索全体の補正なし。種別推定誤差や共有地点依存を伝播していない。Oから光固有の効果は判定できない。

## 再現

前回と同じ入力配置。水文集計は必要な列のみコードに収録。比較群は湿原適地を持たない同じ送粉2群の湿潤種。出力中のonlyは3指標の同時該当状態。

```python
from io import StringIO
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
    return pd.DataFrame(dict(n=len(a),g=G,b=b,lo=b-h,hi=b+h,p=2*t.sf(abs(np.divide(b,se,out=np.full_like(b,np.nan),where=se>0)),G-1)),index=names).loc[cols]
groups={'bog':'5G','fen':'5D 5E','river':'4D 4J 4L 6D 11J 12B','spring':'5A 5B 5C','transition':'5F 5H'}
for k,v in groups.items():
    x[k]=x.hab.map(lambda a:int(bool(a & set(v.split()))))
u=x[x.O.notna()].copy()
z=u[u.mires==1].copy()
print(z.groupby(['bog','fen','river','transition']).size())
print(u.groupby(['region','mires']).O.agg(['size','median']).unstack())
for df in [z,u]:
    for k in groups:
        s=df[df[k]==1]
        print(k,len(s),s.O.median(),(s.O<0).sum(),s.region.nunique())
from itertools import permutations
from scipy.stats import rankdata
def test(a,b):
    A=rankdata(a);A-=A.mean()
    B=rankdata(b);B-=B.mean()
    obs=A@B
    null=np.array(list(permutations(A)))@B
    return np.round([len(A),obs/np.linalg.norm(A)/np.linalg.norm(B),np.mean(abs(null)>=abs(obs)-1e-8)],5)
for df in [z,u]:
    for y in ['O','L','Y']:
        print(y,fit(df,['bog','fen','river','F'],y).round(3))
    print('only',df.groupby(['bog','fen','river']).O.agg(['size','median']))
print(z[z.river.eq(1)][['species','wind','region','O','L','Y']].round(2))
reg=pd.read_csv(StringIO('''site_region,summer,spring,growing,full
1525,-5.11468846247621,-19.208910898061475,-10.084320537859606,-15.07922697832216
3429,-16.104804640549858,-5.419036160982106,-12.68857093224149,-9.679244546329125
3525,3.552733788122465,1.042901376576279,3.757629159779628,-2.4256184011861506
3528,-0.8094850980318933,4.46863638070954,0.4918717604417977,11.428123106931167
3529,-6.440633920522868,-1.6908827561596176,-4.946349393404466,1.6942507697937503
3626,-8.625310105544003,-8.659110436073055,-9.8647534883941,-13.936773901954885
3628,-25.44080423208441,-23.797945932241763,-25.66457167405394,-5.6505736692701305
3728,-25.46025273249772,-27.563890427809618,-25.932792780950116,-5.719043915283958
3827,1.8984004094052944,-6.946933922401033,-0.967316612830459,6.460909205962398
3829,-45.37993856576787,-39.53268690842849,-42.03370619553788,-18.619753791685653
4030,-31.11855421799956,-37.92367718036365,-30.89570171649693,-26.13637717649852
4125,-19.528055279071573,-33.11627690241849,-24.193358788123515,-13.915170628755892
''')).set_index('site_region')
med=u.groupby(['region','mires']).O.median().unstack()
reg=reg.join(med)
reg['gap']=reg[1]-reg[0]
for col in [1,'gap']:
    sub=reg.dropna(subset=[col])
    for k in ['summer','spring','growing','full']:
        print(col,k,test(sub[k],sub[col]))
sites=pd.read_csv(StringIO('''unit_id,block,soil,duration,light
1864,-2943,-9.93209979717553,-0.3271643792075614,-5.292307692308044
2191,-1942,5.9648902306189004,0.0,-4.638461538461794
4297,9058,-24.69112924429226,2.003245095156528,-1.7692307692308615
4685,4057,-13.283031522311004,0.3546571039959499,7.55384615384676
6519,-1942,5.9648902306189004,0.0,-5.069230769231004
7776,4057,-21.533573796199445,0.3585945747093017,-4.069230769230917
7816,5056,-35.71656447190615,1.5311990907716502,-3.015384615384858
8642,-1942,5.9648902306189004,0.0,-4.984615384615615
9819,-2943,-9.93209979717553,-0.094286600827352,-4.761538461538736
9984,-2944,1.1528667743385212,0.2131029178894821,-7.869230769231325
9986,-2943,-9.93209979717553,0.2923312590631946,-1.7230769230769067
10340,-2943,-9.93209979717553,1.6446700507614234,-5.015384615384844
10607,-3939,-25.45094346266557,-0.014712499371655,0.0
10915,5056,-27.55447199894879,-0.0638530279710756,-2.3230769230770325
12039,-2944,-9.93209979717553,0.08508332464303,-4.923076923077218
13357,-2943,-9.93209979717553,0.7721940397403821,-3.907692307692452
14012,5057,-35.71656447190615,-1.634464420025551,-5.076923076923245
'''))
roster=pd.read_csv(root/'wet_annual/roster.csv.gz')
r=roster.merge(z[['sp',*groups]],on='sp').merge(sites,on='unit_id')
for k in ['bog','fen','river']:
    g=r[r[k]==1].drop_duplicates('unit_id')
    print(k,'sites',len(g),g.block.nunique(),g.light.gt(0).sum(),g.soil.median(),g.duration.median())
print('group overlap at sites')
print(r.groupby('unit_id')[['bog','fen','river']].sum().join(sites.set_index('unit_id')[['block','soil','duration','light']]).round(2))
from scipy.stats import fisher_exact
print('river',fisher_exact([[12,0],[29,7]]))
print(z[z.bog.eq(1)][['species','region','fen','O']])
cols=['bog','fen','river','F']
for y in ['O','L','Y','T']:
    print(y)
    for name,s in [('all',u),('no mire',u[u.mires==0]),('no Carex',u[u.genus!='Carex']),('sites30',u[u.sites>=30]),('F<=9',u[u.F<=9]),('insect',u[u.wind==0]),('wind',u[u.wind==1])]:
        cc=[k for k in cols if s[k].nunique()>1]
        if s[y].count()>25:print(name,fit(s,cc,y).loc['F'].round(3).tolist())
    if y!='T':
        for c in ['region','genus']:
            bs=[fit(u[u[c]!=v],cols,y).loc['F','b'] for v in u[c].unique()]
            print(c,min(bs),max(bs))
        print('other indicators',fit(u,cols+['REACT','NUTRI','LIGHT'],y).loc['F'].round(3).tolist())
u['band']=pd.cut(u.F,[7,8.5,9,12])
print(u.groupby('band',observed=True)[['O','L','Y']].agg(['size','median']))
u['above']=u.F.gt(8.5).astype(float)
u['excess']=(u.F-8.5).clip(lower=0)
for y in ['O','L']:
    print('step',y,fit(u,cols[:-1]+['above'],y).loc['above'])
    print('hinge',fit(u,cols+['excess'],y).loc['excess'])
    for features in [[],['F'],['above'],['F','excess']]:
        mat=u[cols[:-1]+['wind','size','islands']+features+[y]].copy()
        if y=='L':mat[y]=mat[y].rank(pct=True)*100
        mat=mat-mat.groupby(u.region).transform('mean')
        X=mat.iloc[:,:-1].values
        Y=mat[y].values
        err=[]
        for g in u.region.unique():
            te=u.region.eq(g).values
            err.extend(X[te]@np.linalg.lstsq(X[~te],Y[~te],rcond=None)[0]-Y[te])
        print('within-region prediction',features,np.mean(np.abs(err)),np.sqrt(np.mean(np.square(err))))
print('region input')
print(reg.loc[reg[1].notna(),['summer','spring','growing','full',1,'gap']].round(3))
```

```text
bog  fen  river  transition
0    0    0      1              3
     1    0      0              9
                 1             16
          1      0              6
                 1              6
1    0    0      0              3
                 1              2
     1    0      0              1
                 1              2
dtype: int64
        size           median           
mires      0     1          0          1
region                                  
3429     3.0   8.0   2.760361  -7.754535
3525     3.0   NaN   6.921133        NaN
3528    24.0  16.0  -3.705421  -4.914729
3628    46.0   7.0  -2.579066  -3.965218
3728     5.0   4.0  -7.598994  -3.637444
3729     NaN   2.0        NaN  -9.792249
3827     7.0   3.0   4.248125  -4.579611
3829     NaN   2.0        NaN  17.154558
4030     9.0   6.0 -11.867786 -18.433814
bog 8 -9.792248896015757 7 5
fen 40 -5.295585706114881 34 7
river 12 -4.91472923153189 12 3
spring 9 -8.642669481848255 9 5
transition 29 -7.128942525678942 26 8
bog 8 -9.792248896015757 7 5
fen 57 -3.965217539082135 40 8
river 41 -3.926475720572803 32 4
spring 19 -5.541507214362521 14 6
transition 29 -7.128942525678942 26 8
O         n   g      b     lo      hi      p
bog    48  34  3.043 -4.660  10.747  0.427
fen    48  34  7.128 -3.203  17.460  0.170
river  48  34 -0.607 -6.530   5.316  0.836
F      48  34 -1.065 -3.216   1.087  0.321
L         n   g       b      lo      hi      p
bog    48  34  15.731 -10.296  41.758  0.228
fen    48  34  28.996   4.234  53.758  0.023
river  48  34 -13.742 -36.623   9.139  0.230
F      48  34   4.560  -7.280  16.399  0.439
Y         n   g      b     lo     hi      p
bog    46  34 -0.937 -2.196  0.323  0.140
fen    46  34 -0.596 -2.597  1.405  0.548
river  46  34 -0.491 -2.471  1.490  0.618
F      46  34  0.679 -0.269  1.628  0.154
only                size     median
bog fen river                 
0   0   0         3  -7.128943
    1   0        25  -5.541507
        1        12  -4.914729
1   0   0         5 -17.563461
    1   0         3  -5.521217
O          n   g      b     lo     hi      p
bog    145  93 -2.049 -6.749  2.651  0.389
fen    145  93 -0.658 -3.112  1.795  0.595
river  145  93  1.261 -1.808  4.330  0.416
F      145  93 -1.375 -2.464 -0.287  0.014
L          n   g      b      lo      hi      p
bog    145  93  4.450 -30.212  39.113  0.799
fen    145  93 -0.495 -11.280  10.289  0.928
river  145  93 -5.738 -18.215   6.739  0.363
F      145  93 -5.905 -10.461  -1.349  0.012
Y          n   g      b     lo     hi      p
bog    133  85 -0.594 -2.086  0.899  0.431
fen    133  85  0.388 -0.445  1.222  0.357
river  133  85 -0.292 -1.358  0.773  0.587
F      133  85 -0.099 -0.560  0.362  0.670
only                size     median
bog fen river                 
0   0   0        60  -4.106185
        1        23  -1.738238
    1   0        36  -1.913302
        1        18  -4.388488
1   0   0         5 -17.563461
    1   0         3  -5.521217
                  species  wind  region     O     L     Y
28       Cirsium palustre     0    3528 -3.93  0.75 -0.60
68            Geum rivale     0    3528 -6.52  3.74  0.47
70        Mentha arvensis     0    3528 -7.45  0.21 -2.24
90    Ranunculus flammula     0    3528 -5.07 -1.12  0.97
113      Caltha palustris     0    3528 -8.64 -0.42 -2.09
233  Phragmites australis     1    3628 -3.97 -0.57  1.46
239     Succisa pratensis     0    3528 -3.08 -1.31 -0.73
244       Crepis paludosa     0    3429 -8.38 -1.92 -3.34
264   Filipendula ulmaria     0    3528 -4.76  0.87  0.31
287    Lotus pedunculatus     0    3528 -0.21  0.43  0.90
328       Carex vesicaria     1    3628 -6.77 -0.47 -2.89
337     Lythrum salicaria     0    3628 -1.47 -0.00  0.73
1 summer [ 7.      -0.32143  0.49762]
1 spring [ 7.      -0.42857  0.35357]
1 growing [ 7.      -0.35714  0.44444]
1 full [7.      0.10714 0.83968]
gap summer [ 6.      -0.31429  0.56389]
gap spring [ 6.      -0.2      0.71389]
gap growing [ 6.      -0.14286  0.80278]
gap full [6.      0.31429 0.56389]
bog sites 14 7 1 -11.607565659743267 0.0
fen sites 17 8 1 -9.93209979717553 0.08508332464303
river sites 16 7 1 -9.93209979717553 0.14909312126625607
group overlap at sites
         bog  fen  river  block   soil  duration  light
unit_id                                                
1864       1   18      8  -2943  -9.93     -0.33  -5.29
2191       2    4      1  -1942   5.96      0.00  -4.64
4297       5    6      3   9058 -24.69      2.00  -1.77
4685       4    6      3   4057 -13.28      0.35   7.55
6519       2    4      2  -1942   5.96      0.00  -5.07
7776       3    5      1   4057 -21.53      0.36  -4.07
7816       5   14      5   5056 -35.72      1.53  -3.02
8642       2    2      1  -1942   5.96      0.00  -4.98
9819       1   11      6  -2943  -9.93     -0.09  -4.76
9984       0    8      6  -2944   1.15      0.21  -7.87
9986       1   13      9  -2943  -9.93      0.29  -1.72
10340      0   19      9  -2943  -9.93      1.64  -5.02
10607      2    7      2  -3939 -25.45     -0.01   0.00
10915      5   16      7   5056 -27.55     -0.06  -2.32
12039      0    8      6  -2944  -9.93      0.09  -4.92
13357      2   19      8  -2943  -9.93      0.77  -3.91
14012      1    2      0   5057 -35.72     -1.63  -5.08
river SignificanceResult(statistic=inf, pvalue=np.float64(0.16861540778349077))
                      species  region  fen          O
2    Eriophorum angustifolium    3528    1  -7.721124
31          Rhynchospora alba    3728    1   2.520595
88       Drosera rotundifolia    3429    1  -5.521217
98          Rubus chamaemorus    4030    0 -17.563461
188              Carex limosa    4030    0 -21.340860
223       Andromeda polifolia    3729    0  -9.132190
317   Trichophorum cespitosum    3729    0 -10.452307
362   Rhododendron tomentosum    4030    0 -21.196386
O
all [145.0, 93.0, -1.375, -2.464, -0.287, 0.014]
no mire [97.0, 65.0, -1.788, -2.974, -0.601, 0.004]
no Carex [128.0, 92.0, -1.326, -2.461, -0.192, 0.022]
sites30 [127.0, 85.0, -1.436, -2.472, -0.401, 0.007]
F<=9 [93.0, 69.0, -0.729, -3.16, 1.701, 0.551]
insect [105.0, 77.0, -1.068, -2.232, 0.097, 0.072]
wind [40.0, 16.0, -1.831, -4.202, 0.54, 0.121]
region -1.5642541948910509 -1.174908312503111
genus -1.6179897091208908 -1.0521147495361225
other indicators [109.0, 76.0, -1.233, -2.5, 0.034, 0.056]
L
all [145.0, 93.0, -5.905, -10.461, -1.349, 0.012]
no mire [97.0, 65.0, -6.456, -11.655, -1.258, 0.016]
no Carex [128.0, 92.0, -6.044, -10.965, -1.123, 0.017]
sites30 [127.0, 85.0, -6.432, -11.807, -1.056, 0.02]
F<=9 [93.0, 69.0, -10.378, -22.449, 1.694, 0.091]
insect [105.0, 77.0, -5.768, -10.861, -0.675, 0.027]
wind [40.0, 16.0, -4.339, -20.993, 12.315, 0.587]
region -8.439796520392653 -4.89709595683748
genus -6.665013527981849 -5.066769952146372
other indicators [109.0, 76.0, -5.172, -11.303, 0.959, 0.097]
Y
all [133.0, 85.0, -0.099, -0.56, 0.362, 0.67]
no mire [87.0, 57.0, -0.048, -0.625, 0.528, 0.867]
no Carex [118.0, 84.0, -0.074, -0.563, 0.415, 0.764]
sites30 [124.0, 82.0, -0.196, -0.666, 0.274, 0.408]
F<=9 [82.0, 61.0, -0.396, -1.19, 0.398, 0.323]
insect [95.0, 69.0, -0.164, -0.633, 0.305, 0.489]
wind [38.0, 16.0, 0.843, -0.845, 2.532, 0.304]
region -0.3554513447172584 0.22284407915124727
genus -0.22522004391770684 -0.02427083972281427
other indicators [98.0, 68.0, -0.228, -0.853, 0.396, 0.468]
T
all [49.0, 41.0, 0.682, -4.47, 5.833, 0.79]
no mire [28.0, 25.0, -3.664, -9.506, 2.178, 0.208]
no Carex [45.0, 40.0, -0.117, -5.99, 5.757, 0.968]
sites30 [49.0, 41.0, 0.682, -4.47, 5.833, 0.79]
F<=9 [33.0, 29.0, 0.667, -6.557, 7.89, 0.851]
insect [37.0, 33.0, 0.451, -5.661, 6.563, 0.881]
               O              L              Y          
            size    median size    median size    median
band                                                    
(7.0, 8.5]    62 -2.325543   62  0.558384   62  0.313499
(8.5, 9.0]    31 -4.715728   31 -0.359856   31 -0.017771
(9.0, 12.0]   52 -4.851653   52 -0.048514   52 -0.029433
step O n     145.000000
g      93.000000
b      -3.125056
lo     -5.054965
hi     -1.195147
p       0.001794
Name: above, dtype: float64
hinge n     145.000000
g      93.000000
b      -0.658308
lo     -4.288176
hi      2.971560
p       0.719528
Name: excess, dtype: float64
within-region prediction [] 4.796511571759479 6.8720443681129435
within-region prediction ['F'] 4.684176350372789 6.74285740636678
within-region prediction ['above'] 4.739120642456134 6.736430097431827
within-region prediction ['F', 'excess'] 4.689719868822015 6.754384704392778
step L n     145.000000
g      93.000000
b     -15.295276
lo    -24.948865
hi     -5.641687
p       0.002225
Name: above, dtype: float64
hinge n     145.000000
g      93.000000
b       7.729272
lo    -13.219972
hi     28.678516
p       0.465561
Name: excess, dtype: float64
within-region prediction [] 23.738995723809527 28.230413823926202
within-region prediction ['F'] 23.717883350743318 28.195592872383184
within-region prediction ['above'] 22.86869006602412 27.66226179784409
within-region prediction ['F', 'excess'] 23.77309793184448 28.34973136600056
region input
             summer  spring  growing    full       1     gap
site_region                                                 
3429        -16.105  -5.419  -12.689  -9.679  -7.755 -10.515
3528         -0.809   4.469    0.492  11.428  -4.915  -1.209
3628        -25.441 -23.798  -25.665  -5.651  -3.965  -1.386
3728        -25.460 -27.564  -25.933  -5.719  -3.637   3.962
3827          1.898  -6.947   -0.967   6.461  -4.580  -8.828
3829        -45.380 -39.533  -42.034 -18.620  17.155     NaN
4030        -31.119 -37.924  -30.896 -26.136 -18.434  -6.566
```
