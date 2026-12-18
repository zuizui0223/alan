# 湿潤植物の昆虫媒群と風媒2科で増光に伴う記録率低下を別々に検証

2026-12-18。増光した地点ではどちらの群でも記録率が低下した種が多い。一方、増光が強いほど記録率が低下するという群レベルの傾向は、どちらにも明瞭に認められない。光への因果的な感受性や共通の減少機構は特定できない。

## 対象と結果

[送粉形質台帳](species.csv)の湿潤性>7の363種を出発点とし、減少候補で条件づけず、昆虫媒の記載があり風媒の記載がない123種（84属）、風媒の記載があり昆虫媒の記載がないカヤツリグサ科34種・イネ科10種（合計18属）を別々に評価。自殖等の併記は許容。両媒を併記した17種は除外。2群は種の重複がないが調査地点と年を共有し得る。1992–2024年の既存の種別推定を再集計した。異なる解析で対象種数が変わる。

|比較|昆虫媒 負の種数／有効種数、中央値|風媒2科 同左|
|---|---:|---:|
|O 増光地点の平均記録率変化（ポイント/10年）|86/119、−3.88|29/44、−4.68|
|L 気候・市街化等を含むRFの局所応答|56/123、+0.019|22/44、−0.021|
|T 同月の長期傾き、100 km区画内比較|18/37、+0.13|3/12、+4.63|
|Y 同じ地点の明るい年と暗い年|56/104、−0.11|15/40、+0.58|

- Oは増光地点のみの値で、暗化地点との差を含まない。昆虫媒4種は欠測。カヤツリグサ科20/34、イネ科9/10が負。
- Lは各種のランダムフォレストで、初期光・気温・降水・市街化・調査努力・季節等を入力し、空間検証時に光変化の訓練分位区間内の局所的な予測勾配を平均したもの。L、Tの単位は増光速度が10 DN/10年大きい場合の記録率傾きの差（ポイント/10年）。Lは全光変化範囲の勾配を換算した量で、増光域だけの傾きではない。極端値があり種等重みの中央値を使用。L=0は5種と2種。負対正の両側符号検定はゼロを除きp=.645、.878。属を単位とした19,999回の復元抽出による中央値の95%範囲は−0.185～+0.443と−0.468～+0.781。カヤツリグサ科17/34、イネ科5/10で負。30地点以上に限定しても中央値+0.182、−0.043。
- Tは同じ暦月に5年以上、20年以上の期間を覆う調査から計算。初期光と記録種数の変化を調整し、比較可能な区画が10以上の種を使用。風媒群で正方向に偏るが12種中、個々の95%区間が0を除く種は0。両群とも既存の全種BH補正後q<.05は0種。
- Yは20年以上を覆う地点で地点・年の固定効果、記録種数、調査月構成を調整した10 DNあたりの記録率差（ポイント）。年変動を含む。全種BH補正後q<.05は風媒のPoa pratensisのみ（−2.94、q=.027）。この種のLとTはいずれも正。
- L・T・Yが全て負は昆虫媒8/37、風媒2/12。既存データを共有するので独立した3回の再現とは数えない。属再抽出は種別推定の不確実性や座標の共有を反映しない。符号検定は種の独立を仮定した参考値。地点×種の元データを再推定した解析ではなく、増光地点だけの用量反応や2群に共通する地点だけでの各群の傾きは未推定。

## 再現方法

下記Pythonを空の作業ディレクトリに保存し、以下の入力をスクリプトからの相対位置に置く。出力は末尾。genus、regionは1属・主要調査5度区画を1つずつ除いた中央値の範囲。skillは予測改善が正、exactは送粉の単独記載、bothは3手法完備。各感度分析の順はO、L、T、Y。JはOとLの双方が負。

- [all_species.csv.gz](https://github.com/zuizui0223/alan/blob/b780370/results/all_species_forest/all_species.csv.gz) と [RF定義](https://github.com/zuizui0223/alan/blob/b780370/scripts/analysis/alan_all_species_forest.py)
- [long.csv.gz](https://github.com/zuizui0223/alan/blob/b780370/results/global_gbif_annual/long_term_screen.csv.gz)（保存時に改名）と [長期比較](https://github.com/zuizui0223/alan/blob/b780370/scripts/analysis/alan_annual_trajectories.py)
- [year.csv.gz](https://github.com/zuizui0223/alan/blob/b780370/results/global_gbif_annual/year_span20.csv.gz)（保存時に改名）と [年別比較](https://github.com/zuizui0223/alan/blob/b780370/scripts/analysis/alan_annual_species.py)
- [wet_reproduction/species.csv](species.csv) と [decline_traits/moisture_evidence.csv.gz](../decline_traits/moisture_evidence.csv.gz)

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
rng=np.random.default_rng(20261218)
def boot(s,col):
    order=s.sort_values(col)
    g,groups=pd.factorize(order.genus)
    n=len(groups)
    w=rng.multinomial(n,np.full(n,1/n),size=19999)[:,g].cumsum(axis=1)
    y=order[col].to_numpy()
    k=w[:,[-1]]
    vals=(y[(2*w>=k).argmax(axis=1)]+y[(2*w>k).argmax(axis=1)])/2
    return np.quantile(vals,[.025,.975])
for label,ix in [('insect',I),('wind',W),('sedge',W&cy),('grass',W&po)]:
    x=d[ix]
    print(label,len(x),x.genus.nunique(),x.candidate.sum(),int(x.J.sum()))
    for col in ['O','L','T','Y']:
        s=x.dropna(subset=[col])
        v=s[col]
        if not len(s):continue
        neg=(v<0).sum()
        pval=binomtest(neg,(v!=0).sum()).pvalue
        print(col,len(s),s.genus.nunique(),neg,(v==0).sum(),round(v.median(),4),boot(s,col).round(4),round(pval,6))
        if col in ['T','Y']:
            print('BH hits',s.loc[s[col+'q']<.05,['species',col]].values.tolist())
        if label in ['insect','wind']:
            for c in ['genus','region']:
                meds=[s.loc[s[c]!=j,col].median() for j in s[c].dropna().unique()]
                print(c,np.round([min(meds),max(meds)],4))
    for tag,subset in [('sites30',x[x.sites>=30]),('skill',x[x.skill>0]),('exact',x[x['Pollination syndrome'].isin(['insect-pollination','wind-pollination'])]),('both',x.dropna(subset=['L','T','Y']))]:
        print(tag,len(subset),subset[['O','L','T','Y']].median().round(4).tolist())
    print('joint T L Y negative',int((x[['T','L','Y']]<0).all(axis=1).sum()))
for label,ix in [('insect',I),('wind',W)]:
    s=d[ix]
    for k in ['T','Y']:
        print(label,k,'individual CIs negative/positive',int((s[k+'hi']<0).sum()),int((s[k+'lo']>0).sum()))
    print(s.loc[(s[['L','T','Y']]<0).all(axis=1)|s.Yq.lt(.05),['species','indicator','O','L','T','Tlo','Thi','Y','Ylo','Yhi','Yq']].round(5).to_string(index=False))
```

```text
insect 123 84 22 47
O 119 83 86 0 -3.8757 [-4.7595 -2.6102] 1e-06
genus [-3.9265 -3.684 ]
region [-4.7383 -3.361 ]
L 123 84 56 5 0.019 [-0.1853  0.4432] 0.645497
genus [0.    0.055]
region [0.     0.2033]
T 37 33 18 0 0.1321 [-4.8963  4.1888] 1.0
BH hits []
genus [-0.4004  0.2154]
region [-4.6102  4.1177]
Y 104 72 56 0 -0.1065 [-0.4302  0.3472] 0.492645
BH hits []
genus [-0.1291 -0.0262]
region [-0.2175  0.0564]
sites30 97 [-4.0175, 0.1823, 0.1321, -0.1249]
skill 83 [-4.0175, 0.0, 0.1737, -0.1208]
exact 52 [-1.9013, 0.4028, 3.7829, -0.2946]
both 37 [-4.6536, 0.4278, 0.1321, -0.3648]
joint T L Y negative 8
wind 44 18 8 17
O 44 18 29 0 -4.6841 [-7.0523 -1.3843] 0.048767
genus [-4.7886 -4.5325]
region [-5.2383 -3.9652]
L 44 18 22 2 -0.0213 [-0.4676  0.7808] 0.877614
genus [-0.0788  0.1117]
region [-0.2152  0.    ]
T 12 8 3 0 4.6313 [2.2045 9.2687] 0.145996
BH hits []
genus [4.5374 4.7252]
region [4.5374 7.8834]
Y 40 17 15 0 0.5844 [-0.2112  0.9864] 0.15386
BH hits [['Poa pratensis', -2.9444241506774462]]
genus [0.4419 0.6287]
region [0.1016 0.7612]
sites30 37 [-4.7886, -0.0426, 4.6313, 0.5424]
skill 30 [-5.2666, -0.3377, 6.3043, 0.4419]
exact 36 [-4.5325, 0.0089, 4.7252, 0.7612]
both 12 [-4.1205, 0.0648, 4.6313, 0.5342]
joint T L Y negative 2
sedge 34 10 6 12
O 34 10 20 0 -4.5325 [-7.0523  2.6682] 0.391528
L 34 10 17 2 -0.0213 [-0.6639  2.8379] 0.86005
T 7 4 2 0 7.8834 [ 4.5374 13.9999] 0.453125
BH hits []
Y 30 9 10 0 0.6759 [0.1361 1.3976] 0.098737
BH hits []
sites30 27 [-1.3843, -0.0426, 7.8834, 0.631]
skill 22 [-5.0411, -0.3377, 11.674, 0.6264]
exact 29 [-4.5796, 0.0179, 6.2104, 0.8017]
both 7 [-0.0771, 0.0179, 7.8834, 0.6264]
joint T L Y negative 1
grass 10 8 2 5
O 10 8 9 0 -5.1262 [-7.9067 -0.6477] 0.021484
L 10 8 5 0 -0.0016 [-1.8218  1.0117] 1.0
T 5 4 1 0 3.7057 [0.7033 4.7252] 0.375
BH hits []
Y 10 8 5 0 0.0042 [-1.4316  1.4621] 1.0
BH hits [['Poa pratensis', -2.9444241506774462]]
sites30 10 [-5.1262, -0.0016, 3.7057, 0.0042]
skill 8 [-6.5412, -0.2912, 3.7057, 0.0042]
exact 7 [-4.2758, -0.4676, 4.7252, 0.5424]
both 5 [-4.7886, 0.1117, 3.7057, 0.0262]
joint T L Y negative 1
insect T individual CIs negative/positive 3 0
insect Y individual CIs negative/positive 4 2
                      species  indicator         O        L         T       Tlo       Thi        Y      Ylo      Yhi      Yq
          Persicaria amphibia       10.6  -5.98646 -1.50073  -4.89630 -13.12576   3.33317 -0.68151 -2.07244  0.70941 0.79187
          Veronica beccabunga        9.8  -3.93662 -1.05009 -16.49170 -31.61294  -1.37045 -0.72883 -2.20941  0.75174 0.79055
        Pedicularis sylvatica        7.6 -10.28189 -2.12248 -35.29950 -49.79840 -20.80060 -0.51496 -4.93239  3.90248 0.96009
Chrysosplenium oppositifolium        9.3  -4.65363 -1.26637 -11.25099 -26.99373   4.49175 -0.28000 -1.79253  1.23253 0.93297
             Caltha palustris        9.0  -8.64267 -0.42459  -9.48476 -27.43645   8.46693 -2.09478 -3.77745 -0.41212 0.34472
        Ranunculus sceleratus        8.8  -6.03658 -0.27741  -8.46463 -24.73467   7.80541 -1.48457 -3.53949  0.57034 0.67200
     Scutellaria galericulata        9.0  -4.71573 -0.37876  -5.04994 -18.39450   8.29463 -1.09478 -3.41156  1.22199 0.79931
                 Ribes nigrum        8.5  -5.69177 -2.53483 -20.27465 -47.20632   6.65702 -2.28314 -4.45236 -0.11392 0.42157
wind T individual CIs negative/positive 0 0
wind Y individual CIs negative/positive 2 1
        species  indicator        O        L         T        Tlo      Thi        Y      Ylo      Yhi      Yq
Carex pulicaris        8.5 -0.07708 -3.31229 -32.61490 -155.49709 90.26729 -3.03738 -7.21100  1.13623 0.66970
Glyceria maxima        9.8 -7.61856 -0.46761  -2.98339  -27.00017 21.03339 -1.19807 -4.35346  1.95731 0.85237
  Poa pratensis        8.5 -4.78859  0.36488   3.70567   -7.67601 15.08735 -2.94442 -4.35869 -1.53016 0.02698
```
