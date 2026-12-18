# 湿潤性8.5超〜9の18候補を同じ指標値の参照種と比較

2026-12-18　探索解析。対象は[帯域探索](moisture_band_scan_20261218.md)の18種。元の49層で比較相手を持つ158候補と1,419参照種から、指標8.6、8.7、8.8、9.0の候補7、1、5、5種と参照7、3、7、15種を抽出した。8.9の参照1種には相手がいない。参照群にも減少種が入り得る。

**解釈**　内陸湿地の同じ地点で、減少候補に昆虫媒を含む植物が多い。ただし昆虫媒への依存度、増光への曝露、管理の独立した効果は推定できない。特に同じ湿潤性で両群のそろう地点には増光地点がない。対象種を選んだデータとの重複があり、記録率低下の独立再現には当たらない。

## 種単位の比較

[送粉形質](../wet_reproduction/species.csv)、[適地](../seven_moth/habitat_optima.csv.gz)、[内陸湿地](../wet_annual/README.md)、[水面距離](../wet_shore/README.md)を種・地点IDで接続した。値のある種について指標値が一致する層だけを使い、参照平均を各層の候補種数で加重した。欠測・適用外はゼロにしない。種ラベルを層内で49,999回置換した両側名目p。下記の検定は帯域・項目・距離の事後選択を補正していない。

|項目|候補/参照種数|候補|標準化参照|p|
|---|---:|---:|---:|---:|
|昆虫媒を含む|14/19|64.3%|42.0%|.204|
|昆虫媒のみ記載|14/19|28.6%|18.0%|.561|
|昆虫媒かつ自家不和合の他殖|14/18|7.1%|3.6%|.816|
|湿性草地が適地に含まれる（6D/E/F、10I）|15/18|13.3%|32.9%|.322|
|攪乱された湿潤土壌が適地（6G）|15/18|0%|5.6%|1|
|記録地点のうち水面500 m以内|10/16|65.4%|65.5%|.991|
|同250 m以内|10/16|27.3%|32.3%|.532|
|500 m以内かつ増光|10/16|5.0%|1.25%|.225|
|夜間光傾き（DN/10年）|10/16|−3.21|−3.62|.412|
|水検出頻度の変化絶対値（ポイント/10年）|10/16|0.674|0.608|.617|
|NDVIの変化絶対値（/10年）|10/16|0.0312|0.0305|.634|

夜間送粉排除実験の値は両群0件。花粉制限値は各2種で指標値が重ならない。昆虫媒記載は自殖・風媒の併用を含み、結実への寄与を表さない。シダ2種を除き欠測を候補で非昆虫媒、参照で昆虫媒と仮定すると52.9%対61.3%に反転する。主要調査5度区画・地点数階級・島割合階級も一致するのは5対6種、送粉既知は3対4種のみ。

## 同じ地点の中で比べた結果

1999–2023年の内陸湿地17地点中15地点に10候補と17参照が一度以上記録された（132種地点）。同年・同時開花を要求していない。昆虫媒既知で比較可能な10地点19地点×指標層を使い、各層の候補割合−参照割合を地点内で等加重し、地点も等加重した。種の出現地点を固定し、同じ指標値内で形質を種単位で全置換した。同じ種は全地点で同じ値を取る。系統や調査努力に関する交換可能性は保証されない。

- 10候補対10参照で昆虫媒を含む割合差は+56.7ポイント（8,400通り、両側p=.0217）。昆虫媒だけが記載された場合は+20.0（p=.521）、昆虫媒かつ自家不和合は−2.5（p=.938）。3指標だけでHolm補正しても最小p=.065。
- 草刈り検出地点を除くと+54.6、Carex・Isolepis・Eriophorumを除くと+68.5。8.8を外すと+46.3（p=.167）。内陸湿地で8.8は既知の候補4/4、参照0/4が昆虫媒を含み、9.0では0/2対4/6と逆転する。
- 1999年の水検出率50%以上の画素まで500 m以内6地点で+86.1、遠方4地点で+12.5。差の差+73.6は指標だけで置換するとp=.005だが、**指標×候補区分ごとの昆虫媒種数も固定**し、条件付き期待値+35.4からのずれを検定すると8通りしかなくp=.50。水辺特有の偏りを確定できない。
- 唯一の増光地点（水面約115 m）に該当する2種は風媒の Calamagrostis canescens（9.0）とシダの Osmunda regalis（8.6）。同じ指標の対を作れない。衛星光は個体の受光量ではない。
- 2017–2023年の草刈り判定119地点年中112は非草本域扱い。残る1地点に候補3・参照5種が記録され、刈取り検出4年、検出なし3年。検出年に刈取り後の同年調査は0。排水・放牧・刈取りを分離できず、草地適性、水文・植生変化を管理の実測とは扱わない。

次の識別に必要なのは、増光・非増光の両方で同じ湿潤性の種が共存する地点別の種別調査履歴、開花期照度、刈取り・水位操作の時期、送粉排除区と開放区の結実比較。既存の広い湿潤群の集計記録率をこの18種の応答に代用しなかった。

## 再計算

以下をこの文書と同じディレクトリにPythonファイルとして保存して実行する。末尾に18種の個別表を含む。nは内陸湿地の記録地点数、nearはそのうち500 m以内の割合、litは500 m以内かつ増光の割合。NaNは資料不足または適用外。conditional centered行が群内置換の中心化済み検定であり、直後の行の末尾は未中心化の参考値。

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
d=f.query('8.5<indicator<=9').merge(pd.read_csv(base/'wet_reproduction/species.csv'),on=['sp','candidate','indicator','species'],validate='1:1',how='left')
d=d[d.indicator.isin(d.loc[d.candidate,'indicator'])].copy()
assert len(d)==50 and d.candidate.sum()==18
annual=base/'wet_annual'
r=pd.read_csv(annual/'roster.csv.gz').merge(pd.read_csv(annual/'site_trends.csv'),on='unit_id',validate='m:1').merge(pd.read_csv(base/'wet_shore/distance.csv'),on='unit_id',validate='m:1')
assert r.unit_id.nunique()==17 and r.status.eq('ok').all() and not r.duplicated(['sp','unit_id']).any()
r=r.merge(d[['sp','candidate','indicator','species']],on=['sp','candidate'])
r['near']=r.distance_m.le(500)
r['near250']=r.distance_m.le(250)
r['lit']=r.near & r.light.gt(0)
r['litSurvey']=r.near & r.survey_light.gt(0)
print('sites, records',r.unit_id.nunique(),len(r))
print(r[r.lit|r.litSurvey][['species','indicator','candidate','distance_m','light']].to_string(index=False))
m=pd.read_csv(annual/'mowing.csv')
m=m[m.unit_id.isin(pd.read_csv(annual/'site_trends.csv').unit_id)]
print(m.cut1.value_counts().to_dict(),m[m.cut1!=65533].unit_id.nunique())
print('cut coverage',r[r.unit_id.isin(m[m.cut1!=65533].unit_id)].groupby('candidate').size().to_dict())
metrics=['near','near250','lit','litSurvey','light','light_initial','abs_water_freq','abs_ndvi']
s=r.groupby('sp')[metrics].mean()
s['n']=r.groupby('sp').size()
d=d.join(s,on='sp')
p=d['Pollination syndrome']
d['insect']=p.str.contains('insect',na=False).astype(float).where(p.notna())
d['only']=p.eq('insect-pollination').astype(float).where(p.notna())
d['SI']=(d.insect.eq(1)&d['Generative reproduction type'].eq('allogamy self-incompatibility')).astype(float).where(p.notna() & d['Generative reproduction type'].notna())
h=pd.read_csv(base/'seven_moth/habitat_optima.csv.gz').dropna(subset=['optimum'])
for name,codes in [('meadow',['6D','6E','6F','10I']),('disturbed',['6G'])]:
    d[name]=d.sp.map(h.optimum.str.split().str[0].isin(codes).groupby(h.sp).max().astype(float))
def compare(var,keys=['indicator'],data=d):
    rng=np.random.default_rng(20261218)
    sims=np.zeros(49999)
    nc=nr=tc=tr=0
    for _,z in data.dropna(subset=[var]).groupby(keys):
        x=z[var].to_numpy(float)
        b=z.candidate.to_numpy()
        n=b.sum()
        if not 0<n<len(x):continue
        nc+=n
        nr+=len(x)-n
        tc+=x[b].sum()
        tr+=n*x[~b].mean()
        pick=np.argpartition(rng.random((len(sims),len(x))),n,axis=1)[:,:n]
        score=x[pick].sum(axis=1)
        sims+=score-n*(x.sum()-score)/(len(x)-n)
    if not nc: return '-'
    prob=(1+(abs(sims)>=abs(tc-tr)-1e-9).sum())/50000
    return f'{nc}/{nr} {tc/nc:.5f} {tr/nc:.5f} {prob:.4f}'
d['all']=1
for v in ['all','insect','only','SI','pollen_limitation','night_exclusion_loss','meadow','disturbed']+metrics:
    print(v,compare(v),compare(v,['indicator','stratum']))
print('controls')
for k in ['near','meadow','insect']:
    print(k,compare('insect' if k!='insect' else 'near',['indicator',k],d.assign(near=d.near.gt(0).where(d.near.notna()))))
print('same site and score')
t=r.groupby(['unit_id','indicator']).candidate
u=r[t.transform('min')!=t.transform('max')]
print(u.unit_id.nunique(),u.groupby('candidate').sp.nunique().to_dict(),u.lit.sum())
print('joint')
print(compare('insect',data=d.dropna(subset=['near','meadow'])))
print(d.groupby('candidate')[['insect','only','SI','night_exclusion_loss','pollen_limitation','n']].agg(['sum','count']).to_string())
print(d[d.candidate].sort_values('indicator')[['species','indicator','insect','only','meadow','disturbed','n','near','lit']].round(3).to_string(index=False))
from itertools import combinations
def site_test(k,exclude=(),omit=(),cut=None,common=False,conditional=False):
    z=d.loc[d.n.notna()&d[k].notna()&~d.species.str.split().str[0].isin(omit)].set_index('sp')
    rr=r[r.sp.isin(z.index)&~r.unit_id.isin(exclude)]
    groups=[]
    for (site,score),q in rr.groupby(['unit_id','indicator']):
        if q.candidate.nunique()==2:
            groups.append(q.assign(w=np.where(q.candidate,1/q.candidate.sum(),-1/(~q.candidate).sum())))
    if not groups:return
    v=pd.concat(groups)
    if cut is not None:
        side=v.distance_m.le(cut)
        if common:
            v=v[v.groupby("indicator").distance_m.transform(lambda x:x.le(cut).nunique())==2].copy()
            side=v.distance_m.le(cut)
        if side.nunique()!=2:return
        print("interaction",cut,common,sorted(v.indicator.unique()))
        v.w*=np.where(side,1,-1)*v.unit_id.nunique()/v.groupby(side).unit_id.transform("nunique")
    v.w/=v.groupby('unit_id').indicator.transform('nunique')*v.unit_id.nunique()
    w=v.groupby('sp').w.sum()
    z=z.loc[w.index].copy()
    obs=w@z[k]
    sim=np.zeros(1)
    for _,q in z.groupby(["indicator","candidate"] if conditional else ["indicator"]):
        weights=w.loc[q.index].values
        null=[sum(t) for t in combinations(weights,int(q[k].sum()))]
        sim=np.add.outer(sim,null).ravel()
    if conditional: print("conditional centered",round(sim.mean(),5),round((abs(sim-sim.mean())>=abs(obs-sim.mean())-1e-10).mean(),5))
    print(k,exclude,omit,v.unit_id.nunique(),len(groups),z.candidate.sum(),(~z.candidate).sum(),round(obs,4),len(sim),round((abs(sim)>=abs(obs)-1e-10).mean(),5))
for k in ['insect','only','SI']:
    print('inland',k,compare(k,data=d[d.n.notna()]))
    site_test(k)
site_test('insect',[12039])
site_test('insect',omit=['Carex','Isolepis','Eriophorum'])
for score in sorted(d.indicator.unique()):
    print('omit',score,compare('insect',data=d[d.n.notna()&d.indicator.ne(score)]))
print(d[d.n.notna()].groupby(['indicator','candidate']).insect.agg(['sum','count']))
print('inland strict',compare('insect',['indicator','stratum'],d[d.n.notna()]))
print('inland meadow',compare('insect',['indicator','meadow'],d[d.n.notna()]))
print('all missing adverse',compare('insect',data=d[~d.species.isin(['Dryopteris cristata','Osmunda regalis'])].assign(insect=d.insect.fillna((~d.candidate).astype(float)))))
for score in [8.6,8.8,9.0]:
    print('exclude score',score)
    save=r
    r=r[r.indicator.ne(score)]
    site_test('insect')
    r=save
for near in [True,False]:
    print('near500',near)
    site_test('insect',sorted(r.loc[r.near.ne(near),'unit_id'].unique().tolist()))
for cut in [250,500,750]:
    site_test('insect',cut=cut)
    site_test('insect',cut=cut,common=True)
site_test('only',cut=500)
site_test('insect',cut=500,exclude=[12039])
for k in ['insect','only']:
    site_test(k,cut=500,conditional=True)
```

```text
sites, records 15 132
                species  indicator  candidate  distance_m    light
        Osmunda regalis        8.6      False  114.861158 7.553846
Calamagrostis canescens        9.0       True  114.861158 7.553846
{65533: 112, 0: 3, 217: 2, 236: 1, 249: 1} 1
cut coverage {False: 5, True: 3}
all 18/32 1.00000 1.00000 1.0000 5/6 1.00000 1.00000 1.0000
insect 14/19 0.64286 0.42007 0.2041 3/4 0.66667 0.33333 1.0000
only 14/19 0.28571 0.18027 0.5607 3/4 0.33333 0.16667 0.8332
SI 14/18 0.07143 0.03571 0.8162 3/4 0.00000 0.00000 1.0000
pollen_limitation - -
night_exclusion_loss - -
meadow 15/18 0.13333 0.32857 0.3224 3/3 0.00000 0.66667 0.4995
disturbed 15/18 0.00000 0.05556 1.0000 3/3 0.00000 0.00000 1.0000
near 10/16 0.65365 0.65490 0.9910 3/3 0.46032 0.54293 1.0000
near250 10/16 0.27286 0.32348 0.5323 3/3 0.25397 0.28535 1.0000
lit 10/16 0.05000 0.01250 0.2252 3/3 0.00000 0.00000 1.0000
litSurvey 10/16 0.05000 0.01250 0.2252 3/3 0.00000 0.00000 1.0000
light 10/16 -3.21040 -3.62218 0.4119 3/3 -4.00667 -4.30592 0.7501
light_initial 10/16 24.42762 24.61174 0.9779 3/3 15.69947 18.31818 1.0000
abs_water_freq 10/16 0.67406 0.60789 0.6170 3/3 0.59136 0.61826 1.0000
abs_ndvi 10/16 0.03124 0.03045 0.6342 3/3 0.03009 0.03190 1.0000
controls
near 9/12 0.88889 0.29630 0.0086
meadow 13/15 0.61538 0.42308 0.2497
insect 6/3 0.83333 1.00000 1.0000
same site and score
10 {False: 14, True: 10} 0
joint
10/11 0.80000 0.13333 0.0128
          insect       only         SI       night_exclusion_loss       pollen_limitation           n      
             sum count  sum count  sum count                  sum count               sum count   sum count
candidate                                                                                                  
False        7.0    19  3.0    19  1.0    18                  0.0     0          0.147590     2  75.0    17
True         9.0    14  4.0    14  1.0    14                  0.0     0         -0.295641     2  57.0    10
                species  indicator  insect  only  meadow  disturbed   n  near  lit
      Solanum dulcamara        8.6     1.0   1.0     0.0        0.0 9.0 0.667  0.0
          Bidens cernua        8.6     1.0   0.0     0.0        0.0 7.0 0.714  0.0
      Rorippa palustris        8.6     1.0   0.0     0.0        0.0 3.0 0.667  0.0
         Viola epipsila        8.6     1.0   0.0     NaN        NaN NaN   NaN  NaN
  Vaccinium microcarpum        8.6     NaN   NaN     0.0        0.0 NaN   NaN  NaN
      Lythrum salicaria        8.6     1.0   0.0     1.0        0.0 9.0 0.667  0.0
    Dryopteris cristata        8.6     NaN   NaN     0.0        0.0 NaN   NaN  NaN
           Carex dioica        8.7     0.0   0.0     0.0        0.0 NaN   NaN  NaN
        Mentha aquatica        8.8     1.0   1.0     0.0        0.0 9.0 0.556  0.0
       Carex davalliana        8.8     0.0   0.0     1.0        0.0 NaN   NaN  NaN
  Ranunculus sceleratus        8.8     1.0   1.0     0.0        0.0 5.0 0.800  0.0
    Vaccinium oxycoccos        8.8     1.0   0.0     0.0        0.0 3.0 0.667  0.0
   Thysselinum palustre        8.8     1.0   1.0     0.0        0.0 5.0 0.800  0.0
         Juncus stygius        9.0     NaN   NaN     NaN        NaN NaN   NaN  NaN
Calamagrostis canescens        9.0     0.0   0.0     0.0        0.0 2.0 1.000  0.5
   Eriophorum vaginatum        9.0     0.0   0.0     0.0        0.0 5.0 0.000  0.0
       Elatine triandra        9.0     0.0   0.0     0.0        0.0 NaN   NaN  NaN
           Carex livida        9.0     NaN   NaN     NaN        NaN NaN   NaN  NaN
inland insect 10/12 0.80000 0.33333 0.0286
insect () () 10 19 10 10 0.5667 8400 0.02167
inland only 10/12 0.40000 0.26667 0.6619
only () () 10 19 10 10 0.2 12600 0.52087
inland SI 10/11 0.10000 0.04000 0.8577
SI () () 10 19 10 10 -0.025 48 0.9375
insect [12039] () 9 17 10 10 0.5463 8400 0.02345
insect () ['Carex', 'Isolepis', 'Eriophorum'] 9 13 9 7 0.6852 300 0.03333
omit 8.6 6/10 0.66667 0.22222 0.1269
omit 8.7 10/12 0.80000 0.33333 0.0286
omit 8.8 6/8 0.66667 0.55556 0.8601
omit 9.0 8/6 1.00000 0.25000 0.0048
                     sum  count
indicator candidate            
8.6       False      1.0      2
          True       4.0      4
8.7       False      0.0      1
8.8       False      0.0      4
          True       4.0      4
9.0       False      4.0      6
          True       0.0      2
inland strict 2/2 1.00000 0.50000 1.0000
inland meadow 7/10 0.71429 0.17143 0.0656
all missing adverse 17/31 0.52941 0.61345 0.5381
exclude score 8.6
insect () () 9 10 6 8 0.6806 1400 0.07143
exclude score 8.8
insect () () 10 11 6 6 0.4625 120 0.16667
exclude score 9.0
insect () () 9 17 8 6 0.8056 420 0.00238
near500 True
insect [2191, 4297, 6519, 8642, 9984, 10340, 10607, 12039] () 6 13 9 10 0.8611 4200 0.00238
near500 False
insect [1864, 4685, 7816, 9819, 9986, 10915, 13357] () 4 6 8 7 0.125 420 0.75
interaction 250 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect () () 10 19 10 10 0.5 8400 0.00393
interaction 250 True [np.float64(8.6), np.float64(8.8)]
insect () () 9 19 8 6 0.1667 420 0.23095
interaction 500 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect () () 10 19 10 10 0.7361 8400 0.005
interaction 500 True [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect () () 10 19 10 10 0.7361 8400 0.005
interaction 750 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect () () 10 19 10 10 0.8646 8400 0.01143
interaction 750 True [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect () () 10 19 10 10 0.8646 8400 0.01143
interaction 500 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
only () () 10 19 10 10 0.6632 12600 0.02714
interaction 500 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
insect [12039] () 9 17 10 10 0.9444 8400 0.00357
interaction 500 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
conditional centered 0.35417 0.5
insect () () 10 19 10 10 0.7361 8 0.375
interaction 500 False [np.float64(8.6), np.float64(8.8), np.float64(9.0)]
conditional centered 0.27083 0.4375
only () () 10 19 10 10 0.6632 192 0.25
```
