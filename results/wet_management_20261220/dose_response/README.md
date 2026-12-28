# 季節水面の乾燥化の量と根茎性植物の増光応答

2026-12-28。前回の湿地分断・季節水面消失の有無による比較を、衛星で検出した水面の変化量と夜間光変化量で拡張した。両国の匿名地点表が保存されていたため、新規の地点座標照合は不要。前回の放牧・湿地植生・分断の地点別中間表は今回の作業環境に復元できていない。ここでの結果は水面・気候・建物・調査努力等を調整した探索的な感度分析であり、前回の全調整モデルの連続値版ではない。

## 結果

初期の季節水面のうち水検出率が20ポイント以上低下した面積（乾燥化）について、英国の推定値は負、ベルギー北部は正方向だった。全有効地点で英国623地点（乾燥化×増光48地点）、ベルギー北部923地点（89地点）、29共通種。係数は伸長距離の対数1 SD、光の傾き10 DN/10年、面積変換 log(1+10×ha) 1単位に対する記録率傾向の交互作用（ポイント/10年）。二値光は増光−暗化の差。乾燥化は水検出率の低下で、土壌水分の直接測定ではない。

| 面積と光の組合せ | 英国 | ベルギー北部 | 国差 [95%区間] | 未補正p（国差） |
|---|---:|---:|---:|---:|
| 乾燥化 × 増光/暗化 | −10.08 | +1.22 | −11.30 [−21.73, −0.87] | .035 |
| 乾燥化 × 連続光変化 | −14.56 | +1.22 | −15.77 [−29.26, −2.29] | .024 |
| 完全消失 × 連続光変化 | −19.18 | −3.75 | −15.44 [−60.11, 29.24] | .474 |
| 乾燥化 × 連続光変化（完全消失を同時調整） | −13.82 | +6.27 | −20.10 [−34.93, −5.27] | .011 |

面積での国差4検定（乾燥化・消失各2光仕様）のHolm補正後、乾燥化×連続光変化はp=.098。初期季節水面のある地点だけに絞り、面積に占める乾燥化割合を10ポイント単位とすると、共通25種、英国149地点、ベルギー北部337地点。連続光の国差は−5.79 [−15.67, 4.10]、p=.229。乾燥化と消失の割合に対する両国平均の4検定のHolm補正はいずれも1.0。乾燥化面積の英国推定値は種除外29通りで−17.04〜−11.92、国差は−18.17〜−11.92。完全消失との相互調整でも29通りの国差はすべて負。伸長距離の原尺度、湿潤性×伸長距離の追加調整でも国差は負方向だが一部の区間はゼロを含む。狭い500 m四方、小規模季節水面、恒常水面の消失の仕様は一部の区画除外で識別不能。

英国で乾燥化量が大きい場所ほど長く伸びる根茎性種の増光応答が負という示唆。ただし両国共通の作用は確定せず、面積と割合は異なる量。国差の面積尺度に依存する可能性、種内の水分・光への実際の曝露、その時系列、管理・植生の変化を残余交絡として扱う。複数仕様の結果を独立した再現と数えない。

## Methods and replay

Input: archived alan_UK_BE_seasonal.zip (extract in working root), continuous/roster.csv (copy to root as roster.csv). Data sources and criteria in archived README and parent [fragmentation](../fragmentation/README.md), [continuous](../continuous/README.md). UK GBIF DOI 10.15468/dl.evzcjb (CC BY-NC 4.0), BE INBO Florabank1. No site rows or coordinates committed. Use the common rhizomatous roster, valid water pixels >=80%, retain species/100 km block/initial DN strata containing both light arms, equalize total weights between arms, reselect species common to both countries for each sample. Center and standardize trait values across the original 29-species roster (log offspring, spread, stature; raw-spread sensitivity). With site and stratum fixed effects, fit trait interactions with light, exposure and their product, with initial water area, permanent water loss (where applicable), and light by these controls; adjust climatic, built, effort and season covariates interacted with moisture indicator and spread. Moisture and pollination mode, stature and offspring count are included in all exposure/light terms. The F_spread sensitivity includes their product as an additional trait. The dry_given_loss / loss_given_dry fits include both exposure amounts and corresponding light/trait terms. Dry and lost pixels can overlap; this is mutual statistical adjustment, not a classification of mutually exclusive pixels. Split habitat and grazing data are unavailable for this run.

Sparse weighted projection removes both fixed effects within blocks, which are disjoint. FWL residual moments per deletion derive from the projected Gram matrix. Values with effectively zero residual exposure information are NA. Delete-100 km-block jackknife estimates variance with t intervals and independent-country Welch approximation; species exclusion refits fixed effects and preserves the original scaling. Holm corrections refer to four related area-gap tests or four fraction-average tests, separately by focal trait; other sensitivity p-values are descriptive and no global adjustment across all specifications is attempted.

Run python dose/fit.py in the working root to regenerate aggregate moments, sample support and species omission moments from the private archived inputs. python dose/replay.py --check recalculates 224 contrasts and species exclusion estimates from aggregates, as tested by GitHub Actions. The Actions check does not retrieve the private archive or redo source-level fitting.
