# Wet vegetation area loss versus habitat fragmentation

2026-12-29. Follow-up of full_context (same input archive and anonymous location checkpoint). This is a targeted exploratory secondary analysis, not a new independent cohort.

## 結果
同じ29種・英国520地点・ベルギー北部884地点、15/7空間区画を固定。前回の全調整連続光モデルから、これまで調整変数だった湿地植生消失面積とパッチ分割の形質×光係数を独立に抽出した。乾燥化面積と植生面積の初期値、消失・新生、分割、放牧、その他前回の全共変量を同時に調整。

| 根茎伸長距離×連続光×環境変数 | UK | BE | UK−BE [95% CI] | p |
|---|---:|---:|---:|---:|
| 湿地植生消失面積 | +7.26 | +2.14 | +5.13 [−12.95, 23.21] | .556 |
| 湿地パッチ分割あり | −7.59 | +0.24 | −7.83 [−39.27, 23.61] | .608 |
| 季節水面乾燥化面積 | −13.47 | −0.94 | −12.53 [−65.10, 40.04] | .617 |

分割の国差は対象を初期湿地植生あり、消失ありに絞る場合、分割回数を連続化、広い湿地分類、消失割合を使う場合とも負方向だが全95%区間が0を含む。1種ずつ除く29通りは全て負（−11.96〜−2.83）。湿地植生の単なる面積減少が負の国差を説明するとはいえない。異なる単位の係数をそのまま大きさ比較しないこと。

乾燥化と分割の相乗効果を探索的に検定したところ予想と逆方向：4重交互作用の国差 +47.52 [0.88, 94.16]、未補正p=.046。英国の乾燥化×光×根茎伸長の傾きは分割なし −26.57 [−99.96, 46.82]、分割あり +19.96 [−25.27, 65.19]。分割ありは4重交互作用と3重交互作用の係数和で、同一区画の削除を対応させ信頼区間を推定。ベルギーは −0.61 と −1.60。4重交互作用の国差は感度分析（初期湿地あり/広い湿地区分/分割回数）で正だが全区間0を含む。1種ずつ除く29通りも正（+36.85〜+61.16）。増光×乾燥化×分割の地点数はUK8、BE19のみ。名目p=.046を確証とみなさない。分断が乾燥化による負応答を強める仮説は支持されない。

## Methods
See ../full_context/README.md. Site and species-by-block-by-baseline-light stratum fixed effects; same weights and fixed 29 species standardized log annual rhizome spread. Light continuous per 10 DN/decade; vegetation / drying area log(1+10 * hectares); split binary, count sensitivity log(1+count), fraction sensitivity loss/initial cover *10. All covariate interactions with all five traits and their products with light as in original design. Add trait × drying × split and trait × drying × split × light for all five traits in dry_split family. Same jurisdiction-specific spatial block deletion and Welch interval; no multiple comparison adjustments (exploratory). At-risk sensitivity subsets rebalance strata and common species; not additional independent cohorts.

The split metric registers only an initial wet polygon with at least two separate surviving end patches within the mapped local footprint, with ≥2 pixels per fragment. It is not the change in largest connected component area, effective mesh size, rhizome-scale connectivity or actual clonal dispersal capacity. The anonymous checkpoint has patch split counts, initial area, gross loss and gain; no pixel arrays or coordinates. Actual connected wet vegetation area contraction cannot be reconstructed from these sufficient data. A follow-up with raster-level area and adjacency is needed. Conditional associations do not establish mediation/causality.

## Replay
From the working root with the two archived input ZIPs extracted, copy ../continuous/roster.csv to roster.csv, full_context/fit.py to full_context/fit.py and this folder to connectivity/; then run OPENBLAS_NUM_THREADS=1 python connectivity/fit.py. It locally projects out fixed effects and records residual FWL moments including omission analyses. The main 3 terms are independently re-estimated in Actions from the previously archived full_context block Gram matrices; supplementary subset and 4-way coefficients are checked from their FWL moments (not independent re-extraction of raw observations). No identifiable site rows or coordinates are committed. This folder uses the same archived inputs: alan_UK_BE_seasonal.zip and alan_wetland_management_location_checkpoint_20261228.zip. 
