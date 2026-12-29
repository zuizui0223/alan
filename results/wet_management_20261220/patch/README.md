# Direct wet vegetation patch size, nearest-patch distance, and connectivity change

2026-12-29. Follow-up to connectivity and full_context; same original GBIF/INBO observation data, 29-species trait roster, and seasonal water plus LUCAS management checkpoint. Direct pixel-level GLAD GLCLU v2 2000/2020 restoration; no new biological observation cohort.

## 結果
英国1,799、ベルギー北部1,260の元地点を一意に再照合し、GLAD 2000/2020年4タイルのSHA256、湿地初期面積・消失・新生の全地点一致を検証した。匿名マスクから全15,295地点×仕様の指標を再計算し一致した。

### 地点別の景観変化（元地点、両年湿地残存）
| 指標 | UK 2000→2020 | BE 2000→2020 |
|---|---:|---:|
| 総湿地面積 (ha) | 4.94→4.00 | 5.19→3.62 |
| 最大パッチ面積 (ha) | 2.75→2.29 | 2.16→1.49 |
| 相対連結性 (0–1) | 0.461→0.506 | 0.334→0.385 |
| パッチ間距離 (m) | 113.62→128.48 | 113.58→136.13 |

面積・相対連結性はUK927、BE870、距離はUK724、BE762地点。総面積・最大面積が低下し、距離は増加するが、湿地面積に占める連結性はむしろ平均上昇する。小パッチ消失でもこのような変化が起こり得る（原因は未同定）。

### 形質×連続光量変化×パッチ指標悪化
| 指標 | UK | BE | UK−BE [95% CI] | p |
|---|---:|---:|---:|---:|
| 最大パッチ縮小 | −14.83 | +10.82 | −25.64 [−272.86, 221.57] | .822 |
| 相対連結性低下 | −0.76 | +2.39 | −3.15 [−22.21, 15.91] | .723 |
| パッチ間距離増加 | +27.79 | −0.76 | +28.55 [−191.03, 248.12] | .772 |

最大面積・相対連結性は26共通種、UK208地点（悪化×増光44/18地点）、BE539地点（129/63地点）、11/7空間区画。距離は24種、UK133、BE443地点（悪化×増光30/104地点）、9/7区画。全6個の国内係数と3国差の95% CIはゼロを含み、3指標のHolm補正後の国差は全てp=1。最大面積の全地点29種仕様、UK520/BE884では国差−12.82 [−109.67,84.03]。幅広い湿地域分・4近傍・単画素除外でも最大面積と相対連結性の推定国差は負、距離は方向が混在。種除外では最大面積の国差−51.00〜−2.43、相対連結性−5.29〜−0.47（各26通り負）；距離+6.24〜+108.55（24通り正）。しかし二値増光の国差は最大面積+20.82、相対連結性+2.13、距離−7.08、すべて不確実。3指標を同時に入れると英国の一部区画除外で識別不能となり区間を報告できない。対象項の調整後残差情報量（FWL xx / 固定効果除去後の対角）は最大面積UK2.8%/BE7.2%、距離UK2.7%/BE39.6%、相対連結性UK18.3%/BE40.2%。最大面積と距離は特に英国の独立情報量が乏しい。よって今回の景観スケールでは、総面積減少を調整して長根茎種の増光応答に独立な連結性効果があるとは確認できない。非有意を効果なしの確証とはしない。

## Pixel geometry
The original exact survey-series geographic matching uses 100-km block, observed year-specific visit counts, and every species-specific year hit count; require exactly one match. Verify the pinned original archive checksum (UK GBIF DOI 10.15468/dl.evzcjb; CC BY-NC 4.0) and the four original GLAD 30 m endpoint tiles against the previous source checksum manifest. Recover original vectors without publishing coordinates. Use the same local 1-km square and wet vegetation codes 112–148 as before; 81×81 surrounding grid sampled at 0.00025 degrees, horizontal distance calculated with latitude cosine; 8-connected components clipped to the analysis square. Compare total and gross loss/gain per site against previous checkpoint, all sites. Edge clipping can break components connected outside window. Sensitivity: broad wet classes 100–148, 500-m square, 4-connected components, discard single-pixel components.

For component areas A_i (ha) and wet area A=sum A_i:
- Largest connected patch L=max A_i. Shrinkage = log(1+10 L_2000) − log(1+10 L_2020). Zero area defined when no wet patch.
- Relative structural connectivity C=sum(A_i/A)^2, probability that two randomly sampled wet pixels lie in the same component. Deterioration = 10(C_2000−C_2020). Undefined when A=0, even though A shrinks. This is a structural, not dispersal/functional, measure. Equivalent connected area ECA=sqrt(sum A_i^2) (ha), reported as an alternative. Largest share L/A change is an alternative measure.
- Gap is the area-weighted mean over patches of exact closest pixel-centre distance to another component, in metres, using horizontal and vertical pixel spacings. Increase = log(1+gap_2020/30) − log(1+gap_2000/30). Undefined for fewer than two patches; do not impute an arbitrary zero or maximum distance. This is not direct rhizome dispersal distance and the satellite resolution is much coarser than annual plant rhizome growth.

Interpret positive changes as deterioration. For descriptive paired landscape summary, use all recovered survey-series sites with wet cover in both years (distance requires both endpoints multiple patches), unweighted. No site IDs or raw pixel arrays in GitHub. Private anonymous unreferenced mask checkpoint contains packed bits and pixel geometry without lat/lon, allowing re-analysis without downloading GBIF again. Pixel dimension varies with latitude, and patterns are geographic, so do not release masks publicly.

## Model
Primary: 3 separate focal metric models, continuous light slope DN/10 per decade; effect modification standardized across the same original 29 species by log annual rhizome extension (one SD), with all other four traits fitted with identical interactions: moisture, pollination mode, stature, offspring. Keep both sides of initial-DN × 100 km block × species strata and balance weights; site and stratum fixed effects. Original climate/built area/effort/phenology, seasonal water drying, initial seasonal and permanent water, and permanent water loss, local LUCAS grazing covariates and trait interactions as in earlier full_context. Do not adjust the earlier split indicator in the primary model (it measures the same process); add it separately in sensitivity. In addition to initial wet area and gross area loss/gain, adjust exact log total-area change and initial total area, also interacted with all traits and trait × light. Every patch metric includes initial level and change, both interacted with five traits and trait × light. Primary largest and relative require wet cover both years; gap requires at least two patches both years. The full 29-species roster is used for trait scale but the at-risk subset requires common species after matching and may contain fewer. Repeat largest with all sites including disappearance, and all three in common multi-patch subset; mutually adjust all three metrics in this latter sample. Binary up/down light sensitivity. Raw area and gap log transformations are not directly comparable in scale to relative connectivity. All coefficients refer to observed record-rate slope (percentage points per decade), not actual abundance change.

Compute within-country block-level weighted residual Gram matrices after site and matched-stratum projection; delete each 100-km spatial block, jackknife SE, Welch country contrasts (independence approximation); average equally across countries. Holm correction across the three pre-defined metric tests separately within each contrast. Other tests and species omissions exploratory. No causal mechanism established; endpoints overlap with observation trend in time; LUCAS near-site proxy, unmeasured hydrology, and heterogeneous recording remain limitations. The environmental satellite grid is substantially coarser than rhizome extension; landscape connectivity does not prove a direct clonal-spread mechanism.

## Reproduction
Original raw archive rebuild prefix in alan_UK_BE_seasonal.zip; original endpoint GLAD source manifest and country pixel reader in ../full_context/source. Use source/patch_metrics.py and source/geometry.py within ctx/ and run python patch_metrics.py BE and UK after reconstruction. Inputs include seasonal archive and management checkpoint. Alternatively use private mask checkpoint and source/mask_rebuild.py to verify the patch metrics without coordinates. Place ../continuous/roster.csv in working root, ../full_context/fit.py in full_context/ and this folder in patch/. Run `OPENBLAS_NUM_THREADS=1 python patch/fit.py`, `python patch/landscape_summary.py`, and `OPENBLAS_NUM_THREADS=1 python patch/replay.py --check`. GitHub Actions independently computes all three primary coefficients and delete-block moments from anonymous aggregate Grams, then recomputes all estimated contrasts and omissions from saved moments. It does not retrieve or re-identify private site rows.

