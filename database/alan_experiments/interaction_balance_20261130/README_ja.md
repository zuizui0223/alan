# 植物への正負の相互作用：同一実験・同一応答内の分解

## 目的と範囲
異なる研究で測った訪花数と食害量の対数応答を差し引くと、植物への機能的な正味効果にはならない。以下は同じ植物の繁殖過程、または同じ照明実験の植物乾物量に限定した二つの分解。既存の候補機構 M2/M3/M4 を補足する探索結果であり、新規研究の追加や正式なメタ採択ではない。

## 1. Boom2020 (DOI 10.1038/s41598-020-75471-1)
Silene latifolia と送粉・種子食害の両方に関与する Hadena bicruris。4地点で各照明色と暗区を比較した原論文Table 1の16集計値（凍結blob）を用いる。花当たり推定種子生産の積は結実率×非食害果実率×非食害果実の胚珠受精率×平均胚珠数（原論文の推定指標）。各因子の明暗比を掛けると、同じ尺度での種子生産の点推定になる。非食害果実に条件づけた受精率を純粋な送粉効果と呼ばない。独立性や因果媒介は仮定しない。
| Light | Fruit set RR | Escape RR | Conditional ovule RR | Product RR | Published seed estimate RR | Rounding-only range |
|---|---:|---:|---:|---:|---:|---|
|White|1.068|0.778|0.875|0.727|0.735|0.693–0.763|
|Green|1.027|0.653|0.768|0.515|0.521|0.489–0.542|
|Red|0.973|0.931|0.839|0.760|0.769|0.724–0.797|

White/green/red: negative log components attributable arithmetically to lower escape fraction are 65.3%,61.8%,26.2%, respectively (positive terms excluded from denominator). This is not a causal proportion. Product of rounded means is not exactly the reported estimated seeds/flower; residual log differences -0.0108,-0.0123,-0.0126. Rounding-only bounds use ±0.005 on each printed component, not statistical uncertainty. Original overall seed estimate test p=.63; no additional inference without within-site/component covariance, raw counts and aggregation. Hypothetical component reset to dark value is only algebraic sensitivity, not an intervention prediction. The direction in white/green differs from the fruit-set-only reading. 

Giavi2020 (10.1038/s41598-020-68667-y) provides another same plant/moth system with spatial spillover, but its relative reproductive rate denominator and model link are unresolved, raw data author-request. Preserve the original infection/reproduction coefficients separately; no derived RR, effect decomposition or pooled replication. No author contact.

## 2. Penryn2012–2016 nested trophic packages
Anic2022 (10.1002/ece3.9157) final dry biomass, 54 mesocosms, 3 light × 3 trophic packages, six independent mesocosms per cell. T1 plants only, T2 plants+herbivores, T3 plants+herbivores+predators. T1 is not isolated plant physiology (plant competition remains). Four species have complete biomass and source survival reconciliation (Agrostis tenuis, Anthoxanthum odoratum, Hypochaeris radicata, Lotus pedunculatus). No missing biomass replaced by zero. Lotus vs other3 uses ratio of Lotus arm-mean biomass to arm-mean sum of the other three, not geometric mean of species-specific response ratios; therefore point estimates differ slightly from previous geometric-reference analysis. This is a single wet-affinity focal species, not an estimate of all wet plants. Species table and whole-community total are separate original endpoints.

Let B_t be ALAN/control response ratio at package t. Then B3=B1×(B2/B1)×(B3/B2), exact within same endpoint. Components are package modifications of light responses; not main effects of consumer addition, or estimated causal contributions of measured consumer densities. No predator-only package, so effects conditional on herbivores. Compute amber and white separately and a geometric equal-light average retaining shared dark cells (no replication increase). For relative biomass, delta-method within-cell scores retain covariance of plant endpoints. Cell weights give cross-component covariance and telescoping variance. Approximate t5 reference intervals, independent cells assumption, no explicit adjustment for original spatial block constraints. These are fixed-study descriptive/exploratory intervals, not inference over a population of species or studies.
| Endpoint | Plants-only B1 | Herbivore modifier B2/B1 | Predator modifier B3/B2 | B2 | B3 |
|---|---|---|---|---|---|
|community|1.224 [0.933, 1.606]|0.831 [0.570, 1.212]|1.068 [0.741, 1.538]|1.018 [0.783, 1.323]|1.087 [0.843, 1.401]|
|lotus|0.685 [0.287, 1.636]|0.983 [0.361, 2.678]|1.104 [0.437, 2.789]|0.674 [0.410, 1.107]|0.744 [0.340, 1.627]|
|lotus_relative_other3|0.495 [0.136, 1.805]|1.064 [0.253, 4.482]|1.227 [0.369, 4.079]|0.527 [0.281, 0.986]|0.646 [0.232, 1.800]|
|lotus_relative_anthoxanthum|0.512 [0.103, 2.561]|1.355 [0.233, 7.878]|0.952 [0.313, 2.892]|0.694 [0.340, 1.417]|0.661 [0.282, 1.549]|

Whole-community light response point estimate 1.224 at T1, reduced to 1.018 under herbivore addition and 1.087 under herbivore+predator addition. Lotus relative to other3: 0.495,0.527,0.646 respectively. The latter B2 nominal interval [0.281,0.986] excludes 1, but multiple related exploratory estimates, shared data and no correction; do not promote it to confirmation. The relative Lotus reduction is present in plants-only; consumer addition not necessary for the observed point-estimate pattern. In amber, relative Lotus herbivore modifier 0.975, predator modifier 1.535; white 1.162,0.982; all component intervals include1. Differences between amber and white likewise uncertain. Omitting each of 54 mesocosms individually preserves B1 and B3 relative Lotus below1 (0.390–0.653 and 0.509–0.764). No manipulation of pollination, no final reproductive or demographic endpoint; temporal mismatches of other Penryn consumer counts preclude mediator interpretation.

Check exact log and covariance identities in penryn_shared_colors_validation.json. Raw sources verified by Git blob SHA; replay.mjs and penryn_shared_colors_replay.mjs executed on actual frozen repository tables via connector. No human duplicate extraction or independent model reproduction. 

## 3. Decision
Both cases show why an early-stage or aggregate response is insufficient for plant consequences: fruit set can stay similar while expected seed production falls, and whole-community biomass can rise while a focal plant loses relative biomass. This supports an analytical framework of endpoint-specific decompositions, not a proven common mechanism for wet species. Existing programme counts and main unchanged. New data priority: actual paired site data for Boom and Giavi; multi-species, ALAN × water × biotic-access experiments measuring comparable plant endpoints. Do not combine seed counts and biomass into a net score. 
