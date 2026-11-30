# Lu 2026: diel contrast in within-plant visitor-order evenness

## Provenance and units
Successful [run 46526542692](https://github.com/zuizui0223/alan/actions/runs/46526542692), job 142228965560, head 7a53feef27b5ae9eb7f790f94e35394ebd258852. Original workbook Date.xlsx SHA256 ba7e15e66986f64943a38fd294e49d7128cf7719d318578f6b805d29cde8f98f verified using author-supplement nested archive checks. Full network worksheet 1,606 rows, 1,605 valid (one row missing diel/light excluded), 44 plant labels, exact guild sum consistency. Focal worksheet 1,038 rows kept separate; these share physical blocks, not independent replication. Five physical lit/unlit spatial pairs, not 44 plant-level independent experiments. Full sheet totals day dark 1752/lit1662, night dark1312/lit828. The distinct 400-row community sheet is not pooled.

Primary full worksheet requires same plant label, diel, block, round, repeat in both arms; sum repeated source rows. 379 matched keys collapsed to 94 plant-block-diel cells (60 day/34 night). 16 duplicate arm keys/32 rows; exclusion sensitivity removes both arms of duplicated matched keys. No zero assigned to missing records. Composition conditional on both arms positive; 57 day cells/21 labels and 34 night cells/14 labels. Day two lit-only positive and one dark-only positive, none at night. Common-diel support further requires same plant-block in both diel windows: 27 cells/11 plant labels per phase, all five blocks. Sampling window and floral abundance within plant are not individually standardized. Conditioning on positive counts after treatment may introduce selection; not an unconditional population-level effect.

## Main within-plant result
On common diel support, Hill2 lit minus dark, averaging plants within block then blocks equally: day -0.326 [-0.451,-0.201]; night +0.346 [0.160,0.532]. Difference +0.672 [0.450,0.893], all five block differences positive. Approximate paired t4 reference intervals and descriptive 32 sign flips (two-sided p=.0625); not a verified allocation randomization test or confirmed p<.05. Among 27 matched night plant-block cells 14 had fewer visits, 13 had higher Hill2, seven both. The mean night count difference -9.05 per matched plant-block cell (not per minute or flower), nominal reference [-16.789,-1.311]. These are five experimental pairs, not 27 independent units.

Across 28 logged specifications (48 computed in full artifact), 26 have both diel windows on all five blocks, all 26 day-negative/night-positive average Hill2; 21/26 have all five blocks showing both signs; 25/26 have all five night-minus-day differences positive. The minimum 20 plus common-diel criterion leaves four blocks only and is descriptive. These are overlapping sensitivities, not independent tests/studies.
| Specification | Day/night cells | Day/night blocks | Day Hill2 difference | Night difference | Night minus day |
|---|---:|---:|---:|---:|---:|
|full_matched_round_sum_min1_common0|57/34|5/5|-0.187|0.366|0.553|
|full_matched_round_sum_min1_common1|27/27|5/5|-0.326|0.346|0.672|
|full_matched_round_sum_min5_common0|31/16|5/5|-0.460|0.379|0.839|
|full_matched_round_sum_min5_common1|15/15|5/5|-0.518|0.421|0.939|
|full_matched_round_sum_min10_common0|20/11|5/5|-0.461|0.416|0.877|
|full_matched_round_sum_min10_common1|10/10|5/5|-0.788|0.649|1.436|
|full_matched_round_sum_min20_common0|11/7|5/5|-0.670|0.809|1.479|
|full_matched_round_sum_min20_common1|5/5|4/4|-0.966|0.880|1.846|
|full_unique_keys_min1_common0|57/34|5/5|-0.179|0.325|0.504|
|full_unique_keys_min5_common0|31/15|5/5|-0.444|0.308|0.752|
|full_unique_keys_min10_common0|20/11|5/5|-0.442|0.416|0.858|
|full_unique_keys_min20_common0|11/7|5/5|-0.641|0.809|1.449|
|full_loose_block_min1_common0|69/39|5/5|-0.258|0.391|0.649|
|full_loose_block_min5_common0|40/19|5/5|-0.251|0.428|0.679|
|focal_matched_round_sum_min1_common0|30/31|5/5|-0.266|0.374|0.640|
|focal_matched_round_sum_min1_common1|26/26|5/5|-0.285|0.353|0.637|
|focal_matched_round_sum_min5_common0|21/16|5/5|-0.481|0.379|0.861|
|focal_matched_round_sum_min5_common1|15/15|5/5|-0.514|0.421|0.935|
|focal_matched_round_sum_min10_common0|14/11|5/5|-0.502|0.416|0.917|
|focal_matched_round_sum_min10_common1|10/10|5/5|-0.791|0.649|1.439|
|focal_matched_round_sum_min20_common0|8/7|5/5|-0.717|0.809|1.525|
|focal_matched_round_sum_min20_common1|5/5|4/4|-0.966|0.880|1.846|
|focal_unique_keys_min1_common0|30/31|5/5|-0.259|0.332|0.591|
|focal_unique_keys_min5_common0|21/15|5/5|-0.467|0.308|0.775|
|focal_unique_keys_min10_common0|14/11|5/5|-0.487|0.416|0.903|
|focal_unique_keys_min20_common0|8/7|5/5|-0.687|0.809|1.496|
|focal_loose_block_min1_common0|34/34|5/5|-0.195|0.481|0.675|
|focal_loose_block_min5_common0|23/18|5/5|-0.301|0.533|0.833|

## Entropy decomposition: distinguish within-plant composition from changing plant weights

For each block and phase on both-positive common support, let w be the plant share of recorded visits, p the guild proportion vector within plant. H(guild)=sum_i w_i H(p_i)+I(plant;guild). The change in weighted mean conditional entropy is partitioned exactly into sum_i ((wL+wD)/2)(H_L-H_D) and sum_i (wL-wD)((H_L+H_D)/2). The remaining component is change in mutual information, not evidence of host specialization evolution. Equal-plant sensitivity fixes plant weights across arms. Natural-log entropy units. No causal mediation.

| Component/metric | Day | Night |
|---|---|---|
|gamma_H_diff|-0.234 [-0.335, -0.133]|0.207 [0.023, 0.392]|
|within_H_change|-0.160 [-0.220, -0.100]|0.141 [0.003, 0.279]|
|plant_weight_change|-0.025 [-0.100, 0.049]|-0.004 [-0.073, 0.065]|
|between_H_MI_diff|-0.049 [-0.189, 0.091]|0.070 [-0.075, 0.216]|
|equalplant_within_H_diff|-0.084 [-0.223, 0.054]|0.113 [0.009, 0.216]|
|within_hill2_diff|-0.326 [-0.451, -0.201]|0.346 [0.160, 0.532]|
|within_rich5_diff|-0.312 [-0.434, -0.191]|0.263 [-0.053, 0.579]|
|within_rich10_diff|-0.253 [-0.475, -0.031]|0.206 [-0.429, 0.842]|
|within_rich20_diff|-0.377 [-0.873, 0.119]|-0.075 [-0.534, 0.384]|
|conditional_visit_diff|4.067 [-2.795, 10.928]|-9.050 [-16.789, -1.311]|

Night gamma entropy +0.207 = +0.141 within-plant change -0.004 plant-share redistribution +0.070 between-plant MI change (rounding). Within change is the largest arithmetic component; no causal contribution fraction and no claim that weighting/MI are zero. Equal plant weighting also shows night within-H +0.113. All arithmetic decompositions in logged means rechecked (max error 1.249000902703301e-16). Rarefied order/Other-bin richness at 5/10/20 visits has uncertain night differences, so claim concerns **relative composition/evenness**, not increase in taxonomic richness independent of visit sample size. Guild bins are not species and are not calibrated function.

## Loss vs gain decomposition
For each plant-block cell with positive counts in both arms and nonzero elementwise minimum of lit/dark vectors, evaluate Hill2 for D, min(D,L) (loss only), max(D,L) (gain only), L. Average two arithmetic orders of making observed changes (Shapley). Loss plus gain equals observed change on this eligible subset. This is not experimental separation of guild gains and losses; cannot interpret as individual-level causal mechanism. No pseudocount or prediction of function.
| Support | Day loss | Day gain | Night loss | Night gain |
|---|---|---|---|---|
|full_matched_round_sum_min1_common0|-0.458 [-0.607, -0.310]|0.225 [0.060, 0.390]|-0.115 [-0.357, 0.127]|0.460 [0.183, 0.736]|
|full_matched_round_sum_min1_common1|-0.443 [-0.634, -0.253]|0.053 [-0.194, 0.300]|-0.095 [-0.442, 0.252]|0.390 [0.091, 0.688]|
|full_matched_round_sum_min5_common0|-0.449 [-0.524, -0.373]|-0.011 [-0.202, 0.180]|0.025 [-0.066, 0.116]|0.354 [0.051, 0.658]|
|full_matched_round_sum_min10_common0|-0.360 [-0.584, -0.136]|-0.101 [-0.478, 0.276]|0.089 [-0.153, 0.331]|0.327 [-0.174, 0.828]|
|full_matched_round_sum_min20_common0|-0.436 [-0.885, 0.014]|-0.234 [-0.613, 0.145]|0.494 [0.036, 0.953]|0.314 [-0.108, 0.737]|

Night minimum1 (not common-diel) eligible loss -0.115 [-0.357,0.127], gain +0.460 [0.183,0.736], observed +0.344 [0.100,0.589]. On min20, only seven night cells/three plant labels, loss +0.494 and gain +0.314. Thus an explanation solely by removal of the dominant guild is insufficient for broad observed support; contributions depend on support, and are not proof of immigration or behavior. The group-level prior result and within-plant result are the same programme, not two experiments.

## Decision
Diel reorganization of within-plant visitor composition is supported directionally in this single physical programme, with descriptive sensitivity to sampling support, not a measured improvement in pollination function. Counts and evenness can move oppositely; Page external single-visit pollen data lack verified exact host/guild identity overlap, so no transfer of q or claim of actual seed/pollen loss from these profiles. Formal ALAN ledger/main unchanged. The observational Wang extension remains held. Preserve future priority on direct ALAN datasets with matched measured interaction outcomes. Code and 28 logged summaries saved here; all 48 complete specification details in successful run artifact. No independent human extraction or new programme.
