# Independent Swiss daytime and harmonized Tibetan guild composition: replication and resolution boundary

Verified successful [run 46541345440](https://github.com/zuizui0223/alan/actions/runs/46541345440), job 142280538680, head 6bff14598f005a8e89fc034564302a4aa82b6cb5. Giavi et al. 2021 (10.1038/s41467-021-22011-8), original Zenodo 4540407 DAT SHA256 fb72e4e8a238371acacfb83e950348d9765eb24f72923802084c8fe5cff7e4bf; 1,884 rows, 21 author-selected plant labels, 628 plant-meadow-event-arm observations each with all three insect-order counts, 6 lit/dark meadow pairs. Lu ECE 2026 (10.1002/ece3.74368), original workbook SHA256 ba7e15e66986f64943a38fd294e49d7128cf7719d318578f6b805d29cde8f98f, full network 1,605 valid records and focal 1,038 records retained separately. No new independent primary study acquired; Giavi is an independent physical programme relative to Lu, but retain Swiss Knop/Giavi/Kuechler programme-overlap caution. Lu focal and full worksheets are not independent replications. No new formal meta effect admission.

Compare **three recorded orders only** (Hymenoptera, Diptera, Coleoptera), not the full visitor community. Within each source match plant label, spatial pair, observation period/repeat, both lighting arms. Collapse matched records into plant/block/diel cells, conditional both arms positive; equal plant weight within block and equal block weight. Counts include observed zero values in support audit but no missing record imputation. Raw recorded visits not standardized by species floral abundance. Minimum 1/5/10/20 visits in both arms, strict matched periods, duplicate omission and any-round support are distinct overlapping sensitivities. Reference t intervals and sign-flip enumeration are descriptive; original random allocation not established. Rarefaction to 1 visit identically 1, tiny floating residuals are numerical only. 61 computed specifications in artifact; 33 logged (including focal Cirsium check), not independent tests.

## Results

| Specification | Diel | Both-positive/minimum cells | Supported blocks | Within-plant Hill2 delta [reference interval] | Rarefied richness delta |
|---|---|---:|---:|---|---|
|Giavi_matched_round_min1_common0|day|33|6/6|0.055 [-0.319, 0.429]|0.000 [-0.000, 0.000]|
|Giavi_matched_round_min5_common0|day|16|6/6|-0.043 [-0.531, 0.445]|0.059 [-0.322, 0.439]|
|Giavi_matched_round_min10_common0|day|9|6/6|-0.175 [-0.824, 0.473]|-0.106 [-0.623, 0.411]|
|Giavi_matched_round_min20_common0|day|5|5/6|-0.372|-0.147|
|Lu_full_matched_round_min1_common0|day|57|5/5|-0.131 [-0.343, 0.081]|-0.000 [-0.000, 0.000]|
|Lu_full_matched_round_min1_common0|night|20|5/5|-0.012 [-0.426, 0.402]|0.000 [-0.000, 0.000]|
|Lu_full_matched_round_min5_common0|day|29|5/5|-0.292 [-0.475, -0.108]|-0.260 [-0.298, -0.223]|
|Lu_full_matched_round_min5_common0|night|10|5/5|-0.203 [-0.605, 0.200]|-0.232 [-0.627, 0.163]|
|Lu_full_matched_round_min10_common0|day|18|5/5|-0.232 [-0.584, 0.119]|-0.239 [-0.560, 0.083]|
|Lu_full_matched_round_min10_common0|night|6|5/5|-0.054 [-0.826, 0.719]|-0.261 [-0.932, 0.411]|
|Lu_full_matched_round_min20_common0|day|9|5/5|-0.351 [-0.648, -0.054]|-0.238 [-0.620, 0.145]|
|Lu_full_matched_round_min20_common0|night|1|1/5|0.901|0.134|
|Lu_focal_matched_round_min1_common0|day|30|5/5|-0.243 [-0.377, -0.110]|-0.000 [-0.000, 0.000]|
|Lu_focal_matched_round_min1_common0|night|19|5/5|-0.087 [-0.320, 0.147]|0.000 [-0.000, 0.000]|
|Lu_focal_matched_round_min5_common0|day|20|5/5|-0.268 [-0.505, -0.032]|-0.254 [-0.454, -0.054]|
|Lu_focal_matched_round_min5_common0|night|10|5/5|-0.203 [-0.605, 0.200]|-0.232 [-0.627, 0.163]|
|Lu_focal_matched_round_min10_common0|day|13|5/5|-0.272 [-0.600, 0.056]|-0.253 [-0.642, 0.137]|
|Lu_focal_matched_round_min10_common0|night|6|5/5|-0.054 [-0.826, 0.719]|-0.261 [-0.932, 0.411]|
|Lu_focal_matched_round_min20_common0|day|7|5/5|-0.405 [-0.901, 0.091]|-0.301 [-0.870, 0.268]|
|Lu_focal_matched_round_min20_common0|night|1|1/5|0.901|0.134|

Swiss primary: 67 matched cells, 33 both-positive cells from 18 plant labels and 6 pairs, 15 both zero, 7 lit-only positive, 12 dark-only positive. Daytime Hill2 +0.055 [-0.319,0.429], 3/6 positive, reference sign-flip p=.75. Among 7 logged complete-six-block sensitivity results, 4 negative mean directions, all intervals contain zero. Min5 negative -0.043 and min10 -0.175, also uncertain; min20 only five blocks. Pooled three-order Hill2 -0.229 [-0.944,0.486], weighted within entropy component -0.058 [-0.322,0.205]. Swiss daytime within-plant decline does not replicate directionally consistent Lu full five-bin effect.

Lu full sheet three-order night: 34 matched cells, 20 both positive, 5 both zero, 6 lit-only positive, 3 dark-only positive. Night Hill2 -0.012 [-0.426,0.402]; prior five-bin +0.366 [0.125,0.607] was from 34 both-positive cells. Common-diel three-order support 17 cells/9 labels/5 blocks: day -0.348 [-0.470,-0.226], night +0.050 [-0.440,0.539]. Min5 three-order day -0.292 [-0.475,-0.108], night -0.203 [-0.605,0.200], 29 and 10 cells respectively. Of 20 logged full-five-block night three-order specifications, 3 positive mean directions and none exclude zero in reference intervals. **Do not infer a causal Lepidoptera-specific contribution** from the five-vs-three comparison: conditioning on three-order counts changes plant-cell support. Next priority fixed-support order ablation including Lepidoptera/Other separately and rarefied composition. No pooled intercontinental effect.

## Reproductive evidence and scope

Swiss focal Cirsium oleraceum at three 2016 co-located pairs (Giavi 1,2,4, previous spatial crosswalk with Kuechler 2017): three-order Hill2 -0.474 [-1.146,0.198], all three pairs negative, two-sided sign-flip p=.25. Raw count difference +3.4 per matched round across three pairs; prior count ratio 1.151. Kuechler reported seed light-by-access interaction p=.7578; no same-plant reproductive pairing, no proof of compensation or failure. Knop et al. 2017 (10.1038/nature23288) independent-of-Lu Swiss nocturnal field experiment reported 62% fewer visits, 29% fewer visitor species, lower plant generalism (weighted mean effective visitor species, t=-2.6, df6, p=.043); paper attributes much of richness/generalism difference to lower sampling abundance. Distinct taxonomic resolution and abundance support from Lu's five bins. Focal plant fruit set decreased about 13%, but no raw site-resolved diversity-to-fruit covariance or matched individual data recovered. This is prior published evidence, not new raw-data replay. Macgregor positive full-night reproductive result retained, not a monotonic loss hypothesis. No independent confirmation that higher within-plant diversity under ALAN co-occurs with reduced reproductive function; no claim that all ALAN effects increase evenness. Main and formal meta-analysis catalogue unchanged.

## Reproducibility
Code giavi_lu_common_order_replay_20261201.py; saved actual logged outcomes and support summary; full 61 specification details and derived plant cells in successful run artifact. No independent human extraction; no species-level pollen efficacy matched. 
