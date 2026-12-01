# Stage-specific ALAN meta registry: actual replay results, 2026-12-01

[Successful run 46547151616](https://github.com/zuizui0223/alan/actions/runs/46547151616), job 142300799786, head 297ac3ffe41ad7608d5bcf646235dc8639b43e64. Protocol and code fixed in that commit before this replay. Retrospective working synthesis, not preregistration, final systematic eligibility or a new independent literature search. Source hashes saved. 46 register rows, 17 working programme-effect rows, nine distinct physical programmes, eight working lane models and three additional sensitivity models. Multiple outcomes share experiments; no across-lane grand total or independent interpretation of 17 as k. Two Michigan programmes share one lineage; Sanders pair shares one lineage. 

## Programme-level models actually computed
| Lane | Physical k | Lineage count (operational) | REML+mKH ratio | Reference 95% interval | Status |
|---|---:|---:|---:|---|---|
|水生起源／陸生起源捕獲|2|1|6.880|0.03759–1259|working|
|原分類の感度|2|1|6.724|0.04570–989.2|legacy_sensitivity|
|捕食者によるアブラムシ応答修飾|2|2|0.6475|0.001941–216.1|legacy_sensitivity|
|葉の食害面積|3|3|0.9288|0.2374–3.633|working|
|ユスリカ科の羽化|2|2|1.406|0.0009009–2195|working|
|寄生マミー／宿主数の相対応答|2|1|0.4976|0.006204–39.92|qualified_sensitivity|
|昼間訪花3目合計|2|2|1.019|0.4844–2.142|working|
|昼間・双翅目|2|2|1.363|0.2102–8.836|working|
|昼間・膜翅目|2|2|0.8122|0.3158–2.089|working|
|昼間・鞘翅目|2|2|0.6618|0.0005090–860.5|working|
|昼間・双翅目／他2目|2|2|1.608|0.01650–156.7|working|

All intervals include one. Working lanes are three existing endpoint syntheses (origin, emergence, leaf damage) plus five newly consolidated daytime visit syntheses. Counts and parts are not independent evidence. Main remains unchanged. Legacy original origin classification is a sensitivity, not extra independent evidence. The first-report predator modifier remains a legacy sensitivity because later terminal Penryn counts do not yield finite ratios. Mummy/host ratio is qualified sensitivity with same research lineage and unresolved 2017 source scope. The mixed four-programme stage-response diagnostic is not promoted to a common weighted effect.

## New common daytime visitor analysis
Paired source means from six Swiss Giavi and five Tibetan Lu physical blocks. Eight previously extracted effects match the replay within 6.245004513516506e-16 on log/variance scale. Full 5x5 paired-score covariance for each programme retained, including derived dipteran vs summed H+C response contrast. 
| Lane | Giavi RR | Lu RR | Pooled RR | 95% reference interval |
|---|---:|---:|---:|---|
|昼間訪花3目合計|1.052|0.9965|1.019|0.4844–2.142|
|昼間・双翅目|1.004|1.463|1.363|0.2102–8.836|
|昼間・膜翅目|1.072|0.8000|0.8122|0.3158–2.089|
|昼間・鞘翅目|1.185|0.3832|0.6618|0.0005090–860.5|
|昼間・双翅目／他2目|0.9156|2.025|1.608|0.01650–156.7|

Total daytime three-order visits near one, Diptera increases in both source point estimates but magnitude differs. Relative dipteran redistribution compared to other two orders is opposite in Switzerland and Tibet (0.916 vs 2.025). No robust common shift. These are count-based outcomes, not pollination function. Selected plant set and survey opportunity differ. No direct link to wet plants or long-term demographic response.

Nocturnal total visits remains covariance sensitivity only: 402 calculations over two Lu aggregations and 201 assumed Knop correlations. Point range 0.490–0.585; all intervals include one. Missing paired covariance and unresolved Lu night effort are not replaced by independent-arm assumptions. 

## Disposition and source coverage
All 108 legacy rows classified in generated disposition: {"represented_in_aggregate_origin_lane":18,"retained_hold":59,"supplementary_or_source_hold":3,"represented_in_working_daytime_programme":8,"related_to_leaf_damage_lane":2,"related_to_derived_count_stage":18}. Thirteen prior reproductive candidates preserved as hold, not excluded based on effect sign. Review inventory includes 553 reports, 173 primary-read documented, 34 pending fulltext followups, remaining coverage categories not final exclusions. Automated DOI linkage counts {"unadjudicated_inventory_record":503,"working_lane_link":7,"sensitivity_or_context_link":10,"existing_extraction_or_candidate_hold":33}. These are **linkage categories, not paper-level eligibility judgments**. A source DOI for Cieraad is missing from studies.csv: known original paper 10.1111/1365-2664.14336 (cieraad_sources/primary_review.md); numeric row already correctly linked to source programme estimate. Working-result archive preserves exact run output including blank DOI, records this bibliographic correction here; future DOI linkage should use the explicit review before claiming complete source crosswalk. Other context rows may lack DOI. No final adjudications. 503 unlinked inventory records do not mean 503 excluded studies; full systematic screen not complete.

## Reproduction and next gate
`python database/alan_experiments/meta_registry_20261201/replay.py results/alan_stage_meta_registry` regenerates all tables, including the 553-report disposition and 108-row legacy disposition, 13 candidate records, night correlation grid, covariance and provenance. Complete outputs are archived as Actions artifact; compact exact run outputs and programme/model CSVs versioned alongside this report. Existing source-derived summaries re-used, not fresh human extraction. The priority is to finish outcome-specific eligibility and extract comparable independent experimental estimates (especially matched visit/pollen/seed outcomes) from pending and unadjudicated reports, not additional sensitivity variants of the same Lu programme. All metadata corrections and dependencies remain visible.
