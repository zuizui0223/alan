# Independent-programme expansion and conditional bat feeding synthesis — 2026-12-01

Two new working programme-level effects and one additional comparable-endpoint working lane relative to the frozen 2227816 registry (do not overwrite the frozen results). This is a retrospective exploratory extension, not a systematic review with final adjudication. No new final adoption. Prior baseline 17 working rows / 9 physical programmes / 8 working lanes; extension 2 working rows / 2 additional physical programmes / 1 lane: 19 rows, 11 physical programmes, 9 working lanes across baseline and extension. Distinct endpoint comparisons and sensitivity analyses are not independent experiments.

## Literature priority audit
Run 46577429428, job 142403321414. 553 report keys; 539 with title match; broad title-based interaction/manipulation priority 59; six pollination title matches, all already documented. No exclusion inferred from absence of title terms. The priority list is not a comprehensive screen; reports previously lacking links remain unadjudicated. Guenat & Dallimer 2023 DOI 10.1002/ece3.9990 full-text XML retrieved, author data availability statement says no new data were created. EuropePMC supplemental archive returned HTTP503; no study-level extraction data recovered. No second-order meta estimate used as a primary trial. Preserve reference candidates and source manifest.

## New paired acoustic endpoint synthesis
Rowse2018 (10.1098/rsos.180205) and Robert2025 (10.1002/ecs2.70291) are distinct physical programmes, previously present only in supplemental analyses or the context lane. Source-table hashes checked in replay; 21 UK suburban sites and four Australian remnant forest sites. Endpoint: ratio of equal-site mean proportion of recorded/sampled acoustic passes containing feeding buzz, lit vs dark. Within site, arithmetic mean of available lit intensities or spectra, common dark once. Robert pools counts over 3 treatment nights within site-spectrum before calculating conditional proportions. Rowse's author-reported proportions rounded, denominator of the sampled passes unknown; preserve reported 0/1, no binomial inference over individual passes. Original measurement windows/taxa differ. Paired delta variance based on physical sites, REML+mKH reference t interval across programmes. Not an actual feeding-success or capture-rate estimate.
| Programme | Sites | Dark proportion | Lit proportion | RR [reference 95% interval] |
|---|---:|---:|---:|---|
|Rowse|21|0.1290|0.1549|1.200 [0.5003, 2.881]|
|Robert|4|0.03044|0.03226|1.060 [0.4883, 2.300]|
|Zeale (different numerator; sensitivity only)|8|0.08685|0.09743|1.122 [0.7193, 1.750]|
| Model | k | Pooled RR | Reference interval |
|---|---:|---:|---|
|buzz_containing_pass_probability|2|1.094|0.07528–15.89|
|white_only|2|0.9386|0.03515–25.06|
|camera_subset|2|1.047|0.05331–20.55|
|round_low|2|1.078|0.07600–15.30|
|round_high|2|1.109|0.07538–16.31|
|broadened_buzz_count_per_pass|3|1.109|0.6067–2.028|
|conditional_buzz_relative_insects|2|0.06209|0.0001189–32.43|
Primary 1.094; all intervals contain 1. Zeale's count of feeding buzzes / passes is not confirmed to be the count of unique buzz-containing passes, so keep its three-programme model sensitivity only. The relative-to-insect-count contrast uses common camera/site support (Rowse seven, Robert four); counts of sampled insects and a conditional acoustic proportion are not biologically interchangeable units. Qualified diagnostic only, no generalized feeding or predation efficiency. Very broad interval. No outcome chosen by direction, white-only and rounding sensitivities retained. Dark first in Zeale; actual predation, insect biomass and wet habitat moderation untested.

## New large original-source acquisition
Buddendorf et al. 2025 DOI 10.1098/rsbl.2025.0049, DataverseNL 10.34894/ISBN94. Run 46577765040 job 142404449481 succeeded. Downloaded public original files, sizes and SHA1 exactly match public metadata; separately recorded SHA256:
- df_bat_buzzes_raw.csv: 137,683,673 bytes, 541,319 rows, SHA256 1012bf39567b5a7f387c15d229c557aaab328512b727f720bd2b82b1f830a7e6
- LoN_species.csv: 304,388,360 bytes, 2,551,843 rows, SHA256 fe4c85e4dd56fa0517e3fb06164c1be062456a7a9c9fbc7352af718d91324181
These are detections/classifier rows, not independent recording nights or animal individuals. Original R cleaner shows confidence>0.46 and one highest-confidence buzz per filename, treatment/deployment reconstruction from detection records, exclusion of suspected detector failures and light-off dates, species confidence filtering and zero construction from supported deployments. No unverified non-detection zeros. Need replay with these exact rules and match published 2,726 detector-nights, 428,980 passes, 68,768 buzz-positive recordings before effect extraction. Data were streamed and validated in the GitHub runner; no raw 442 MB added to Git. No accepted effect or independent programme count from this gate. Light on Nature shares infrastructure with other Dutch reports, including Cieraad leaf damage lane; verify overlap before treating as a new independent lineage across outcomes. 

## Reproduction and next decisions
Source gate scripts and successful job logs, compact original file manifests, derived effect/model JSON and replay script saved. First connector computation succeeded numerically but repository write failed; repeated calculation and write succeeded, no duplicate model. Original 108 effects and main unchanged. Human second extraction, final systematic screening and wet-affinity moderator remain unresolved. Source gates do not establish effects. Next quantitative priority: recover independent pollination study-level estimates where covariance and physical replicates are valid; replay Buddendorf's deployment and count support, then consider same endpoint only. 
