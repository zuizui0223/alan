# 訪花数の代替と繁殖段階の非比例性：欠測・機能重みの検証

## 1. Grognuz & Knop (2026 preprint): visit-to-seed stage bounds
Frozen printed Table S3 transcription (Git blob 433e67105583796668005904ba8383923e880218), 448 deployments, 28 rounds, 23 missing seed counts. Source text transcription is not independently visually verified, visit sum differs from the paper (822 vs 819); preserve original values. New estimand: include all 448 observed visit counts, not only the 425 seed-complete deployments; use equal dates and rounds within dates, four pots per arm per round. Seed counts missing between 0 and species-specific observed maxima (T. pratense 44, C. jacea 19) are scenario limits, not biological bounds or estimated outcomes. Calculate worst/best seed response divided by visit response from full deployment means, with independent arm-specific missing values. No missing-value imputation used for an effect estimate. Equal-round sensitivity also retained. The ratio of marginal response ratios does not estimate seeds per individual visit.

| Species / menu | Visit RR | Stage RRR range | Lit missing seed mean required for RRR=1, if dark missing seeds zero |
|---|---:|---|---:|
|T / no_slug|0.889|0.732–1.052|27.444|
|T / slug|1.034|0.568–1.166|31.787|
|T / both_equal|0.954|0.650–1.135|29.552|
|C / no_slug|0.633|0.125–3.286|3.811|
|C / slug|1.429|0.415–2.029|2.095|
|C / both_equal|0.991|0.289–2.529|2.322|

All 6 equal-date and 6 equal-round bounds include 1. The low C. jacea tipping values (2.10–3.81 seeds per missing lit pot under dark zero, weighted mean) show vulnerability to missingness. The larger T. pratense tipping values (27.44–31.79) require high seed counts relative to observed group means but remain within the observed maximum 44. Common imputation across arms is a different assumption; not selected as preferred after seeing results. A real absolute seed reduction remains compatible with the data, but a visit-to-seed stage loss cannot be identified under these scenarios. No inference over independent lamp replicates. Prior complete-case and binary seed-positive bounds remain valid for their own estimands. 

Public dataset retry [run 46438122306](https://github.com/zuizui0223/alan/actions/runs/46438122306), job 141915520198: public Mendeley DOI 10.17632/drhzznh4ps.1 confirmed, public file list HTTP200 without usable file entries; older API HTTP401. Zero new original files. No bypass of access restrictions. New analysis uses the existing frozen transcription only.

## 2. Lu 2026 ECE: count compensation by day and night
The same acquisition run retrieved original article XML for DOI 10.1002/ece3.74368, PMCID PMC13645961. Exact identity with existing lu_sources/extraction_audit.json (same DOI, existing 400 source rows and 5 paired blocks). Not a new study. JPE reproductive access paper overlap is separately unresolved. Original visit table frozen blob e2d28d9ba7e5e374fac98b85b53f9b687cf62813. 400 rows,397 unique sessions,3 duplicate keys (6 rows),23 inconsistencies of total versus guild sum. Compare paired block means with all guilds D/H/L/C/O. Difference of total abundance and guild sum retained as residual, not allocated to a guild. Day and night separate observed windows; not whole-day extrapolations. Primary source-row standardization to nominal 20 sessions per block-arm, alternative unstandardized sums, keep-first/last, drop duplicate sessions, mean duplicate sessions. These alternatives do not establish the true effort or correct original record identity.

Let G=mean(Lit-Dark) Diptera counts, O=sum of non-Diptera mean changes. With G>0, O<0, G/(-O) is the fraction of net other-guild loss offset by fly count gain. It is not a pollen-delivery fraction or a gross loss fraction. Also retain gross nonfly losses across block-guild combinations and gross nonfly gains. Under a **hypothetical** functional index assigning all other visits unit weight and a common Diptera weight r, change is rG+O. Nonnegative change needs r>=-O/G. No empirical functional weights, no matched pollen or seed observations in this dataset; the threshold is conditional arithmetic, not a functional response estimate. Five blocks, not 400 independent samples.

| Mode | Day G | Day O | Day replacement % | Day threshold | Night G | Night O | Night replacement % | Night threshold |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|all_nominal_totals|48.800|-63.000|77.460|1.291|19.400|-113.800|17.047|5.866|
|all_row_standardized|48.800|-63.000|77.460|1.291|19.408|-114.729|16.916|5.911|
|keep_first_duplicate|48.800|-63.000|77.460|1.291|19.084|-117.075|16.301|6.135|
|keep_last_duplicate|48.800|-63.000|77.460|1.291|19.684|-113.875|17.286|5.785|
|drop_all_duplicate_sessions|48.800|-63.000|77.460|1.291|19.358|-116.502|16.616|6.018|
|average_duplicate_sessions|48.800|-63.000|77.460|1.291|19.384|-115.475|16.787|5.957|

Primary row-standardized day G=48.8, O=-63 (per block per nominal 20 sessions); count compensation 77.46%, gross-loss compensation 66.85%. Night G=19.408, O=-114.729; net compensation 16.92%, gross-loss compensation 16.29%. Residual discrepancies +1.2/+1.6, total abundance changes -13/-93.72 respectively. All 5 blocks increase Diptera and decline net non-Diptera in both windows under all six data-handling variants. Day threshold 1.291 (delta reference t4 interval -0.459–3.041, empirical paired block bootstrap reference 0.483–2.962, negative delta lower endpoint signals limited precision). Night threshold 5.911 (t4 reference 3.185–8.638, bootstrap reference 4.411–7.807). Across all variants night threshold 5.785–6.135; night-minus-day 4.494–4.844; leave-one-block difference always positive (range across variants 3.809–5.524). Five-block bootstrap is descriptive; no randomization or multiple-testing claim. Hypothetical threshold assumes comparable visits with equal nonfly weights, ignores species-specific pollination, floral abundance/identity and network redistribution; no functional compensation inferred.

## 3. Decision and evidence integration
Previous core cross-system resource/host versus consumption/parasitoid proxies (Parkinson, Robert, Sanders2016/2017) all four RRR below 1; programme-equal geometric mean 0.275 [0.039,1.946], research-lineage count 3. Retain as distinct lane. It is not a pooled effect on plant fitness. New Lu count replacement is a within-programme functional-weight sensitivity, not a fifth independent core programme. Grognuz full-deployment missingness weakens a claim of general visit-to-seed attenuation. Boom's arithmetic stage decomposition and Penryn relative biomass remain separate endpoints. No cross-system net-benefit score or confirmation of selective wet plant decline. Existing 108-effect formal ledger and main unchanged. 

Reproduce grognuz_missing_stage_replay.mjs and lu_guild_compensation_replay.mjs (frozen Git blob checks). Numeric output JSONs stored; computations run on retrieved source tables, no new raw Grognuz files, no independent human duplicate extraction or CI. 
