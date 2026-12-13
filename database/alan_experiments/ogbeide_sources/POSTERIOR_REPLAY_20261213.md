# Replaying riparian spider dietary posteriors (2026-12-13)

Question: Does ALAN increase or decrease aquatic-derived diet contribution in a riparian predator when aquatic prey supply is perturbed? Main plant wetness result unchanged.

## Source and design

Ogbeide et al. (2026), Functional Ecology, https://doi.org/10.1111/1365-2435.70335. Data https://doi.org/10.5281/zenodo.14516568. Six-week randomized 2×2 factorial, 16 flumes, four per treatment, three female Tetragnatha extensa measurements per flume (48 specimens). Prey endmembers sampled at week 4, consumer samples at week 6. The 2025 Manfrin and 2026 Arias papers cover the same 2022 experiment and must not be counted as independent programmes. The prior ALAN repo emergence extraction remains a separate endpoint.

Author repository https://github.com/colinog/ALAN_crayfish_SIA/tree/5e749c03161ad9ae7d57f12ddb86d9aaad283077. Source RDS rds_data/spider/spider_model.rds, Git blob bb1972d3b2a68b24ef59997a57d4754643fea65e, SHA256 e9bfe327fbb50ee0de2d67804a642981bed0f609a03108ce880f37fe274c92cc. File retrieved and Git blob verified. All four treatment-specific posterior tables contain 3,000 rows; each four-source composition sums to one. Aquatic = Chironomidae + Tanypodinae; terrestrial = Cicadellidae + Curculionidae. No moth endmember. Not a new MixSIAR fit, nor validation of chain convergence or source completeness. Models separately fitted; independent resampling combines marginal posteriors, not a joint hierarchical treatment model. Original index-based contrasts retained as sensitivity.

Completed workflow https://github.com/zuizui0223/alan/actions/runs/49075981247; source code replay_posterior.R at e72aad69112c31a3b672a6e573bc207354617abf; exact outputs posterior_replay_aquatic_contrasts_20261213.csv and posterior_replay_arms_20261213.csv.

## New contrast results

Percentage points, posterior mean, equal-tailed 95% interval and probability of positive difference, independent re-pairing of 100,000 sampled combinations (not 100,000 independent experimental replicates):
- Light without crayfish: +8.958 [-8.208,25.446], P+ .86759.
- Light with crayfish: -8.465 [-35.275,18.017], P+ .23523.
- Equal-stratum average light effect: +0.247 [-15.574,15.834], P+ .51604.
- Light × crayfish (difference in simple light effects): -17.423 [-48.546,13.872], P+ .12127.
- Combined vs untreated: +4.182 [-22.080,28.212], P+ .65326.

Original pairing gives interaction -17.415, P+ .12033. Neither main effect nor interaction is precisely identified. The contrast ALAN+crayfish vs untreated control is not a light effect holding crayfish fixed. The original paper's Fig.3 reports the simple contrasts; the factorial average and difference-in-differences are explicitly calculated here.

Marginal aquatic posterior means: C 52.118%; L 61.098%; Z 64.752%; LZ 56.317%. Correct density-grid modes 51.792%, 61.191%, 66.246%, 56.033%, respectively. Published marginal MAPs 56%,57%,64%,58% differ from those calculated from the deposited object. The public R script uses value[which.max(density(value)$y)] in sp_sum: the density-grid index is not a raw-draw index. The contrast MAP code uses the correct density$x index. Replayed contrast modes (+8.70 pp L-C, +15.20 pp Z-C, +4.94 pp LZ-C) agree with published +8.7, +15, +4.9. Exact reason for the published marginal values requires checking the legacy calculation against the same RDS; do not declare the paper invalid or replace figures. Extra audit code added in 5cfa434541a04e9d3d1d548971d1e136a026aa70; separate run 49076081881, verify completion before using extra results.

## Mechanistic implications and strict boundary

From the previously executed emergence extraction, light/no-light ratios in week 4 were 0.686 (95% approximate interval 0.261–1.803) without crayfish and 1.418 (0.424–4.740) with crayfish. Dietary composition was measured later and depends on endmembers and consumer turnover. Do not infer mediation from opposite directional means or multiply emergence by dietary fraction. The companion papers are not extra independent replicates.

A useful bookkeeping relation for terrestrial-derived assimilation is T = total assimilated source contribution × (1-p_aquatic), conditional on comparable source normalization. Total assimilated amount, predator density, prey-specific capture and mortality are not measured by the diet model. A higher aquatic fraction can coexist with higher absolute terrestrial intake. Additional script calculates posterior threshold (1-p_dark)/(1-p_light) for the total assimilation multiplier under hypothetical equal-normalization scenarios. No estimates of actual terrestrial prey mortality, pollinator-specific diet, or light × wetness on plant performance. The next decisive evidence is same-site light manipulation measuring prey-specific capture/intake, both aquatic and terrestrial prey availability, and identified floral visitors.

## Completed follow-up audit

Run https://github.com/zuizui0223/alan/actions/runs/49076081881 succeeded. Replaying the original marginal MAP indexing yields 55.739%, 56.914%, 63.513%, 58.216%, which round exactly to the four published marginal MAPs. The proper density-grid modes are 51.792%, 61.191%, 66.246%, 56.033%. This is a demonstrated marginal-summary indexing error in the shared script, not a failure of the fitted model or of the correctly computed contrast modes. See map_index_audit_20261213.csv.

Conditional terrestrial source assimilation scenarios (not capture rates): median total assimilation multiplier required for increase is 1.234 [0.828,1.838] without crayfish and 0.805 [0.432,1.674] with crayfish. Assuming unchanged total assimilation, the posterior probabilities of increased terrestrial-derived assimilation are 0.132 and 0.765 respectively; assuming 1.5-fold total assimilation, 0.855 and 0.958. Total assimilation was not measured, and the terrestrial source groups are Cicadellidae and Curculionidae rather than measured pollinators. Source proportions and total assimilation must share a valid normalization for these scenarios to apply. See conditional_terrestrial_scenarios_20261213.csv. No inference about absolute mortality or pollination is justified.
