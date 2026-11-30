# チベット高原：訪花ネットワークと繁殖の共通支持監査

## データと実行
Wang et al. (2024), Nature Communications 15:8164, DOI 10.1038/s41467-024-52465-5. Public CC BY 4.0 Figshare 10.6084/m9.figshare.24564775.v1. All four used source SHA256 verified against prior acquisition manifest. Key audit successful [run 46444657660](https://github.com/zuizui0223/alan/actions/runs/46444657660), figshare job 141938702695. Stage replay successful [run 46445032270](https://github.com/zuizui0223/alan/actions/runs/46445032270), job 141940061108, head 16fdc7a8942673efbcedcdd96e4a2440dd94100e. This is an observational honey-bee proximity comparison, not ALAN treatment, not same individuals as Lu.

48 network site filenames match bees.csv codes 48/48. 118 unique casefolded plant code labels (not 118 verified species; paper reports 104 species). Network total 74,911 versus site metadata 74,593: 44/48 exactly match. Four discrepancies HSW +40, TET +101, TETC +19, XGL +158. Retain original totals and separate exact-total site sensitivity. H1 candidate honey-bee column matches hbeevisits 41/48, MAE 4.438, maximum discrepancy 105; no column matches all 48, no published taxonomy key recovered. Do not identify Apis from prefix or numerically best column. No guild-specific honey-bee or moth/fly estimate from these matrices.

Seed file 11,749 flower outcome records, all nonmissing, 1,292 fruitset=0 and seed=0, 10,457 fruitset=1 all seed>=1. 21 species codes. Paper reports 877 plant individuals; file plants labels only 147 globally, 1299 species-plant keys and 3124 year-species-distance-MFC-plant keys. These do not reconstruct 877 independent individuals; no site code in any seed column. No site linkage or site/individual-level inference. 17/21 seed codes have case-insensitive exact code overlap with network, 4 unmatched (BHZ,GSM,XMC,ZC); no full binomial verification, no fuzzy prefix mappings. 

## Reproductive stage decomposition
Within species×year×MFC, require both Close and Far. Flower-weighted means: seed per observed flower = fruitset proportion × seed per successful fruit. 32 strata/19 codes. Geometric mean of strata log ratios within code. No imputed observations, no sampling CI or significance claim. 10/19 fruit-set increase; 10/19 seed increase; 2/19 opposite fruit-set versus final-seed directions. Exact identity max error 4.440892098500626e-16. Example JYTW fruit RR 1.499, conditional seed RR 0.220, seed RR 0.330. These are raw plant-code-level averages, not published model coefficients. Reused plant label aggregation as *grouping sensitivity only*: 32 strata/19 codes, seed direction changed for 0 codes (none); not true plant-equal estimator.

## Provisional shared group comparison
Match casefolded plant code/year/MFC/distance, require >=2 network sites per arm in each stratum, no assignment of zero for unlisted plant-site rows. Network visits average per listed site; seed data are separate samples in same group, no site linkage. Same seed strata used in joint comparison. Preserve zero and undefined ratios. All sites: 11 matched strata/7 codes, 5 codes with positive finite total visit ratios on all their joint strata. Exact-total sensitivity: 9 strata, 5 finite code contrasts. Nonpositive ratios preclude geometric log aggregation; no pseudocount. All finite outcomes shown:
| Code | All-site visit RR | All-site seed RR | Exact-total visit RR | Exact-total seed RR |
|---|---:|---:|---:|---:|
|cmx|14.325|0.787|14.325|0.787|
|gwh|0.380|1.436|0.380|1.436|
|hhjd|0.360|1.066|0.360|1.066|
|mhxr|3.937|0.820|10.727|1.193|
|zj|0.472|1.411|0.428|1.411|

All-site 5/5 opposite directions; 2 more visits/fewer seeds; descriptive Spearman -0.7. Exact-total 4/5 opposite; 1 more visits/fewer seeds; Spearman -0.4. Same code can have different support strata after restriction; do not compare as paired model changes. Counts are based on five selected common-support codes, not independent experiments nor an estimate of the general frequency of functional mismatch. No per-flower visitation rate, flower availability, same-site reproduction, causal mediation or measured per-visit efficacy. Cannot attribute response to honey-bee replacement. 

## Publisher supplement access
Earlier bulk Europe PMC route failed HTTP500. Individual publisher URLs (run 46444657660 publisher job 141938703822) all returned HTTP200 with identical SHA256 32ed63159c77e21ee19ca1b9aa3213ccf0218eb59539560b132a8e68ef0e18ea. It parsed as a one-page PDF, no target tables; spreadsheet/ZIP parsing failed. This is not recovered supplement; prior format flag on PDF insufficient to verify identity. No Table 9, taxonomic key, single-visit individual data, source archive or site link obtained. Do not retry same payload without different official access information. Original paper's reported 4 species single-visit experiment remains separate. 

## Decision
Regional data reinforce the need to distinguish aggregate visit and reproductive responses, not a confirmed ALAN-specific or wet-plant mechanism. The appropriate next target is published site/plant ID crosswalk or independently measured pollen deposition and visit rates on same plants, with shared physical sampling units. No new ALAN independent experiment, formal meta admission, or main change. Reproduce with tibetan_network_seed_source_replay.py and tibetan_species_stage_replay.py. Saved source metadata and actual output summaries; no human double extraction.
