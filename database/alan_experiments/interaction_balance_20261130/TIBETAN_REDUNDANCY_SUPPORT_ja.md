# Same-site visitor-code redundancy and seed production: source and support audit

Verified [run 46525406130](https://github.com/zuizui0223/alan/actions/runs/46525406130), source job 142224974398, redundancy job 142224974833, head ca8c5b84c574a6bdca93958b9c0e3a383361d70d. Prior 17-site recovery was not relaxed. All 38 plant-code x site cells retained for support audit; 30 positive visits, 28 >=2, 26 >=5, 22 >=10, 18 >=20. Exact casefolded plant code not a verified scientific name; no inference of honey-bee column identity. Original Figshare v1 (10.6084/m9.figshare.23685879.v1) older seed file and 48-network ZIP identical to prior v2 bytes. v1 qinghai2021.R differs in hash (b07302b65a448d0eb4fddd4d4ec6712f8afd568042b5e1233e1a6d8513a0b2f5). The bounded automated text search in v1 script did not find the targeted mapping lines; not a comprehensive human inspection or proof that all mappings are absent. No further site recovery or taxonomy mapping.

For each observed plant-site code, calculate maximum visitor-code proportion, Hill2 inverse concentration, two-draw collision without replacement and expected richness rarefied to 5/10/20 visits. Code count is not species count; richness/concentration is structural, not functional redundancy. No zero-visit imputation. Fit seed/fruit means normalized by mean within plant-code/year/MFC stratum, equal stratum weights, with total visits log1p and concentration measure and optionally community honey-bee share. Both proximity arms required within a stratum; strict requires >=2 sites per arm. Apiary cluster t-reference intervals, sparse design, exploratory, not causal. Exact site network totals sensitivity yields identical fitted support as all-site. 

| Predictor | Cells | Sites | Apiary groups | Seed model v+z [reference interval] | Seed model v+z+h [reference interval] |
|---|---:|---:|---:|---|---|
|top_share|12|10|6|0.699 [-2.453, 3.850]|-0.555 [-3.571, 2.460]|
|hill2|12|10|6|-0.046 [-0.948, 0.856]|0.251 [-0.418, 0.920]|
|collision|12|10|6|0.648 [-1.317, 2.614]|-0.064 [-2.321, 2.194]|
|rich5|11|9|6|-0.395 [-1.766, 0.976]|-0.021 [-1.122, 1.080]|
|rich10|10|8|5|-0.261 [-1.309, 0.788]|-0.053 [-1.098, 0.992]|
|rich20|6|6|5|not estimated|not estimated|

All concentration / rarefied richness coefficients for both endpoints in the two multivariable models have intervals including zero. No strict cohort remained after visit minimum and matched support; rare20 loose model also stops (6 cells). A few exploratory community honey-share associations with fruit set have nominal intervals below zero; these are not concentration effects, independent replications or confirmed results. They contrast with earlier positive estimates on looser support; do not select the favorable coefficient. No extrapolation to ALAN-specific functional compensation. The observational Tibetan extension is held here due to insufficient same-site replication and unresolved taxonomic keys. Return to direct ALAN experimental network redistribution. Main and formal effect catalogue unchanged.
