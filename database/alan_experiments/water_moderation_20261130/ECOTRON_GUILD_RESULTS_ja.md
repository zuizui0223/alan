# Ecotron: specificity of the plant-feeding nematode response

Completed [run 46315504179](https://github.com/zuizui0223/alan/actions/runs/46315504179), job 141511356585, head 5282c7d360845462912e6b6a7118f2fda6efa9e2. Original Cesarz et al. (2023; DOI 10.1098/rstb.2022.0366) 36 rows, 12 chambers (high/low ALAN 6/6), 3 phases, fixed original CSV SHA256 6fb6269122e721316e7e67c0c7f61dd6a606b3a8b946f33c727d48a471a0f18c. The low-ALAN arm is not uniformly unlit. Same physical programme as Bucher 2023. No new independent experiment.

## Guild specificity
Ratios of arithmetic means, delta method preserving within-chamber endpoint covariance, reference t5 intervals. Nonplant = total density minus plant-feeding density. Absolute total minus sum of functional categories differs by at most 0.004 density units, relative discrepancy <=1%; use total minus PF as specified, do not assume exact closure of reported categories.
| Endpoint | Phase 1 RR [reference 95% interval] | Phase 2 | Phase 3 |
|---|---|---|---|
|total nematodes|0.615 [0.223, 1.696]|0.893 [0.374, 2.134]|1.114 [0.460, 2.698]|
|plant feeders|1.469 [0.542, 3.978]|5.724 [1.222, 26.808]|1.278 [0.518, 3.156]|
|non-plant feeders|0.565 [0.200, 1.595]|0.774 [0.335, 1.785]|1.073 [0.366, 3.143]|
|bacterial feeders|0.589 [0.202, 1.715]|0.654 [0.263, 1.628]|1.060 [0.294, 3.814]|
|fungal feeders|0.681 [0.281, 1.651]|2.419 [0.586, 9.983]|1.440 [0.393, 5.281]|
|omnivores + predators|0.178 [0.022, 1.411]|1.267 [0.258, 6.215]|0.726 [0.334, 1.578]|
|plant/non-plant ratio of RRs|2.602 [1.059, 6.394]|7.399 [1.337, 40.944]|1.191 [0.320, 4.441]|

Phase 2 plant-feeding density response relative to non-plant feeders = 7.399 [1.337,40.944], exchangeability p=.0303 across 924 label reallocations. Remove one chamber per arm in all 36 combinations, range 2.446–10.919. Average per-chamber plant feeder share 12.591% vs 4.078%, difference +8.513 pp [-3.177,20.202], exchange p=.0433. Different estimand from ratio of mean densities. Phase 2 plant-vs-bacterial 8.751 [1.270,60.278]; plant-vs-fungal 2.366 [0.816,6.863]; plant-vs-omnivore/predator 4.519 [0.551,37.080]. Absolute plant-feeding density RR 5.724, but total RR .893, nonplant .774; not a general increase of all nematodes.

## Temporal specificity
Same chambers, 4 endpoint means, covariance-preserving contrast of relative response in phase 2 versus phase 3. 
| Contrast | Ratio [reference 95% interval] | label exchange p | leave-one-each range |
|---|---|---:|---|
|plant_vs_nonplant|6.210 [1.026, 37.596]|0.071|2.275–11.328|
|plant_vs_BF_g|7.256 [0.984, 53.482]|0.082|2.350–14.344|
|plant_vs_HF_g|2.666 [0.500, 14.209]|0.214|1.450–5.940|
|plant_vs_OM_PR_g|2.568 [0.431, 15.310]|0.485|0.847–4.292|
|plant_vs_plant.biomass|5.755 [1.495, 22.146]|0.024|2.679–9.277|

The plant feeder / plant biomass response ratio decreases across phases (phase 2 relative to phase 3 RRR 5.755 [1.495,22.146], exchange p=.02381). This compares responses of two measured endpoints, NOT root herbivore burden per gram root, attack rate, or causal effect on biomass. Multiplicity: for three phase-specific plant/nonplant contrasts, Holm-adjusted exchange p = 0.091 for phase 2. For five temporal contrasts, Holm-adjusted exchange p = 0.119 for plant-vs-biomass. Neither meets .05. These two illustrative families are not an exhaustive correction for exploratory work. Chamber label exchange is a sensitivity conditional on exchangeability, not a verified original randomization or weak-null interaction test. Leave-one-each estimates show sign stability, not independent experiments.

Descriptive intensity slopes for phase 2 per log10(lux+0.01): plant feeders +1.808, nonplant -2.505, plant feeder share +4.721 pp, biomass -62.235 source biomass units. All respective leave-one chamber slopes retain sign. Intensity is not a new independent replication and offset choice affects scale.

## Water variable / source scope
Primary full text obtained through Europe PMC, soil water content effect ALAN p=.031 (published Table 1), no significant phase-2 posthoc high/low difference reported. The paper describes moisture determination as part of the soil microbial measurements. Supplement collection 10.6084/m9.figshare.c.6858054 lists data 24218262 and figures/tables 24218259. No explicit dictionary matching column h2of to soil water content was located in the material retrieved here. Keep h2of label provisional, do not reinterpret its numeric values as water percent. Water content is not independently manipulated in this programme. No measured feeding rate, root damage, host identity or species-specific wet-affinity response for nematodes. Thus this supports a candidate pathway of disproportionate plant-feeder response under ALAN at one phase, not a causal mechanism for macro wet-species decline. No formal synthesis additions or main changes. Exact outputs in ecotron_guild_verified.json and code ecotron_guild_replay.py.
