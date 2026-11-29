# 水環境と夜間光：操作による修飾と光による環境変化を分離する

## 水分操作による効果修飾（既存2系列）

Hey et al. (2020; 10.1007/s00442-020-04679-9): 10 lamp plots, 5 per light arm, 40 pots crossed with water addition and density. Frozen biomass-unit table, one dark pot incomplete. Water addition versus natural rainfall interaction of light RR for low density 0.2945, high density 0.9370, equal-density mean log interaction -0.643765 (RRR 0.52531), additive -0.45517 g. On the 252 full-plot label permutations, two-sided sensitivity p=0.16667 for mean log interaction, p=0.18254 for additive; omitting incomplete dark plot (126 assignments) p=0.22222 and 0.21429. Density contrast of log interactions p=0.26984. Exchangeability sensitivity only: original allocation restrictions and sharp-null conditions for interactions not verified. Ambient rain is not a measured drought treatment. Low density light RR 2.974 under rain only and 0.876 with extra water; high density 1.134 and 1.063. Thus weaker positive light-associated growth under added water, not evidence that drought amplifies light damage.

Wei et al. (2023; 10.3389/fpls.2023.1263795): two urban species, three lamp plots per arm, water supply 40% vs normal. For Euonymus japonicus, directly reported ALAN reductions yield normal-water/drought light-response RRR: PhiPSII 1.2031, ETR 1.1416, net photosynthesis 1.2290. No raw plot covariance; no reconstructed interval. Rosa hybrida no significant reported interaction for these outcomes, not evidence of equivalence. No growth endpoint matching Hey. No pooled physiological/biomass interaction or formal new meta-analysis inclusion.

## Light-associated changes through soil and biotic pathways (Ecotron)

Cesarz et al. (2023; 10.1098/rstb.2022.0366, figshare collection 10.6084/m9.figshare.c.6858054). Original 36-row CSV SHA256 verified, 12 chambers with 6 high/6 low ALAN across 3 phases. Low-light reference is not zero light. Same programme as Bucher 2023; no independent-study increment. Biomass only at phases 2/3. Run 46314666214 completed successfully, job 141508709261. Ratio of chamber arithmetic means, delta-method t5 reference intervals. Repeated phase contrast preserves within-chamber pairing. Phase 1 missing biomass is not zero; pair only phases 2/3. Original field h2of is consistent with soil water content in paper but no explicit column dictionary verified, so keep label provisional. No post-treatment covariate as independent manipulation, no causal mediation. 

| Endpoint | Phase 2 high/low RR [reference 95% interval] | Phase 3 RR [interval] | Phase 2/3 RRR [interval] |
|---|---|---|---|
| Plant biomass | 0.836 [0.717,0.975] | 1.074 [0.765,1.509] | 0.778 [0.501,1.208] |
| Plant-feeding nematode density | 5.724 [1.222,26.808] | 1.278 [0.518,3.156] | 4.478 [0.911,22.003] |
| Soil basal respiration | 0.743 [0.562,0.980] | 0.923 [0.741,1.151] | 0.804 [0.592,1.093] |
| Microbial biomass | 1.054 [0.820,1.354] | 1.038 [0.886,1.215] | 1.015 [0.757,1.362] |
| h2of source field (provisional water label) | 0.729 [0.474,1.121] | 1.011 [0.778,1.313] | 0.721 [0.441,1.181] |

Relative plant-feeding nematode density response / aboveground biomass response: phase 2 6.846 [1.530,30.632], phase 3 1.190 [0.497,2.849]. Ratio of two endpoint mean responses, not nematodes per individual plant, root damage, measured feeding pressure or causal mediator. Phase-specific comparisons exploratory, nominal intervals uncorrected; repeated-phase contrasts all include 1 and no two-sided permutation sensitivity p<.05. Original paper's mixed models use full phase structure and should not be replaced by phase-wise post hoc contrasts. 

## Interpretation and gate

Water supply modification and light-associated changes in soil conditions are different causal questions. Direct water-manipulated experiments show endpoint-dependent directions; neither verifies moisture-affinity-specific effects. Ecotron temporal profiles motivate simultaneous measurement of plant water status and belowground herbivory, but do not identify the pathway. No new study or formal meta-analysis addition; main and existing evidence grades unchanged. Targeted search for additional water-by-ALAN manipulations returned mainly existing Hey/Wei. Not an exhaustive review. Reproducible outputs: hey_wei_results.json, hey_wei_replay.mjs, ecotron_phase_replay.py, ecotron_verified_results.json; prior run retained for audit. 