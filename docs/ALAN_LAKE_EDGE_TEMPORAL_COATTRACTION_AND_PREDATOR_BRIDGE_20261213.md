# Temporal co-attraction at a lake edge and the predator bridge (2026-12-13)

Exploratory mechanism screening; main wet-habitat result unchanged. No demonstrated pollinator mortality, predation mediation, or wet-versus-dry interaction.

## Executed source-backed reanalysis

Reinhard et al. 2026, Communications Biology, published 2026-09-21, https://doi.org/10.1038/s42003-026-10979-2, source https://doi.org/10.6084/m9.figshare.29436527.v1.
Workflow https://github.com/zuizui0223/alan/actions/runs/49070880135; script ../database/alan_experiments/reinhard2026_sources/temporal_overlap.py; frozen result ../database/alan_experiments/reinhard2026_sources/temporal_overlap_20261213.json (commit e08d66ba24df5aff500018dd11770447b7908b34).

Checksums verified. 337 UV ground-trap events, 293 road-light events, unique date x trap x time-bin keys, exact agreement between aggregated long data and wide taxon counts. Totals reproduce paper: 12828 UV, 1198 HPS, 511 shielded LED. All 630 derived date3 strings disagree with the original YYMMDD date interpreted as actual calendar date. Do not use date3, derived sunrise/sunset or the year/month/day auxiliary fields as actual dates without correction. This analysis uses only original date key and nominal time intervals (four 2h bins and one 2.5h bin). No dark control. Treatments combine source spectrum, shielding geometry and location; six luminaires are not 293 independent treatment allocations.

Define r_gi = counts_gi / (sampled trap-events_i * nominal hours_i); p_gi = r_gi / sum_i r_gi. Equal-bin normalized rate shape, NOT the fraction of natural activity or integrated hourly activity. Overlap O=sum min(p_gi,p_hi). ETM=Ephemeroptera+Trichoptera+Megaloptera as aquatic-immature order proxy. Nematocera includes terrestrial-origin taxa; not classified as all aquatic. Lepidoptera not verified pollen transport.

| light | all events | full trap-nights | ETM x Lep pooled O | full-night pooled O | median within trap-night O | both-positive full trap-nights |
|---|---:|---:|---:|---:|---:|---:|
| UV |337|61|.840|.848|.726|49|
| HPS |157|17|.658|.663|0|12|
| shielded LED |136|9|.429|.423|1|1|

Sparse road-light Lepidoptera counts (30 HPS, 8 LED) make within-night overlap highly unstable: zero HPS median is NOT evidence for true temporal segregation; the sole LED full trap-night with both guilds detected cannot estimate an LED-HPS overlap contrast. UV overlap by taxon: Ephemeroptera .658 pooled/.484 conditional trap-night median; Trichoptera .857/.718; Nematocera .874/.700. Different positive subsets; no formal between-taxon test. Report the scale distinction, not causal overlap change.

Matched road-light date x interval (59 cells over 13 dates), per-arm mean trap-hour counts, equal interval means within date and then equal date means: LED/HPS ratio all insects .513, ETM .520, Nematocera .310, Lepidoptera .441. Raw counts yield all insects .427, ETM .443, Nematocera .277, Lepidoptera .267. Effort correction matters; descriptive only. At 21:30-23:30 matched dates (12), LED/HPS all .336, ETM .349, Nematocera .103, Lepidoptera .267. No hour-specific predator data or plant visitation.

## New independent evidence on the predator side (targeted literature screen; not raw-data reanalysis)

- Metcalfe et al. 2023, https://doi.org/10.1002/jwmg.22414. Colorado River 410 sites, 611 nights, 1428 sampling events, 71 insect taxa and 19 bat species; bat activity positively associated particularly with aquatic Diptera. Dusk light traps, acoustic activity, observational; not actual feeding events and not an ALAN treatment. Strong candidate for independent prey-predator bridge, source data not retrieved in this step.
- Fukui et al. 2006, https://doi.org/10.1111/j.1365-2656.2006.01146.x. Stream-cover manipulation, lower bat foraging activity in spring, no clear reach difference in summer when terrestrial insect abundance rises. Supports season-dependent aquatic resource subsidy, not ALAN or pollinator-specific predation; reach-level replication limited.
- Salvarina et al. 2018, https://doi.org/10.1002/ece3.3943. Three lakes with simultaneous whole-night acoustic bat activity and emergence collections, weak/variable associations; hourly bat activity, insects collected for whole nights (not same hourly emergence bins). Important counterexample.
- Russo et al. 2019, https://pubmed.ncbi.nlm.nih.gov/31284209/. River lighting raises small Diptera catches, but overall bat activity declines, mostly driven by Myotis daubentonii, while some opportunists increase. More light-attracted prey does not universally mean more predators.
- 2024 pipistrelle/prey activity study https://doi.org/10.1016/j.scitotenv.2024.173699. Reported all-night activity under artificial light, especially white, and red-light mitigation. Verify raw design and geography before synthesis.
- Uno 2016 https://doi.org/10.1002/ecy.1552. Temporally limited mayfly emergence and spider growth respond to stream thermal heterogeneity; no ALAN. Distinguish seasonal subsidy persistence from within-night overlap.
- Ivkovic et al. 2013 https://doi.org/10.1002/iroh.201301483. 8h emergence intervals, most focal taxa emerged afternoon, only Hydropsyche saxonica/instabilis nocturnally. Counterexample to universal nocturnal emergence. Manfrin et al. 2025 https://doi.org/10.1007/s00027-025-01161-7: emission trap total lower, flying adults concentrated; data available on request. Existing Manfrin and Parkinson programmes not counted again.

## Mechanism and discriminating tests

Candidate: a time-varying resource subsidy alters predator activity and/or diet switching at times when terrestrial flower visitors are active. The sign of risk can be positive (numerical or behavioural aggregation, shared predator) or negative (alternative prey dilution). To distinguish them, need taxon-specific availability, predator activity and actual diet or attack rates from the same place and time, plus flower visits or pollen endpoints. A normalized shape overlap is not exposure amount, predator abundance, diet or attack probability. Next data priority is the 2023 Colorado River dataset and the 2024 pipistrelle experiment, plus plant-level flower visitation time bins. No new macro causal claim.
