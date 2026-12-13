# Water-edge prey supply versus predator diet; nocturnal pollination function (2026-12-13)

Exploratory follow-up to [previous screen](ALAN_AQUATIC_SUBSIDY_POLLINATOR_PREDATION_EXPLORATION_20261213.md). No primary manuscript change. This is a reproducible re-aggregation of published appendix values, NOT a raw-data refit or a meta-analysis. External binary data could not be downloaded in current runtime (DNS/network failure; Dryad file-stream and Figshare API inaccessible through web retrieval). PDF text and full results were retrieved; screenshot calls were attempted but returned no rendered page. Independently cross-checked the SIAR numbers against Manfrin's dissertation appendix S13. Data were transcribed below; rounding is the source precision.

## Manfrin et al. 2018 (Oikos)

DOI https://doi.org/10.1111/oik.04696 ; original isotope data https://doi.org/10.5061/dryad.3hf58 ; accepted manuscript https://qmro.qmul.ac.uk/xmlui/bitstream/handle/123456789/34664/Manfrin%20Dietary%20changes%20in%20predators%20and%20scavengers%20in%20a%20nocturnally%20illuminated%20riparian%20ecosystem%202018%20Accepted.pdf?sequence=1 ; dissertation https://refubium.fu-berlin.de/handle/fub188/12779.

**Season correction**: Wiley abstract says spring for the 21% to 34% aquatic-diet change, but Table A2, body discussion, Dryad and dissertation Appendix S13 all place this in summer. The 21 to 34 values are posterior modes; means are 21 to 35. Use Table A2 for season and endpoint. Accepted manuscript abstract also inconsistently labels a spring terrestrial shift as summer; rely on Table A2/body.

Design: one lit site and one unlit site, each 60 x 40 m, adjacent to a German agricultural ditch. Trap and consumer samples are subsamples. Seasonal contrasts and taxa are not independent lighting assignments. Consumers are selected from taxa showing community responses in the companion programme. Opiliones are different/mixed species in different seasons; not a repeated single-species trajectory.

Table A2, aquatic carbon proportion: lit-minus-dark differences in percentage points; separate marginal 95% credible intervals are not an interval for the contrast.

| consumer | season | dark mean | lit mean | mean diff pp | dark mode | lit mode | mode diff pp | dark 95% CrI | lit 95% CrI |
|---|---|---:|---:|---:|---:|---:|---:|---|---|
| Pachygnatha clercki | spring | 0.29 | 0.26 | -3 | 0.30 | 0.26 | -4 | 0.23–0.34 | 0.21–0.31 |
| Pachygnatha clercki | summer | 0.21 | 0.35 | 14 | 0.21 | 0.34 | 13 | 0.16–0.27 | 0.27–0.43 |
| Pachygnatha clercki | autumn | 0.34 | 0.33 | -1 | 0.33 | 0.33 | 0 | 0.28–0.39 | 0.26–0.39 |
| Pardosa prativaga | spring | 0.31 | 0.23 | -8 | 0.32 | 0.23 | -9 | 0.25–0.37 | 0.18–0.28 |
| Pardosa prativaga | summer | 0.25 | 0.24 | -1 | 0.24 | 0.23 | -1 | 0.19–0.31 | 0.17–0.31 |
| Pardosa prativaga | autumn | 0.32 | 0.27 | -5 | 0.33 | 0.28 | -5 | 0.27–0.38 | 0.21–0.34 |
| Opiliones | spring | 0.32 | 0.28 | -4 | 0.32 | 0.28 | -4 | 0.23–0.42 | 0.21–0.35 |
| Opiliones | summer | 0.21 | 0.20 | -1 | 0.20 | 0.20 | 0 | 0.12–0.30 | 0.10–0.31 |
| Opiliones | autumn | 0.31 | 0.26 | -5 | 0.32 | 0.25 | -7 | 0.23–0.39 | 0.14–0.37 |

8/9 mean contrasts negative, 1 positive; mode sensitivity 6 negative, 2 zero, 1 positive. Restricting to magnitude >=3 pp gives 5 negative and 1 positive for means; 5 negative and 1 positive for modes. These are descriptive sign counts of rounded values, not a binomial test or independent replication.

Table A3 (2013), airborne trap capture rate per hour of operation (arithmetic mean), aquatic and terrestrial adult insects; aquatic % is the separately reported mean of proportions and not the ratio of the two group mean CPUEs.

| season | aquatic dark | aquatic lit | aquatic fold | terrestrial dark | terrestrial lit | terrestrial fold | aquatic % dark | aquatic % lit |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| spring | 0.44 | 10.3 | 23.41 | 0.12 | 1.73 | 14.42 | 72 | 85 |
| summer | 0.87 | 281.69 | 323.78 | 0.75 | 35.26 | 47.01 | 49 | 64 |
| autumn | 0.09 | 1.24 | 13.78 | 0.17 | 0.73 | 4.29 | 26 | 60 |

Both prey categories increase at the illuminated site, and the mean aquatic fraction of trap captures increases in all three seasons. Aquatic diet fraction nevertheless mostly declines. This is evidence of a mismatch between available airborne catches and inferred assimilated carbon, not availability-adjusted preference or mortality: CPUE is not biomass and does not measure each consumer's accessible prey, ground prey, time activity or prey size. No independent treatment-effect variance, correlation test or mediation inference.

Companion Manfrin et al. 2017 https://doi.org/10.3389/fenvs.2017.00061 (same programme): lit-site activity-density increases in P. clercki and Opiliones during chronic comparison and both day/night periods, while other predator taxa show decreases. Pitfall CPUE is activity-density, not absolute abundance; do not multiply by isotope fractions to infer predation. The shared programme nevertheless documents heterogeneous responses of both predator activity and diet. No moth-specific diet link from these isotopes.

## Teng et al. 2024: wetland pollen function bridge

DOI https://doi.org/10.1016/j.gecco.2024.e02798 ; original data and R scripts https://doi.org/10.6084/m9.figshare.23004563 . Companion same 2018 Dajiuhu wetland survey https://doi.org/10.3389/fpls.2024.1464970 (Table 2 and section 3.1). Treat as one community programme, not two replications. This is a day/night exclusion study, NOT an ALAN manipulation.

Day network 41 plants, 115 pollinator taxa, 582 documented links; night pollen network 18 plants, 46 pollinator taxa, 96 links. Combined 665 links, 13 overlap. Thus 83/96=86.46% of night links not recorded by day methods; 83/665=12.48% of combined links are night-only documented links. All 41 combined plant species already occurred in the day network; 38/46 night pollinator taxa not in day network. Day includes visitation+pollen, night primarily light-trap pollen (sampling asymmetry, not proof of exclusive activity or actual pollination). The article abstract reports 154 pollinators, but Table 2 reports 153; 115+46-8=153. Preserve discrepancy; no invented species.

Teng et al. GECCO Results 3.2: nine dominant plants in four treatments (autogamy/control/day/night); measured conspecific stigma pollen deposition and germination, not seed set or fitness. Two classified by authors as autogamous (Polygonum nepalense, Sanguisorba officinalis), four day-favoured (Trifolium pratense, T. repens, Clinopodium repens, Geranium rosth ornii as rendered in PDF; verify name before matching), three 24-h (Anaphalis aureopunctata, Erigeron annuus, Inula hupehensis; day vs night differences not significant, NOT equivalence). Inula hupehensis germination rate higher at night (t=2.2, df=87, p=.03, published unadjusted species-specific statistic). Three 24-h plant categories suggest potentially consequential night channel in some wetland species; cannot infer vulnerability for all wetland plants or classify them as exclusively nocturnally dependent. No dry-site comparison. Underlying binary network and stigma data not retrieved.

## Mechanism consequences

Aquatic subsidy alone cannot determine pollinator exposure. Separate capture concentration, consumer activity/density, accessible prey composition, pollinator-specific attack probability and pollen function. A night pollination channel may matter even if all focal plant taxa receive day visitors. Next direct endpoint target: species-level nocturnal pollen deposition/germination from Teng and availability-adjusted prey identity at lit/dark sites; require independent exposure replication and a water/dry comparison before inferring water-specific ALAN susceptibility. Keep all negative/null and mixed results in the ledger.

Arithmetic replays: each fold is lit CPUE / dark CPUE. Each diet percentage-point change is 100*(lit - dark). Link counts from companion network are set arithmetic: intersection=582+96-665=13, night-only=96-13=83. No new raw-data model or causal mediation fitted.
