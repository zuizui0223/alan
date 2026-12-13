# Nocturnal fly taxon sensitivity and aquatic diel activity (2026-12-13)

Exploratory follow-up, not a new ALAN treatment or mediation analysis. Main wet-affinity result unchanged. Input: database/alan_experiments/teng_sources/network_compensation_20261213.json, source SHA256 and executed workflow in that file; six plants with detected night links and pollen-access data from one programme. Day matrix discrepancy remains unresolved; no day-night overlap measure used.

## Single-taxon and family sensitivity (executed)

| Plant | Family | Open-day germinated pollen gap (%) | All Diptera weight (%) | Peleteria varia weight (%) | Remaining Diptera (% original denominator) |
|---|---|---:|---:|---:|---:|
| Anaphalis aureopunctata | Asteraceae |38.78|25.00|25.00|0|
| Clinopodium repens | Lamiaceae |12.17|0|0|0|
| Erigeron annuus | Asteraceae |40.03|18.52|18.52|0|
| Inula hupehensis | Asteraceae |43.92|19.05|11.90|7.14|
| Trifolium pratense | Fabaceae |16.99|0|0|0|
| Trifolium repens | Fabaceae |14.39|10.71|0|10.71|

Spearman correlations across six plants, row-mean germinated-pollen gap and (second column) equal-ID sensitivity excluding two inconsistent rows:
- All Diptera weighted share: .724714 / .637748.
- P. varia weighted share: .698253 / .698253.
- Remaining Diptera / original denominator: .067612 / -.169031.
- Remaining Diptera / denominator excluding P. varia: same rank coefficients.
- Remaining Diptera binary degree share excluding P. varia: .338062 / .169031.
- Strict aquatic immature order (ETPM) share: .130931 / .130931; only one positive plant (Anaphalis, Eubasilissa sp. A). No inference of absence.
- Within Asteraceae three plants: all Diptera share rho -.5; after excluding Asteraceae n=3 rho 0. No significance test, independent replication or phylogenetic model. P. varia presence coincides exactly with Asteraceae; post hoc candidate, no identifiable independent taxon effect. The night matrix uses light-trap pollen and its weights are not functional pollen flux.

Reproduction: load plant_join from JSON, filter night_degree>0; sum night_taxa weights for order Diptera, and separately pollinator exactly Peleteria varia; divide by total night weights; subtract focal weight for remaining shares. Rank vectors with average ties; compute Pearson correlation of ranks. For sensitivity use sensitivity_gap rather than night_exclusion_germination_gap. Family grouping is explicit in table. No causal removal simulation.

## Mechanistic literature

- Lu 2026 https://doi.org/10.1002/ece3.74368 Results 3.1: +179.6% nighttime Diptera visitation, driven by typically diurnal Tachinidae, Sarcophagidae and Syrphidae (Table S3). This is night visitation, not daytime compensation or species-specific response. No actual parasitism or aquatic origin identified. Prior source audit notes repeated session issues; retain published result as reported, not independently refit.
- Stireman & Cerretti 2026 https://doi.org/10.1111/eea.70185: review of adult tachinid floral services, importance at high elevations and compound inflorescences. Species-specific pollen delivery and P. varia host not verified. Published literature search yielded no confirmed host linking P. varia to focal moths. Do not assign host from another species in genus.
- Asarkina porcina prey Aphididae in Japan (Nawa 1917a, secondary catalogue https://www.syrphidae.com/relationships.php); no aquatic larval inference or verified ALAN effect.
- Dietenberger et al. 2025 https://doi.org/10.1038/s41598-025-88111-3: shielded lighting reduces attraction of parasitoid wasps; possible host-parasitoid links, not measured parasitism. Sanders et al. 2018 https://pubmed.ncbi.nlm.nih.gov/30057304/: experimental aphid parasitoid attack rate approximately doubles at low light, weakens at stronger light. Not wetland, pollinator hosts or tachinid effect. Opposite ecological signs retained.
- Wong & Didham 2024 https://doi.org/10.1038/s41467-024-47645-2: 331 day/night abundance comparisons in 78 studies; published habitat-specific nocturnal/diurnal ratio and 95% CI: river 3.425 [1.477,7.941], stream 2.153 [1.344,3.450], grassland/savanna .248 [.097,.629], forest .882 [.559,1.393]. Aquatic ecosystem term retained with taxonomic group, max temperature and mean precipitation in best multiple-moderator model (marginal R2=.34). Sky luminance single-moderator model did not outperform intercept-only. Data https://doi.org/10.6084/m9.figshare.24164652. Water-associated nocturnal insect activity is a credible susceptibility mechanism, but these are mostly aquatic insect counts, not adjacent-plant pollinator-specific activity, and not ALAN manipulation.

## Independent plant-level test

Kendall & Nicholson 2025 https://doi.org/10.1111/ele.70036: 135 studies, 139 plants, 1094 effect sizes (400 night/day,342 day/open,352 night/open); no overall day-night difference, about 90% of studied species similar pollination success across periods. Data https://doi.org/10.6084/m9.figshare.26004538.v1; public author repository https://github.com/liamkendall/bumble-bat/tree/1945b7c114ad87000608ce6018d0280001c04ef1. Initial exact trait-name join to ALAN wet cohort found only Rubus chamaemorus (reference; EIV 7.5); need full source EIV Europe rather than restricted cohort. New source screen database/alan_experiments/diel_global_sources/screen.py: strict unique arm matches, fruit/seed outcomes separate, species equal weighting, no imputation; published SMD meta-analysis not reproduced by this descriptive check. Workflow .github/workflows/alan-diel-global-moisture-screen.yml. Source availability and result must be checked before claiming completion. No evidence yet that wet plants rely more on nocturnal pollinators. Next prioritize independent habitat comparison rather than extending single-wetland post hoc taxon finding.