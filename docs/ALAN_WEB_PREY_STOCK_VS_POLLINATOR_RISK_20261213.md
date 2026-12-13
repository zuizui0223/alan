# Web prey stock is not pollinator mortality (2026-12-13)

Purpose: quantify the distinction between predator abundance, total web-retained prey stock and target-guild stock. Secondary mechanism screen; frozen plant macro result unchanged.

## Reanalysis of existing Parkinson et al. 2020 programme

Source: https://doi.org/10.1371/journal.pone.0240138; previously independently extracted unit_values.csv at database/alan_experiments/parkinson_independent/ (blob bcd72974776d1e3f46056bab525aa98eb3813f85). 20 mesocosms, ten per light arm, mean repeated measures within units. No additional independent experiment. Read the existing design audit: fish allocation not recovered, control is no added light not absolute darkness, pan traps and web stocks differ in observation windows, source-labelled aquatic totals have four inconsistencies against family sums.

Let S be mean observed spider number, W mean web-retained prey count per mesocosm. Exact accounting W_L/W_D=(S_L/S_D)*[(W_L/S_L)/(W_D/S_D)]. The second term is an aggregate stock per counted spider, not a capture rate per individual or a causal mediation effect. Joint resampling of ten mesocosms within each arm (20,000 draws; fixed LCG seed) preserves covariance between endpoints. Reproduction code decompose_stock.py; executed result stock_density_decomposition_20261213.json.

| Time window | spider ratio | web-prey stock ratio | aggregate stock/spider ratio | approximate bootstrap 95% interval for aggregate stock/spider ratio |
|---|---:|---:|---:|---|
| Three-date means | 2.014 | 2.399 | 1.191 | 0.805–1.839 |
| Final date | 2.044 | 2.953 | 1.445 | 0.636–3.481 |

All leave-one-unit-out aggregate stock/spider ratios exceed one but bootstrap intervals span one. Equal-unit mean of the individual mesocosm stock/spider ratio yields 1.241 (0.806–1.995) for three dates. Neither estimator proves improved individual capture efficiency; the final equal-unit ratio even crosses one under one leave-one-out analysis.

## Target-guild non-identification

If target prey share among retained web items is q, target stock ratio = total stock ratio times q_L/q_D, assuming a positive dark target share. Three-date increase requires q_L/q_D > 0.416887; a sufficiently strong compositional dilution can reverse the total increase. This is algebra, not an estimate of mortality.

Actual separate overnight pan-catch totals: dark aquatic 247, terrestrial 47; lit aquatic 1637, terrestrial 61. Terrestrial share 15.986% dark versus 3.592% lit; share ratio 0.224720. **Hypothetical** equal pan and web composition within light arm would yield terrestrial web-stock ratio 0.5390 across three dates, 0.6636 final date. The actual web composition was not recorded, sampling windows differ, and pan counts do not represent an unbiased prey supply measure. Do not claim a terrestrial decline or infer preferences from this counterexample. These data show why increased total prey does not identify the direction for terrestrial insects. Data and calculated scenario: pan_composition_counterexample_20261213.json.

## Independent context (published summary, not newly extracted raw data)

Gomes 2020 https://doi.org/10.7717/peerj.8808: one bridge across Loire, alternating lit/unlit panels; 44 panels/arm for active spiders, 26 lit and 27 unlit webs for prey, separate sampling frames. Reported means 10.1 vs 14 spiders per panel, 39.2 vs 7.78 prey per web. Visual identifications all Chironomidae; no microscopic taxonomic confirmation for every item. A product of separate means gives an illustrative 3.635-fold proxy only under representativeness assumptions; NOT an observed panel total or independent causal estimate. Previously listed in yuen_predation/README_ja.md; no new independent series. Public ZIP located at https://pmc.ncbi.nlm.nih.gov/articles/instance/7083158/bin/peerj-08-8808-s001.zip but web access returned a browser challenge; raw file not reanalysed here.

Yuen & Bonebrake 2017 https://doi.org/10.7717/peerj.4070: 6 Hong Kong sites, 21 webs, 163 h; actual moth feeding 4 lit vs 6 unlit, 84.5 vs 78.5 web-hours. Pooled rate ratio 0.619 (descriptive; site-matched differences in yuen_predation/site_contrasts.csv). Arrival-conditioned ratio (4/3056)/(6/2319)=0.506. Small counts, no confirmed water-edge location, actual floral visits unobserved. Contrasts with increased total web stock elsewhere are not a formal prey-origin interaction; different species and study designs.

Willmott et al. 2019 https://doi.org/10.1111/eth.12852: field web capture increases under LED, prior project review notes that moths were observed nearby but none captured. Retain endpoint distinction and existing evidence status.

## Decision

Retain resource redistribution and taxon-specific prey interception as mechanism candidates. Do not label the spider pathway a demonstrated ALAN-induced pollinator mortality mechanism. Next prioritize direct matched light/dark observations with predator exposure, prey identity, new capture events and flower visitation recorded together, or alternative-pollinator functional loss where data exist. The current results are additional source-level decomposition and a partial-identification check, not a new meta-analysis or wet-vs-dry effect.
