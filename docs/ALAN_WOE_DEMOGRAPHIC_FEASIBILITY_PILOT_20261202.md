# Evidence-weighted mechanism hypotheses and demographic feasibility: pilot

2026-12-02. Based on main 23f35623462287c686cfb878bffab94318a5696a and its Dec 1 audit of PR #101/#100. This is a retrospective pilot, not a preregistered systematic assessment, new primary extraction, or a test of mediation. Main results remain fixed.

## 1. Target and scoring rules

Target: the overrepresentation of moisture-associated plants among increasing-light record-decline candidates (158 candidates, 1,419 references, adjusted moisture difference +0.534, approximate 95% interval 0.158–0.910). This is not an estimated population decline, and 7/12 regions had positive differences. Comparisons against other declining species were weaker. No single mechanism has been identified.

Adapted from US EPA CADDIS (https://www.epa.gov/caddis/summary-tables-types-evidence; https://www.epa.gov/caddis/about-scoring-evidence). Separate evidence for existence of a local process from evidence that it explains the moisture selectivity at macro sites. S = direct local support; M = mixed, indirect, or limited; X = a tested prediction was not supported (not decisive refutation); NE = insufficient. No additive scores, causal rank, or automatic votes across dependent endpoints. Dose means an actual intensity gradient, not light colour or a binary treatment; related colour responses are recorded separately. Temporal order refers to same macro sites, not assignment preceding response in a separate experiment. A high local score does not imply a high target-specific score.

| Candidate | Local magnitude | Consistency | Moisture specificity | Dose | Macro temporal order | Manipulation | Plausibility |
|---|---|---|---|---|---|---|---|
| Aquatic insect local aggregation / redistribution | S (capture only) | M | X (shore-distance prediction) | NE | NE | S (capture) | S |
| Predation-mediated pollination impairment | M | M | NE | NE | NE | M (disconnected stages) | S |
| Pollinator switching and incomplete functional compensation | S (visitation and individual reproduction examples) | M | X (moth-carrier contrast) | NE | NE | S (local) | S |
| Herbivory and seed predation | M | M | NE | NE | NE | S (local) | S |
| Direct plant responses and phenology | M | M | NE | NE | NE | M (direct pathway not isolated across studies) | S |

## 2. Evidence ledger and contrary predictions

- Aquatic insects: Parkinson 20 mesocosms: aquatic pan catches 6.63 [4.29,10.11], spider abundance 2.01 [1.66,2.44], standing prey in webs 2.40 [1.67,3.67]; prey/spider 1.19 [0.81,1.82]. These endpoints share one experiment. Captures do not identify production, population abundance or movement flux; standing prey is not predation rate. Origin contrast across two programmes 6.88 [0.0376,1259.4]. PR101 drift relative-composition RRR 1.216 [0.640,2.311]; chironomid emergence 1.406 [0.000901,2194.914], individual estimates 2.662 vs 0.832. Stage comparisons not estimated. No evidence of stronger candidate declines near mapped water (near-minus-far contrast +3.90 [0.68,7.11] all sites; +1.89 [-9.10,12.88] increasing-light only).
- Predation: non-ALAN Romero extraction reanalysis crab-spider visitation ratio 0.72 [0.52,1.01] assumed within-study r=0.5. Orb-web spiders are not flower ambush spiders. GloBI chains shared in both candidate/reference groups, same site-year chain unavailable. Do not multiply spider and visitation ratios.
- Pollination: 5 lit/dark pairs, Lepidoptera/Diptera relative visit ratio fell in all five (two-sided sign reversal p=.0625); 15 of 21 plant-block combinations with lower Lepidoptera visits had increased Diptera visits day or night. No measured functional compensation. Non-ALAN pollen delivery vs visitation: 33 studies, 72 networks, mean TV .210. Cirsium oleraceum interaction coefficients -0.76 (SE .309) for developed fruit counts and -1.40 (.592) for proportion; access treatment excluded all visitors, not only nocturnal. Lu Pedicularis night-only vs whole-day contrasts differ, but scale and design not fully resolved. Seven wet candidates with moth pollen carriage had no clear stronger decline than same-site wet entomophilous plants (+0.31 [-1.01,1.63] pp/decade per 10 DN/decade). Knop et al. 2017, https://doi.org/10.1038/nature23288, reports 62% fewer night visits and 13% lower fruit set in one focal species, not a universal net seed loss.
- Herbivory: leaf damage ratio k=3 0.929 [0.237,3.633]; individual estimates 1.908, .680, .720; four resolved plant species not in fixed wet sets. Silene: reported estimated seeds/flower dark 117, white 86, green 61, red 90, omnibus p=.63, not direct measured total seed yield; colour-specific interaction with pollination and seed predation, not a directional dose gradient. https://doi.org/10.1038/s41598-020-75471-1.
- Direct plant pathways: the 10 moisture-linked contrasts from 5 species/3 programmes in the original ledger have species and programme confounding. PR100 Lotus relative biomass contrasts uncertain and species not separable from moisture. PR96 phenology lacks F>7 among moisture-resolved species. Manipulations demonstrate plant responses but not a unique physiological mechanism. 
- Rival explanations: water-surface reflection is plausible but unmeasured; shoreline and open-water interaction results do not establish stronger negative effect. Hydrologic management, soil moisture, mowing, detection/reporting changes remain open. Strictly matched water-balance sets 133 and 128 pairs give -1.186 [-4.323,1.893] and -1.067 [-4.037,1.968] pp/decade per 10 DN/decade, respectively. Do not claim light-specific decline identified.

Sources: manuscript/ALAN_WET_HABITAT_ja.md; manuscript/biotic_synthesis/{RESULTS_CURRENT_EVIDENCE_ja.md,RESULTS_compact_ja.md,MECHANISM_PUBLICATION_DECISION_20261201_ja.md}; results/all_species_forest/wet_shore/README.md; docs/ALAN_MECHANISM_INDEPENDENT_AUDIT_20261201.md. Evidence strength refers to explicitly stated local endpoint, not complete candidate chain. No systematic search completion or new independent extraction in this pilot.

## 3. Demographic feasibility (executed deterministic sensitivity calculation)

Use a hypothetical annual two-stage model with juveniles J and adults A. Dark matrix M = [[0,b],[g,s]], g=.5, b=(1-s)/g, so dominant lambda=1. Initially J=b, A=1 (dark stable stage composition). Light multiplies only sexual recruitment b by q, not transitions/survival. The light eigenvalue is (s+sqrt(s*s+4*q*(1-s)))/2. Iterate exactly 10 years; dark adult abundance is unchanged. No density dependence, clonal recruitment, seed bank, immigration, variability or detection shifts. This is NOT COMPADRE-derived.

Scenario q=.87 uses Knop focal fruit-set ratio as hypothetical recruitment multiplier *only under constant seeds per fruit, seed quality, germination, and linear recruitment*. q=.52 is a severe scenario motivated by the imprecise Silene green/dark estimated seeds per flower (61/117), not a validated recruitment reduction; q=1.10 is an arbitrary positive sensitivity. q=1 is control.

| Annual adult survival s | q | lambda | Adult ratio after 10 years | Record change pp if p0=.5 |
|---|---:|---:|---:|---:|
| .20 | .87 | .940238 | .557427 | -17.9513 |
| .70 | .87 | .969274 | .750079 | -9.4571 |
| .95 | .87 | .993773 | .945081 | -1.9400 |
| .20 | .52 | .752687 | .068917 | -45.3353 |
| .70 | .52 | .877731 | .302843 | -31.0653 |
| .95 | .52 | .976622 | .807738 | -7.1277 |

Illustrative observation model: P(record)=1-exp(-c*A), same effort and detection, c calibrated to dark baseline p0, so p_lit=1-(1-p0)^adult_ratio. This is an assumed mapping, not fitted detection or occupancy. The conversation's -2.43 pp/decade is an illustrative target only: not confirmed as a comparable estimate in main, and the actual macro target is a trait-selection contrast (+0.534), not an absolute abundance or record change. No conversion of satellite DN to field light dose. For a hypothetical 2.43 pp absolute reduction at p0=.5, required persistent annual recruitment losses are 1.67%, 3.30%, 16.29% for s=.20,.70,.95. At p0=.1 the thresholds change to 6.69%, 13.17%, 64.77%, demonstrating observation-model sensitivity.

Reproducible Python (stdlib):
```python
from math import sqrt

def project(s,q,p0=.5,T=10,g=.5):
    b=(1-s)/g
    j,a=b,1.
    for _ in range(T):
        j,a=q*b*a,g*j+s*a
    lam=(s+sqrt(s*s+4*q*(1-s)))/2
    change=100*(1-(1-p0)**a-p0)
    return lam,a,change

def threshold(s,p0,target=2.43):
    if project(s,0,p0)[2]>-target:
        return None
    lo,hi=0.,1.
    for _ in range(60):
        m=(lo+hi)/2
        if project(s,m,p0)[2]<-target: lo=m
        else: hi=m
    return 100*(1-(lo+hi)/2)

for s in [.2,.7,.95]:
    assert all(abs(x-y)<1e-12 for x,y in zip(project(s,1), (1.,1.,0.)))
    for q in [1,.87,.52,1.1]:
        print(s,q,project(s,q))
    for p0 in [.1,.5,.8]:
        print('threshold',s,p0,threshold(s,p0))
```

## 4. Empirical next test (not executed)

COMPADRE official download https://compadredb.org/Data/Compadre lists v6.26.3.0, 812 taxa/9178 matrices when checked. Obtain data under the applicable agreement, retain natural unmanipulated annual matrices with valid A=U+F+C decomposition, join accepted species to moisture and candidate sets; inventory missingness before filtering. Multiply only sexual F by species/experiment-supported net seed ratio, leave clonal C unchanged, test F elasticity and finite-time adult projection across species/populations; retain demographic source dependence and sampling uncertainty. Evaluate zero, negative, positive, and reversible recruitment scenarios rather than fitting q to the same macro estimate. If same-site effort/recording model and dose are identifiable, simulate full macro screening on independent sites/time windows and compare predicted moisture enrichment with the observed adjusted difference; otherwise report feasibility on the demographic scale only. Distinguish cause of selectivity from generic demographic sufficiency. Do not claim proof, threshold exceedance in real populations, or an actual COMPADRE result until source matrices and observation assumptions are validated.
