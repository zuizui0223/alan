# ALAN: aquatic subsidy, predator diet and nocturnal pollinator pathways (2026-12-13)

Status: exploratory mechanism screening; no change to frozen wet-habitat primary result; no pooled estimate or demonstrated mediation. This note extends `database/alan_experiments/mechanism_evidence.csv`. The previous Yuen review found no two eligible independent water-edge experiments with both pollinator identity and actual predation denominators. Retain that negative result.

## Competing pathways

1. Numerical/aggregation response: lighting concentrates emergent aquatic insects, attracting or sustaining generalist predators; if nocturnal pollinators are alternative prey, their encounter/mortality risk may rise (apparent competition).
2. Functional prey switching: abundant aquatic prey may dilute attacks on terrestrial pollinators; a larger predator population is not necessarily a larger pollinator-specific hazard.
3. Direct vulnerability: lighting changes moth flight/escape responses independently of aquatic subsidies.
4. Nonconsumptive effects: predator presence may reduce flower visitation even without lethal attacks.
5. Spatial and temporal redistribution: attraction near lamps is not emergence or total population growth. Changes in emergence, prey density at the lamp, activity of individual predators, prey choice and flower visitation must be kept separate. Acute aggregation vs chronic depletion may have different signs.

## Executed descriptive re-aggregation of Cravens et al. 2018

Source: DOI 10.1111/1365-2664.13036; existing source-audited tables `database/alan_experiments/cravens_sources/prey_taxon_occurrence.csv` and `sample_order_occurrence.csv`. Original workbook already audited in repository, not newly downloaded in this exercise. 188 analysed samples (70 lit, 118 unlit), six bat taxa in ONE field programme; lit and unlit captures on different nights; site mapping not confirmed; no sampling variance/p-value inferred. Keep original 490 vs 487 taxon discrepancy and the source audit's exclusion from formal meta-analysis.

Predeclared for this exploratory summary: conservative aquatic-immature order proxy = Ephemeroptera, Plecoptera, Trichoptera, Odonata, Megaloptera. Exclude Diptera (mixed larval habitat) and all other orders from this proxy, but retain them in the denominator of all detected prey taxa. Lepidoptera is an order proxy, not confirmed pollen-carrying moths. Each detection is one prey taxon within a sample, not number or biomass of prey eaten. Fraction changes are percentage points (lit minus dark); per-sample changes are differences in prey taxon detections per faecal sample. They cannot estimate mortality, availability-adjusted preference, or water-specific effects. Missing order within a sampled bat-treatment combination is a zero detected count, not true absence.

| bat | lit n | dark n | all detections L/U | Lepidoptera L/U | aquatic proxy L/U | Lepidoptera pp | aquatic pp | Diptera pp | Lepidoptera detections/sample difference | aquatic detections/sample difference |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| EPFU | 7 | 14 | 121/287 | 14/49 | 14/34 | -5.503 | -0.276 | +1.158 | -1.500 | -0.429 |
| LABO | 35 | 39 | 592/718 | 346/379 | 22/26 | +5.660 | +0.095 | -0.014 | +0.168 | -0.038 |
| MYGR | 7 | 9 | 184/210 | 65/45 | 21/31 | +13.898 | -3.349 | -4.658 | +4.286 | -0.444 |
| MYLU | 9 | 29 | 213/531 | 66/137 | 32/96 | +5.186 | -3.056 | -4.106 | +2.609 | +0.245 |
| NYHU | 6 | 16 | 127/341 | 24/60 | 21/51 | +1.302 | +1.579 | -3.004 | +0.250 | +0.313 |
| PESU | 6 | 11 | 144/226 | 30/45 | 21/26 | +0.922 | +3.079 | -7.049 | +0.909 | +1.136 |

Five of six species increased Lepidoptera fraction, consistent with the earlier descriptive diet audit (not a new independent replication). MYGR and MYLU have increased Lepidoptera fraction and decreased aquatic-proxy fraction, but only MYGR shows the same two directions using per-sample detections; MYLU's aquatic-proxy detections/sample increase. The opposite sign for the two groups in a compositional endpoint alone does not establish prey switching. The other species show mixed patterns. Diptera changes are displayed separately as a sensitivity, not classified as aquatic. No causal inference.

Reproduction from repository root (Python standard library only):

```python
import csv
from collections import defaultdict
from pathlib import Path
p = Path("database/alan_experiments/cravens_sources")
aquatic = {"Ephemeroptera", "Plecoptera", "Trichoptera", "Odonata", "Megaloptera"}
g = defaultdict(lambda: defaultdict(int))
with (p/"prey_taxon_occurrence.csv").open() as f:
    for r in csv.DictReader(f):
        a = g[(r["batsp"], r["lit"])]
        total = int(r["all_prey_taxon_detections"])
        assert a["total"] in (0, total)
        a["total"] = total
        n = int(r["sample_prey_taxon_detections"])
        a["sum"] += n
        if r["order"] in aquatic:
            a["aquatic"] += n
        if r["order"] == "Lepidoptera":
            a["moth"] += n
        if r["order"] == "Diptera":
            a["diptera"] += n
with (p/"sample_order_occurrence.csv").open() as f:
    for r in csv.DictReader(f):
        a = g[(r["batsp"], r["lit"])]
        n = int(r["analysed_samples"])
        assert a["samples"] in (0, n)
        a["samples"] = n
assert sum(a["samples"] for a in g.values()) == 188
assert all(a["sum"] == a["total"] for a in g.values())
for sp in sorted({s for s, t in g}):
    L, U = g[sp,"L"], g[sp,"U"]
    print(sp, L["samples"], U["samples"],
          *[round(100*(L[k]/L["total"]-U[k]/U["total"]),3)
            for k in ("moth","aquatic","diptera")],
          *[round(L[k]/L["samples"]-U[k]/U["samples"],3)
            for k in ("moth","aquatic")])
```

## New targeted primary-source screening

- Manfrin et al. 2018 Oikos, https://doi.org/10.1111/oik.04696 ; original files https://doi.org/10.5061/dryad.3hf58 . German drainage-ditch lighting comparison, stable carbon isotopes. P. clercki aquatic contribution 21% vs 34% reported, whereas P. prativaga and harvestmen can shift toward terrestrial resources, despite abundant aquatic prey. Season labels for 21/34 differ between Wiley abstract and Dryad summary; do not assign season until original data/full text resolves this. No pollinator-specific prey or attack rates. Candidate data source (zip and README identified, not acquired). Audit possible programme dependence with Manfrin 2017/2025; do not count site or seasonal subsamples as independent lighting allocations.
- Graf et al. 2017 Biology Letters, https://doi.org/10.1098/rsbl.2017.0129 ; dataset and R script https://doi.org/10.5061/dryad.24r3m . Aquatic prey addition (NOT ALAN), six-week experimental food web with predator immigration and reproduction excluded. Leafhopper survival increased, weevils decreased. Supports alternative signs of functional response under fixed predator access; endpoints are herbivores, not pollinators. Raw xls and R filenames confirmed; Dryad login indicated, not acquired.
- Allochthonous aquatic subsidies alleviate predation pressure in terrestrial ecosystems, https://pubmed.ncbi.nlm.nih.gov/32304220/ . Orthogonal exclusion of aquatic emergence and bat/bird predators. Supports interactions involving intraguild predation, not a simple uniform predator-response chain. No ALAN or plant reproduction endpoints.
- Sullivan et al. 2019 Ecological Applications, https://doi.org/10.1002/eap.1821 . Stable-isotope aquatic-terrestrial resource flow, stream and wetland gradient; some orb-web spider families declined and aquatic-derived energy contribution generally declined with ALAN, with nonlinearity. Do not treat gradient as randomized lighting effect.
- Russo et al. 2019, https://www.sciencedirect.com/science/article/pii/S0269749119315210 . River LED manipulation; small Diptera increased while Myotis daubentonii activity declined; opportunistic bat responses were heterogeneous. Activity not captures.
- Manfrin et al. 2025, https://doi.org/10.1007/s00027-025-01161-7 . Emergence about half and aerial captures eightfold at lit site, taxon/sex dependent; attraction vs productivity not interchangeable; lit/unlit site replication limitation.
- Knight et al. 2005 Nature, https://doi.org/10.1038/nature03962 . Fish-containing vs fish-free ponds, dragonfly cage experiments and pollen supplementation. Pollinator avoidance and predation can propagate across boundaries to plant reproduction. Fish presence itself not a randomized manipulation; no ALAN.
- Bat moth escape mechanism / syntonic vs allotonic, https://pubmed.ncbi.nlm.nih.gov/31139944/ . Supports prey vulnerability channel; no aquatic origin or floral pollination endpoint.
- Riparian ALAN/crayfish 16-unit mesocosm, https://doi.org/10.1016/j.gecco.2025.e03577 . First-week pitfall vs suction spider counts change in opposite directions, crayfish reduce emergence; not a direct pollinator predation measure. Data on request.

## Next discriminating analysis

Prioritize Manfrin 2018 raw source: separate absolute prey supply, isotope-inferred aquatic fraction, predator abundance, season and taxa. Identify independent allocation units before statistical estimates. Quantify within-predator group diet differences without converting isotope proportions to attack rates. Then link documented flower visitors only at taxon resolution justified by original sources. For an ALAN × aquatic subsidy × predator access experiment, estimate the interaction on predator-specific actual attack rates, flower visitation and compatible pollen/seed output. Include predator-free treatments for direct light effects and use arrival denominator/observation time separately. Candidate bridge data not yet acquired, no cross-study causal product or publication claim.

Macro check (exploratory, not run): use all eligible plants, rather than only decline candidates; compare nocturnal insect-dependent taxa with wetness-matched wind-pollinated and diurnal insect-pollinated taxa; test aquatic-associated visitor/predator traits with source-coverage covariates and blocked geography/time validation. The existing within-site wet insect-vs-wind contrast was unresolved, so a pollination-only mechanism cannot be inferred for all wet plants.
