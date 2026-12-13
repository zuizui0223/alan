# Species-level water-edge pollination and predation mechanism screen (2026-12-13)

Exploratory follow-up to ALAN_RIPARIAN_DIET_SUPPLY_AND_NOCTURNAL_POLLEN_20261213.md. The primary wet-habitat result remains frozen. No pooled estimate, same-site predation or mediation claim. The present work re-aggregated repository source tables, retrieved primary article texts and taxonomy catalogues, and identified further data sources; no new original binary datasets downloaded or model fitted.

## 1. Exact name chain audit

Sources: results/all_species_forest/wet_reproduction/habitat_labelled_moth_spiders.csv (Walton et al. 2020 via DoPI; DOI 10.1098/rsbl.2019.0877 and DoPI 10.5281/zenodo.15224385; separate GloBI iNaturalist adult-prey records); results/all_species_forest/seven_moth/pollen_carriers.csv (Walton Table S3; DOI 10.6084/m9.figshare.12203336.v1). All listed records are weak evidence (strong=False), and pollen on the body is not demonstrated stigma deposition. Deduplicate by plant, visitor, predator (not interaction label). Eight rows yield six unique triples, three plants, four moth species, three spider species.

| plant | moth | spider | disposition |
|---|---|---|---|
| Iris pseudacorus | Xanthorhoe montanata | Attulus terebratus | continental Europe possible; UK not listed in current European country inventory, and habitat described as bark/woodsheds; not a local wetland chain |
| Mentha aquatica | Autographa gamma | Misumena vatia | UK distribution plausible, flower-associated crab spider, priority candidate, actual predation locality/time and pollen delivery unverified |
| Mentha aquatica | Xestia c-nigrum | Mastophora timuqua | exclude as UK local chain: WSC USA only |
| Ranunculus repens | Autographa gamma | Misumena vatia | retain as comparison plant; same insect-predator pair, not independent pathway evidence |
| Ranunculus repens | Korscheltellus lupulina | Misumena vatia | adult lacks functional mouthparts: exclude from nectar-feeding mechanism, retain incidental pollen hypothesis |
| Ranunculus repens | Xestia c-nigrum | Mastophora timuqua | exclude as UK local chain |

After removing USA-only predator and nonfeeding adult, three unique triples remain for broad continental-Europe plausibility, two UK-plausible triples share one moth-spider pair. None has local verified predation under lighting or functional pollen transfer. This is a targeted audit of six previously identified triples, not a comprehensive global screen. Do not classify undocumented species as absent.

Distribution and life history evidence:
- WSC M. timuqua https://wsc.nmbe.ch/lsid/urn:lsid:nmbe.ch:spidersp:038641 (USA).
- WSC M. vatia https://wsc.nmbe.ch/lsid/urn:lsid:nmbe.ch:spidersp:030580 and UK listed https://araneae.nmbe.ch/data/1375/Misumena_vatia?lang=en .
- Attulus https://araneae.nmbe.ch/data/1200/Attulus_terebratus?lang=en (country list no UK; not proof of absolute absence).
- Belgian catalogue K. lupulina https://projects.biodiversity.be/lepidoptera/species/4447/ (nonfeeding, both sexes attracted to light).
- X. montanata https://projects.biodiversity.be/lepidoptera/species/5031/ (dusk/night and light visitation, no controlled effect).
- A. gamma https://pmc.ncbi.nlm.nih.gov/articles/PMC11128053/ (dusk/day and night, migratory and nectar feeding; do not infer obligate nocturnal activity).

## 2. Exact species / family light experiment linkage

Somers-Yeates et al. 2013 https://doi.org/10.1098/rsbl.2013.0376 (https://pmc.ncbi.nlm.nih.gov/articles/PMC3730649/). Fig.2b includes A. gamma and X. c-nigrum; single suburban garden, four lamp structures, alternating shorter wavelength metal halide vs longer wavelength HPS, not dark control or isolated spectral band; all moth catch ratios 2.13 competitive and 2.09 noncompetitive. Noctuidae showed higher capture under SW (p=.0014), Geometridae did not show clear difference (p=.84). Individual focal species-specific effects not extracted; family response must not be assigned deterministically to all members (authors demonstrate species differences). No claim of equal geometrid response. Counts and p-values reported, no new treatment-effect model.

Recomputed Walsh/Walton family counts for seven wet decline-candidate plant taxa: 37/43 (86.05%) plant-by-carrier detections assigned Noctuidae, 3 Geometridae, 2 Erebidae, 1 Hepialidae. Six of seven plants have Noctuidae as dominant family. Removing one plant at a time gives 82.14–90.24% Noctuidae. These are summed plant-by-moth counts, not 43 independent moths, and seven selected candidates not a wet-vs-dry comparison. No family-specific mortality estimated.

Briolat et al. 2026 https://doi.org/10.1098/rspb.2025.2704 (843 moths, 23 species, 85% lower activity under 10 lx white LED on average). Updated data version 2025-12-11 https://doi.org/10.5061/dryad.jq2bvq8ps (corrected movement computation; main 77.11 MB, additional 15 MB, species size and phylogeny). Candidate resource; exact focal species coverage and activity effects not checked from binary data. Do not convert overall activity suppression to floral visitation.

## 3. Parasitoid route (additional candidate)

Dietenberger et al. 2025 https://doi.org/10.1038/s41598-025-88111-3. BACI shielded road lighting, 3 sites, 55 sampling nights, 106 parasitoids, 88 identified lepidopteran species. Xestia c-nigrum and potential parasitoid Amblyteles armatorius both captured under conventional LEDs at site 1, but not necessarily same night or observed attack. Larval/pupal host relationship and adult attraction must not be interpreted as mortality of adult pollinators. Hypothesis: altered recruitment or parasitism, longer-lag pathway, not necessarily water specific. Data https://doi.org/10.6084/m9.figshare.26206229 (Lepidoptera.xlsx; parasitoid tables and script named in article). No new raw file acquired. Count co-occurrence and potential host association separately from observed parasitism.

## 4. Direct aquatic-origin pollinator channel (not a predator-mediated mechanism)

Murail et al. published online 2024, issue 2025, https://doi.org/10.1111/jen.13359. French wetland plant literature: 87 plant species, 1,478 insect occurrence records, aquatic category 45 (=4 ETP +5 Odonata +36 Diptera), 3.04%. Excluding Odonata likely perching, 40/1478=2.71%; 36/40=90% Diptera. This is literature-record share, not visitation abundance or a true estimated ecosystem contribution. Global aquatic visitor search: 59/102 species were wet/aquatic (57.84%) but sampling is not an unbiased wet-dry comparison. 22/76 articles report pollen microscopic evidence; do not interpret all as effective reproduction. Supplements S2-S4 are targets, not newly extracted. Eristalis, aquatic-origin fly examples; Cirsium palustre appears among most frequently aquatic-insect-visited plant taxa, with aquatic syrphids. Diurnal flies may support compensation, not assumed nocturnal.

Lahondere et al. 2020 https://doi.org/10.1073/pnas.1910589117 (https://pmc.ncbi.nlm.nih.gov/articles/PMC6955360/), bog orchid Platanthera obtusata. Observed 57 mosquito floral feeding events, one other moth visitor; field taxa predominantly Ae. communis/increpitus. Fig.1C open fruit/flower ratio .89 +/- .03 SEM (20 plants); bagged .11 +/- .04 SEM (19 plants). Descriptive difference -.78, bagged/open=.1236 (87.64% lower). Exclusion of all visitors, not ALAN or mosquito-only exclusion, but mosquito cage experiment supports pollination by mosquitoes. No nighttime-specific exclusion. ALAN on Ae. aegypti blood feeding https://pubmed.ncbi.nlm.nih.gov/33069264/ is not nectar seeking; other mosquito species' oviposition response https://doi.org/10.1111/eea.13346 is not pollination. Do not splice them to an orchid ALAN effect.

Sugiura & Miyazaki 2021 https://doi.org/10.1111/ens.12463: adult aquatic-origin fishfly Neochauliodes amamioshimanus feeds on floral resources at night on Amami, Schima wallichii subsp. noronhae; supplementary pollination plausible, no seed/ALAN experiment. This adds a genuinely aquatic-origin nocturnal visitor, distinct from terrestrial moths. Plant is a tree, not automatically a wetland specialist.

## 5. Reproducibility and next discriminating test

Executed basic table arithmetic:
```python
import csv
from pathlib import Path
root=Path("results/all_species_forest")
with (root/"wet_reproduction/habitat_labelled_moth_spiders.csv").open() as f:
    rows=list(csv.DictReader(f))
triples={(r["plant"],r["visitor"],r["predator"]) for r in rows}
assert len(rows)==8 and len(triples)==6
europe={x for x in triples if x[2]!="Mastophora timuqua" and x[1]!="Korscheltellus lupulina"}
uk_plausible={x for x in europe if x[2]!="Attulus terebratus"}
assert len(europe)==3 and len(uk_plausible)==2
with (root/"seven_moth/pollen_carriers.csv").open() as f:
    vals=list(csv.reader(f))[1:]
a=[(float(r[1]),sum(map(float,r[1:]))) for r in vals]
n,t=map(sum,zip(*a))
assert (n,t)==(37,43)
print(n/t, min((n-i)/(t-j) for i,j in a), max((n-i)/(t-j) for i,j in a))
print(45/1478,40/1478,36/40,59/102,.11/.89)
```

For new macro analysis, maintain two independent exposure axes: (A) verified aquatic-origin functional pollinator contribution; (B) nocturnal terrestrial pollinator dependence and overlap with aquatic-subsidy-responsive predators. Build full source-backed plant coverage from Murail S2–S4, pollen networks, and light-treatment species rows, with geographic/time/feeding evidence gates. Match against all eligible plant taxa, not candidate-only; assess coverage before fitting. Distinguish missing evidence from zero, daytime compensation from aquatic prey dilution, and light effects on predation from direct attraction/activity. Current data cannot establish a water-specific ALAN-pollination mediation or a new robust macro result. No changes to primary manuscript.
