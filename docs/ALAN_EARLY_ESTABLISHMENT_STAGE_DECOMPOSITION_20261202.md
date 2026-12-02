# Early establishment stage decomposition — 2026-12-02

## Scope and provenance

New numerical reanalysis of the repository's previously extracted **original-data v1** latest-available germination table for Grognuz, Gisler & Knop, Biological Conservation (https://doi.org/10.1016/j.biocon.2025.111650). Data DOI https://doi.org/10.17632/xjmn5jhxyn.1; article cites v2 (not recovered in earlier audit). No additional primary download or independent raw workbook extraction in this turn. Source freeze main `23f35623462287c686cfb878bffab94318a5696a`, blob `4ac9d8fc9957f877e0a48230cab8c87df1a98731` at `database/alan_experiments/grognuz_sources/germination_v1_last_available.csv`. See its README, support table and original source manifest. The source has 176 unique site×species-code rows (16 sites, eight lit/eight dark, 11 codes per site) at DOY167, 2023-06-16; final day in the accessible v1 window, not necessarily the end of the article's experiment (reported through June 20). Nine codes satisfy the previously used minimum of five germinations in each arm and at least three sites with germination per arm; the article reports six analysed species out of 22 sown, an unresolved version/filter discrepancy. Do not infer scientific names from codes or wetness from site labels.

## Estimands

For a fixed set of sites and species codes, G is cumulative SEEDLING.GERMINATED / nominal sown denominator, S is standing SEEDLINGS / the same denominator, R is standing/cumulative germinated. All v1 rows satisfy 0 <= SEEDLINGS <= SEEDLING.GERMINATED <= 10 and GERMINATION.RATE = SEEDLING.GERMINATED/10 exactly; the denominator is taken as the nominal 10 per row, as implied by the recorded rate field (not an independently verified sowing inventory). Group rates use total counts divided by nominal denominator, with equal site weighting for the balanced code sets. R is a germination-weighted descriptive retention fraction, not a hazard, individual survival probability, or separately manipulated causal process. Different germination times, detectability, species composition among germinants and post-germination disappearance can all contribute. The exact arithmetic identity RR_S = RR_G * RR_R is not a mediation model.

## Results (newly calculated from 176 saved rows)

| Scope | Dark n / G count / S count | Lit n / G count / S count | RR_G | RR_R | RR_S |
|---|---|---|---:|---:|---:|
| All 11 codes, 16 sites | 880 / 79 / 60 | 880 / 102 / 63 | 1.291139 | 0.813235 | 1.050000 |
| Nine previously supported codes | 720 / 71 / 55 | 720 / 90 / 56 | 1.267606 | 0.803232 | 1.018182 |
| 11 codes, 10 sites in five stable pairs from slug programme | 550 / 58 / 44 | 550 / 78 / 45 | 1.344828 | 0.760490 | 1.022727 |

All 11: G dark 8.9773%, lit 11.5909% (+2.6136 percentage points); S dark 6.8182%, lit 7.1591% (+0.3409 pp); R dark 75.9494%, lit 61.7647% (-14.1847 pp, relative ratio 0.813235). The nine-code analysis is a selection sensitivity, not independent validation. Germination ratio >1 for 8 codes, <1 for 2, =1 for 1; retention ratio <1 for 8, >1 for 2, =1 for 1; standing ratio >1 for 4, <1 for 4, =1 for 3. Species codes share the same light-assignment sites; signs are descriptive, not independent replicates.

| Code | G dark | G lit | S dark | S lit |
|---|---:|---:|---:|---:|
|04_ANTI|7|16|6|10|
|05_CEJA|5|7|5|6|
|07_CIIN|15|18|10|10|
|10_CRCA|8|6|6|4|
|11_HYRA|8|10|5|6|
|15_PARH|4|5|3|2|
|16_SILA|7|7|5|5|
|18_STAN|9|5|7|5|
|19_TRPA|5|9|5|5|
|20_TRIN|7|12|6|5|
|22_SAPR|4|7|2|5|

Delete one site at a time, recomputing each arm denominator: RR_G 1.174342–1.487500; RR_R 0.762976–0.856627; RR_S 0.950431–1.225000. Delete one of the five cross-programme pairs: RR_G 1.072727–1.630435; RR_R 0.682759–0.799031; RR_S 0.857143–1.272727. Leave-out ranges are sensitivity checks, not confidence intervals.

The 16 site names and light labels agree with the existing slug-programme crosswalk; five pair assignments come from the independently audited author code for that OTHER endpoint, `database/alan_experiments/slug_sources/extract_original.py`. This is a post hoc same-site subset sensitivity; the original germination-study matching and site-level treatment/exposure identity are not fully verified. No p-value using 176 rows, 1760 nominal seeds, 11 codes, or assumed pair randomization. No claim of a significant positive ALAN germination effect, direct ALAN-caused post-germination mortality, herbivore mediation, or validation of the article's published model. Both numerator and denominator of retention use the same counts.

## Demographic interpretation

A potential stage trade-off/attenuation: a larger cumulative emergence count need not translate into a larger standing seedling count. Treat total standing per sown seed as a short-window recruitment proxy; do not use both germination RR and standing RR as independent factors in F or U, which would double-count emergence. Do not insert retention ratio as a general annual U multiplier, or reuse the 13% fruit-set loss as if from the same species, time and exposure. No matched wet/dry comparison and no demonstrated explanation for macro moisture enrichment. Need final v2, full species keys, original block allocation, germination and disappearance dates, preferably tagged seedlings, and a compatible annual stage definition. Same-programme slug leaf/flower damage is a possible upstream correlate, not a causal mediator; no individual or time-matched damage-to-seedling link verified.

Other existing source audits: Anic (2022) end-harvest biomass and mesocosm presence are not individual vital rates; three unresolved Centaurea count conflicts remain. Castrop preprint morphology/gas exchange cannot be converted directly to survival or transition probabilities. Xiao reproductive inflorescence counts not actual seed production; Lu and Knop model contrasts not universal annual F ratios. Direct demographic effects remain underidentified.

## Replay

Calculation executed with JavaScript in connected GitHub-data analysis; Python equivalent below to facilitate local replay (requires pandas; this separate replay implementation not executed here).

```python
import pandas as pd
from pathlib import Path
p=Path("database/alan_experiments/grognuz_sources/germination_v1_last_available.csv")
d=pd.read_csv(p)
site,sp,arm="STUDY.SITE","SPECIES","TREATMENT"
g,s="SEEDLING.GERMINATED","SEEDLINGS"
assert len(d)==176 and d[site].nunique()==16 and d[sp].nunique()==11
assert not d.duplicated([site,sp]).any()
assert (d.groupby(site)[sp].nunique()==11).all()
assert (d.groupby(site)[arm].nunique()==1).all()
assert d.groupby(arm)[site].nunique().to_dict()=={"DARK":8,"LIT":8}
assert ((d[s]>=0)&(d[s]<=d[g])&(d[g]<=10)).all()
assert (d["GERMINATION.RATE"].sub(d[g]/10).abs()<1e-12).all()
def calc(x):
    a=x.groupby(arm).agg(N=(sp,"size"),G=(g,"sum"),S=(s,"sum"))
    a["N"]*=10
    a["g"]=a.G/a.N
    a["s"]=a.S/a.N
    a["r"]=a.S/a.G
    rr=a.loc["LIT",["g","r","s"]]/a.loc["DARK",["g","r","s"]]
    assert abs(rr["g"]*rr["r"]-rr["s"])<1e-12
    return a,rr
supported=d.groupby([sp,arm])[g].agg(total="sum",sites=lambda x:(x>0).sum())
keep=(supported.total.ge(5)&supported.sites.ge(3)).groupby(level=0).all()
assert keep.sum()==9
pairs=[("BADGER","MARTEN"),("ANTS","HORNET"),("UPUPA","QUAIL"),("NEWT","TOAD"),("PEREGRINE","EAGLE")]
subset=d[d[site].isin([v for pair in pairs for v in pair])]
for name,x in [("all",d),("support9",d[d[sp].isin(keep[keep].index)]),("five_pair_subset",subset)]:
    print(name,*calc(x))
print(d.groupby([sp,arm])[[g,s]].sum())
print("leave site",pd.DataFrame([calc(d[d[site]!=i])[1] for i in d[site].unique()]).agg(["min","max"]))
print("leave pair",pd.DataFrame([calc(subset[~subset[site].isin(pair)])[1] for pair in pairs]).agg(["min","max"]))
```

This report is an exploratory result on the existing source snapshot, not a new independent study or approved meta-analysis input. Main macro result and manuscript unchanged.
