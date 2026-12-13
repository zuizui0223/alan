# Conditional compensation thresholds and wetland day/night evidence (2026-12-13)

Status: secondary exploratory synthesis; no change to the frozen macro result. This is a scenario calculation and evidence audit, not a fitted mediation model or an estimate of a wetland-specific treatment effect.

## Fixed accounting

For a plant with two pollen delivery channels, baseline fluxes M and F (moths and flies), with constant per-visit deposition and no other changes, let a and b be lit/dark visit-rate ratios. Then lit/dark pollen flux = (a+b*r)/(1+r), r=F/M. Compensation requires r >= (1-a)/(b-1) if a<1<b. If b<=1 and M>0, positive compensation from this channel is impossible; other channels may still compensate. Neither visitation nor q*V is seed output, and pollen saturation, compatibility, timing, resource limitation and other channels are not represented.

Illustrative a=.425 and b=2.796 from Lu et al. 2026 ECE https://doi.org/10.1002/ece3.74368, published community-level *nighttime* visitation changes (-57.5% Lepidoptera, +179.6% Diptera). These are not plant-specific or daytime hoverfly effects. Threshold r=.575/1.796=.3201559. Daytime effects can be positive or negative (Giavi et al. 2021 https://doi.org/10.1038/s41467-021-22011-8). The fly treatment increase cannot automatically be attributed to aquatic-origin flies.

Apply only as sensitivity scenarios to the three usable same-plant q*V ratios from Page et al. (2021), https://doi.org/10.1002/ajb2.1764, previously audited in ALAN_BIOTIC_PAGE2021_MOTH_FLY_SVE_FLUX_20261118.md. Rounded inputs as displayed in that note.

| plant | r | hypothetical net flux lit/dark | fly increase needed (%) |
|---|---:|---:|---:|
| Amomum subulatum | 1.009 | 1.6158 | 56.99 |
| Erythranthe lutea | .00720 | .44195 | 7986.11 |
| Silene caroliniana | .0765 | .59349 | 751.63 |

These plants are not the ALAN wet candidates and do not overlap the Lu treatments. This is not a replicated empirical ALAN compensation result. No pooling or significance test. Exclude Page ratios with missing visit units or zero denominator; do not assign them zero.

A separate day/night scenario: if nocturnal pollen flux is baseline fraction w, a night loss of .575 requires a daytime relative gain of .575*w/(1-w), assuming fixed q and additivity. At w=.1,.25,.5,.75 the required increases are 6.39,19.17,57.50,172.50%. No evidence that any daytime guild actually achieves these increases.

## Reproductive evidence and counterexamples

Knop 2017 https://doi.org/10.1038/nature23288: experimental reduction of nocturnal visitation and overall fruit set even with many daytime visitors; incomplete compensation in that plant/setting, not a wetland-dry contrast.

Lu JPE 2026 https://doi.org/10.1093/jpe/rtag160: published abstract and existing original supplement audit at database/alan_experiments/lu_jpe_sources/README.md. P. kansuensis seed set lighting-by-pollinator-access interaction reported F=6.11, p=.0031; nocturnal-only Unlit-Lit .1332, SE .0429, p=.0025; open .0445, SE .0319, p=.166; diurnal-only -.0686, SE .0401, p=.090. Scales and covariance unresolved; do not infer compensation from difference in significance or call the open result an equivalence test. E. regelii (self-compatible) lacks nocturnal visitors; abstract reports autonomous selfing 65% of seeds. Different species, not a replicated mating-system moderator. No inference of independent programmes relative to Lu ECE.

Teng et al. 2024 https://doi.org/10.1016/j.gecco.2024.e02798 and data https://doi.org/10.6084/m9.figshare.23004563: wetland day/night access and pollen germination, no ALAN. Target original plant-level data for baseline channel accounting; keep measurement endpoints and access regimes separate. Do not add day and night estimates without accounting for autonomous selfing (and check whether combined access is additive). No same-study wet vs dry comparison.

## Reproduce scenario arithmetic

```python
a,b=.425,2.796
print((1-a)/(b-1))
for r in [1.009,.0072,.0765]:
    print(r,(a+b*r)/(1+r),100*(1-a)/r)
for w in [.1,.25,.5,.75]:
    print(w,100*(1-a)*w/(1-w))
```

Data acquisition: the initial Teng workflow run 49067886510 failed because Figshare metadata used a different download-url field than expected. Code corrected in db1d51828e181f19bf4b1807cd65764459bc80f8. Second acquisition run 49067934491; inspect its actual outcome before claiming the raw data or refitting models. The wetland source has not been analyzed in this note.

Next discriminating result: day/night/open/autogamy per-plant means from the same wetland experiment, with independent unit and replicate structure audited. Test descriptive departures from additive pollen receipt and uncertainty only with valid design. Keep reproduction separate from pollen germination; no direct predator-mediated effect can be inferred.
