# Denmark fixed landscape grid replay and Belgium comparison

## Verified execution
[Run 46275187803](https://github.com/zuizui0223/alan/actions/runs/46275187803), job 141384728499, head f7735a747668c047499790503028a1dab2ceafd4. Successfully completed after replacing unfinished DuckDB scalar results. Original Danish archive hash unchanged: db9d1a96d25bf366ff16e3d64a59abc5cbf94d5c63e2f80a2be9df612b92ac10. Exact coordinate-day filter retains 520,825 survey proxies (>=5 distinct frozen evaluated vascular species, including unknown F). Exact coordinate long-term gate: zero. Fixed landscape cells maintain the separate coordinate-day denominators. Primary EPSG:6933 1 km cells, early 1992–2004 roster, follow-up 2005–2024, >=20-year overall span, >=2 baseline years, >=5 follow-up years spanning >=10 years. 2/5 km support only; sensitivity limits observations to 250 m subcells with baseline surveys. These are neither permanent-plot resurveys nor an exact-coordinate reanalysis. Changing surveyed microsites and sampling protocol remain possible. Source is in prior GBIF provider list, not independent of original global study. No candidate label used.

| Grid | Eligible cells | F>7 vs F<=7 paired cells | Initial 250m footprint only paired cells |
|---|---:|---:|---:|
|1 km|1030|975|642|
|2 km|1516|1464|815|
|5 km|1037|1010|709|

1 km primary 607 known-F species in eligible early rosters; anchored 592. Complete environmental support 969/975, informative light model 950 cells/67 25-km blocks; anchor 637/642, informative 608/53. 1 km group mean slopes (pp/decade): bright 188 cells wet -2.464, ref -3.670, gap +1.207; stable 184 cells -0.529/-2.355, +1.826; dark 603 cells -1.840/-2.309, +0.469. Fully adjusted continuous light effect on gap +0.187 [-1.607,1.981], anchor +0.415 [-1.245,2.075]. No clear unconditional wet-specific decline with increased light. All 8 cohort specifications have intervals including zero for the main adjusted light effect.

## Comparable scale for water modification
Prior coefficients used provider/cohort-specific SD of water change. Divide beta and both interval endpoints by that original SD; do not restandardize across providers. Unit: change in wet-reference recording-rate slope (pp/decade) per 10 DN greater light endpoint difference per **1 percentage point increase in water metric**. Water area and frequency use same 2004–06 vs 2021–23 GLAD endpoint averages; light 2004–06 vs 2022–24; adjustment includes survey variables, initial light, built cover and both water metrics, 25km blocks. Same source of satellite exposure, different field providers and denominator/spatial units.

| Specification | Provider | Model n/blocks | Water area interaction per pp [95% CI] | Water frequency interaction per pp [95% CI] |
|---|---|---:|---|---|
|Fle7_min1|Belgium|324/30|1.158 [0.034, 2.283]|1.210 [-0.301, 2.722]|
|Fle7_min1|Denmark|950/67|0.538 [-0.520, 1.596]|0.929 [-0.436, 2.295]|
|Fle7_min1|Denmark_anchor|608/53|0.324 [-1.281, 1.930]|0.815 [-1.499, 3.129]|
|Fle7_min3|Belgium|304/30|0.687 [-0.811, 2.184]|0.947 [-1.050, 2.944]|
|Fle7_min3|Denmark|843/63|0.484 [-0.531, 1.500]|0.888 [-0.479, 2.255]|
|Fle7_min3|Denmark_anchor|552/51|0.204 [-1.301, 1.709]|0.599 [-1.510, 2.708]|
|Fle5_min1|Belgium|314/29|1.057 [0.025, 2.088]|1.316 [0.075, 2.557]|
|Fle5_min1|Denmark|836/64|0.729 [-1.004, 2.462]|1.045 [-1.366, 3.455]|
|Fle5_min1|Denmark_anchor|556/51|0.170 [-1.858, 2.197]|0.451 [-2.326, 3.228]|
|Fle5_min3|Belgium|289/29|0.535 [-0.619, 1.690]|0.696 [-0.898, 2.291]|
|Fle5_min3|Denmark|643/58|0.540 [-1.347, 2.428]|1.284 [-1.321, 3.889]|
|Fle5_min3|Denmark_anchor|444/48|0.660 [-1.771, 3.090]|1.220 [-2.024, 4.463]|

Positive direction in all Denmark and Belgium variants. No Denmark interval excludes zero; Belgium primary area nominal interval excludes zero but previous five-modifier Holm p=.220. Denmark early-footprint restriction reduces point estimate for area in primary comparison; precision insufficient. Sensitivities reuse data and are not independent replicates. No pooled meta estimate, since plot support and sampling denominators differ. Geographic consistency in signs is exploratory, not sufficient evidence of effect modification.

## Shrink/stable common support
For open-water area threshold 1 pp, same 25 km block overlap of light ranges; require >=2 coordinates per group and exposure variation per group as in Florabank audit. Binary interaction is shrink minus stable in the light-response slope, with negative direction hypothesized. Nominal 95% intervals and stop at <5 blocks.
| Specification | All shrink/stable | Common shrink/stable | Blocks | Interaction |
|---|---:|---:|---:|---|
|all_Fle7_min1|20/891|15/67|5|-20.624 [-63.613, 22.366]|
|anchor_Fle7_min1|16/581|10/41|4|not estimable|
|all_Fle7_min3|19/792|13/58|4|not estimable|
|anchor_Fle7_min3|15/523|8/36|3|not estimable|
|all_Fle5_min1|18/787|11/35|4|not estimable|
|anchor_Fle5_min1|15/531|8/24|3|not estimable|
|all_Fle5_min3|17/603|9/25|3|not estimable|
|anchor_Fle5_min3|14/420|6/17|2|not estimable|

Primary Denmark 82 cells/5 blocks, interval wide. Early footprint sensitivity loses support (51 cells/4 blocks), no estimate. Combined Belgium 65/5, Finland 7/1, Denmark 82/5 are counts from separate regional sampling designs; not pooled replication. For Denmark water frequency alternative, primary cut1 gives 75/5 and -24.735 [-69.964,20.495]; anchored 50/4 fails. No definitive water-shrink effect. Models remain unadjusted for climate, groundwater, management. Original main unchanged.

See [verified summary](denmark_grid_verified_summary.json) and [common-scale comparison](regional_water_common_scale.json); full artifacts in successful run. The original German resurvey independent cover archive is still a separate access gate. Do not turn reported study size into executed results.
