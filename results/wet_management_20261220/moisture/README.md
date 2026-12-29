# Regional soil-water persistence after surface-water loss (2026-12-29)

Follow-up to hydrophase, with the original 3,059 locations (UK 1,799, northern Belgium 1,260) and 29-species rhizome-trait roster. All 42 annual source subsets were retrieved from TerraClimate **v1.1** (1999-2005 and 2017-2023; soil, tmin, tmax), 1/30 degree, soil end-of-month total-column water in mm, monthly temperature mean of Tmin and Tmax. Source SHA256 and path in sources.tsv, source files preserved privately (NCSS generates metadata with request timestamp). The same original GLAD C2 surface-water data is used; no new botanical survey. All 3,059 sites have valid soil/temperature records. Nested 100-km-block uncertainty from prior models.

## Definitions

Regional moisture threshold: >=70% of site-specific median Jan-Mar soil water in the early 7-year period, not field capacity or known species physiology. Warm month: mean temperature >=5 C. Sensitivities 50%, 85%, 10 C, no temperature filter. Soil-only is mean number of Apr-Sep suitable months over 7 years per epoch. Early Apr-Jun and late Jul-Sep are exploratory fixed calendar windows, **not species-specific phenology**. For the paired water-pixel analyses, same original seasonally wet pixel pool, comparable calendar months across eras, >=1 observation each month/era and >=50% initial pixels supported; sensitivity >=2 years or 25% coverage. Union is expected months of either visible water or regional moist soil and thermally suitable, on valid monthly GLAD observation years. Surface is warm surface-water-only duration with identical valid support. Retention is proportion of valid dry June-Sep pixel-month observations for which regional soil is moist/warm, in pixels with April/May wet evidence in BOTH periods; require >=10 dry observations each era. This is a dry-surface **co-occurrence proxy**, not a measured duration after a specific drying event. Site-averaged data describe exposed regions, not true rhizosphere moisture; regional grid cannot distinguish local drainage / groundwater / vegetation. All metrics have positive early-minus-late shortening.

## Direct site descriptive, main threshold

| metric | UK (n) early→late | BE (n) early→late |
|---|---|---|
| soil suitable months | 3.611→3.347 (1799) | 2.165→1.412 (1260) |
| April-June soil suitable months | 2.202→1.689 | 1.223→0.746 |
| July-September soil suitable months | 1.409→1.658 | 0.942→0.667 |
| warm water OR moist-soil months | 4.456→4.507 (370) | 3.920→3.989 (503) |
| dry-surface co-occurrence fraction | 0.414→0.457 (324) | 0.285→0.174 (473) |

Overall regional soil suitable months shortened at 64.4% vs 99.6% of sites. Difference in mean duration changes is descriptive only, not independent statistical replicates of climate grids. No blanket UK-wide greater dry-down.

## Country-specific record-rate models

Prior species × 100km block × initial light strata and site fixed effects, same 29-species trait scaling, full habitat/seasonal-water loss/vegetation/fragmentation/grazing/weather/effort controls, all five traits × exposure and light; combined-window and retention models additionally adjust thermal surface-only duration and its change (each trait × both × light). Soil-only model spans all sites, adjusts water area/loss but not missing surface phenology. Compact = previously defined reduced nuisance-interaction structure with explicit seasonal-water loss main/light interaction for moisture & spread; broad compact omits grazing and relaxes grazing availability, exploratory. Country contrast UK minus BE, unit record-rate points/decade per log-spread SD, 10 DN/decade, one month shortened (retention per 10 percentage points). Deletion jackknife by 100-km blocks; Holm across 3 planned exposure metrics for full-model contrasts. Other results exploratory. Many secondary tests cannot identify UK full estimates.

| metric and spec | UK | BE | UK-BE [95% CI] | raw p |
|---|---:|---:|---:|---:|
| soil 29 species full (520/884 sites) | -14.95 | -5.23 | -9.72 [-37.78,18.34] | .478 |
| soil early Apr-Jun full | -17.98 | +23.61 | -41.60 [-110.23,27.04] | .221 |
| soil late Jul-Sep full | -8.54 | -12.99 | +4.45 [-44.26,53.15] | .850 |
| union 21 species broad (102/293 sites) | -17.06 | -31.36 | +14.29 [-106.58,135.17] | .786 |
| retention 21 species broad (97/268 sites) | -15.91 | -6.28 | -9.63 [-135.09,115.82] | .843 |

Union/retention full: UK unidentifiable, BE union -26.11 [-304.16,251.94], retention -16.03 [-48.80,16.74]. Soil full contrast remains negative across all 29 leave-one-species-out fits, but uncertainty is large. Broad union contrast negative in only 3/21 omissions; retention all 21 negative, but also has wide intervals and binary-light sensitivity. No evidence of a reliable country difference or demonstrated mechanism. The older surface-only direction does not extend to the combined suitability metric. Do not use these to infer demographic decline or growth physiology.

## Rhizome calendar evidence audit (not used as an imputed trait)
CLO-PLA (Klimesova et al. 2017 DOI 10.1002/ecy.1745; https://clopla.ibot.cas.cz/about) contains annual lateral spread and bud-bank traits, not a verified monthly extension calendar for the entire 29-species roster. Field evidence for Phalaris arundinacea cultivated in Sweden shows seasonal rhizome biomass accrual after June into autumn (Xiong et al. 2009, https://doi.org/10.1080/09064710802154722). Phragmites australis UK habitat review describes horizontal shoots in late summer (https://www.marlin.ac.uk/habitats/detail/304/phragmites_australis_swamp_and_reed_b). These support distinguishing early/late rather than assuming a common spring elongation schedule. They do not measure annual horizontal extension timing in our populations and cannot be generalized to the other species. No flowering dates substituted for belowground growth.

## Reproduction
Source https://www.climatologylab.org/terraclimate.html (v1.1 metadata DOI 10.5281/zenodo.23961197, CC BY 4.0). Run download.py to obtain public NCSS subsets (same data version; metadata timestamps may change). For exact previous location-index and water layers see prior private hydrophase checkpoint, then private regional soil checkpoint with anonymous site×year×month climate arrays. Run moisture/metrics.py --reuse-climate from reconstructed working root, then moisture/fit.py, moisture/summary.py, moisture/replay.py --check. Source metrics.py imports previous hydrophase/metrics.py; all private coordinate rows remain omitted from Git. GitHub Actions solves the three main estimates for each of the full/compact/broad specifications from anonymous block Grams and checks deletion-moment contrasts; seasonal-window sensitivity uses moments only. It does not fetch private coordinates or independently rerun raster extraction.
