# Landsat NDMI (public country-envelope overview) follow-up — 2026-12-29

## Scope and source

Tian et al. 2025, ESSD 17:741, DOI 10.5194/essd-17-741-2025, https://essd.copernicus.org/articles/17/741/2025/ and dataset DOI 10.5281/zenodo.10776891 (CC BY). EcoDataCube bimonthly Gao NDWI (=NIR-SWIR1 normalized difference, commonly NDMI); original 30 m source is cloud-masked, temporally reconstructed/gap-filled. This run uses source COG overview level 3 (240.004 × 240 m effective grid), **not native 30 m NDMI**. Public regions fixed independently of study site positions: UK [-9,49,2.5,62] and BE [2,49,7,52] WGS84 envelopes. Download all intersecting overview blocks of those broad regions, then join locally. No user-site coordinates or site-derived block requests used in the completed extraction. Native 30 m site-directed range acquisition was blocked pending authorization; it is not part of this result.

35 public bimonthly layers downloaded, all SHA256 of locally extracted arrays verified. May-June 2019 absent in published STAC and direct expected source returned HTTP 404. Main comparison retains five aligned years each: 2000,2001,2003,2004,2005 and 2017,2018,2020,2021,2022. Endpoint 2000 vs 2022 exploratory. No interpolation of missing 2019 layer by us. Source cell encoding (data-125)/125, 255 missing; values 251-254 outside physical range masked; COG overview resampling method not established. The source already applies temporal reconstruction, so its values are not raw cloud-free observations in every period.

Local 1-km square via 30m sample lattice assigned to underlying 240m overview cells (no additional spatial information); use fixed baseline land-cover and GLAD annual water masks from previous analysis, exclude initial permanent water >=90% within valid baseline pixels for nonperm and wetveg; wetveg weights only baseline wetland vegetation grid positions, but their NDMI is still mixed at 240m. Persistent mask is exploratory. >=10 lattice positions and >=50% paired support; each period requires valid >/=half of its source observations. Same sample lattice in both periods. No species-specific physiological moisture threshold, no root-zone moisture observations, no direct vegetative reproduction data.

## Observations and models

Matched5 May-Aug unweighted local descriptive:
- Nonpermanent-water-excluded landscape UK 1799: 0.2118→0.2308, 25.0% sites decrease; BE 1260: 0.1838→0.2109, 13.7%.
- Baseline wetveg-weighted UK 663: 0.1785→0.1932, 30.3%; BE 685: 0.1886→0.2095, 24.4%.
- Site observations clustered, no independent ecological inference from the above proportions.

Response is prior record-rate change, not absolute population abundance. Original species × 100-km block × initial light strata and site FE, fixed trait standardization, full covariate structure including original seasonal water loss/drying, wetland vegetation, fragmentation, grazing, climate, survey effort, pollination, height, offspring, and additional TerraClimate regional wetness duration change. Focal three-way interaction log rhizome spread SD × continuous light change (10 DN/decade) × NDMI decrease (0.1). Full models main, broad compact exploratory (omits grazing and grazing-availability restriction, condensed nuisance interactions). Spatial block deletion jackknife and Welch contrast as in earlier stages; Holm across two main full contrasts.

| spec | species | sites UK/BE | UK | BE | UK−BE [95% CI] | raw p |
|---|---:|---:|---:|---:|---:|---:|
| matched5 nonperm full | 29 | 520/884 | +5.38 | -10.25 | +15.63 [-16.89,48.15] | .326 |
| matched5 wetveg full | 22 | 142/397 | +52.78 | -1.53 | +54.31 [-289.94,398.56] | .733 |
| matched5 nonperm broad | 29 | 623/923 | +13.25 | -6.24 | +19.48 [5.17,33.79] | .010 |
| matched5 wetveg broad | 27 | 205/415 | +29.24 | -3.41 | +32.65 [-66.74,132.03] | .486 |

All 29 one-species exclusions for nonperm full/broad and all 22/27 wetveg exclusions retain a **positive** UK−BE contrast. This is opposite the earlier wetland-hydroperiod hypothesis; broad p=.010 is nominal, exploratory, not a primary finding. UK-BE full separate seasonal estimates all positive but not significant (3-4: +16.78; 5-6: +7.92; 7-8: +7.14 nonperm). Endpoint contrasts similarly positive and uncertain. Adding only complete paired seasonal-water duration severely reduces support and UK full target is not identifiable. Binary light broad contrast positive but uncertain. The results do not establish a protective effect of declining NDMI or direct effects of lights. The source overview resolution mixes wetland and other habitat; native 30m NDMI evaluation still outstanding.

## Reproduction

public_regions.py uses **public regions only**; no site files read. Local processing local_extract.py, metrics.py, fit.py, summary.py requires previous private checkpoint and original local inputs, or the private NDMI checkpoint with anonymous local windows and site IDs. Public output from GitHub contains only aggregated site descriptive summaries, sufficient block-Gram statistics and deletion moments, no site coordinates/rows. GitHub Actions refits matched5 main and broad primary models from anonymous block Grams and checks all contrast results; endpoint / secondary models use saved sufficient moments (no direct remote reconstruction in Actions).
