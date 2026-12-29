# Native 30 m Landsat NDMI replication (2026-12-29)

## Source and geographic privacy

Tian et al. (2025), ESSD 17:741, DOI 10.5194/essd-17-741-2025, dataset DOI 10.5281/zenodo.10776891. Bimonthly reconstructed Gao NDWI (NDMI, NIR-SWIR1 normalized difference), native EPSG:3035 30m COG, not the 240m overview. Source codes 0–250 map to -1..1 via (code-125)/125; 255 missing, 251–254 invalid. Reconstruction by source authors is not same as direct cloud-free raw observations.

Public boundaries: Natural Earth Admin 0 Countries 1:10m, https://www.naturalearthdata.com/downloads/10m-cultural-vectors/10m-admin-0-countries/ ; geometry downloaded from https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_10m_admin_0_countries.geojson, subset to United Kingdom and Belgium only. Committed public geometry and hash freeze exact version. Rasterize whole-country geometries at 1024 × 1024 COG tile level, all touched, plus one full tile halo. Exactly 684 public tiles per layer, selection independent of any plant site data. Public downloader does not open any site table. Entire public tile archive completed before offline local joining, then discarded to save disk. No private coordinates or site-selected requests sent. Offline extraction validates complete coverage of all 3,747,275 local sample positions (3,059 × 35 × 35).

Primary period: May–August, 2000, 2001, 2003, 2004, 2005 vs 2017, 2018, 2020, 2021, 2022. Same years as previous 240m analysis: missing May–June 2019 (published STAC lacks asset) and matching 2002 excluded rather than imputed. Endpoint 2000 vs 2022 also evaluates March–April and individual summer bimesters. 22 native source layers. No additional reconstructed spring layers for five-year period.

Use prior fixed baseline non-permanent-water mask and wetland vegetation subset, local square ±500m, minimum 10 30m pixels, at least 50% paired valid pixels; each period needs at least half source observations. Drought proxy is NDMI decline, not direct soil moisture or hydroperiod, not root-zone physiological exposure. Landscape NDMI can also respond to vegetation composition/biomass. Source scale 30m, masks are reprojected from prior GLAD grid. Paired-resolution fits require the same eligible species/site records, but native and overview valid-pixel subsets can differ. 

Response is previous record-rate change, not population abundance or local extinction. Same full fixed-effect design and standardization as ndmi240, including survey effort, climate, land conversion, total wetland vegetation, fragmentation, grazing, pollination, plant height, offspring, regional soil-water duration; exposure/drying controls and light interactions as earlier. Broad fit removes grazing requirement and condenses controls, exploratory. Target = log annual rhizome spread (1 SD) × continuous light change (10 DN/decade) × NDMI decline (0.1); full matched-five two masks planned, Holm correction; spatial block deletion jackknife/Welch contrast as earlier. All country comparisons use common species pool and balanced original light strata. No measured vegetative reproduction duration.

## Reproduction

Public acquisition and local extraction are separate scripts; input occurrence tables and extracted per-site pixels remain private. `run_public.sh` and `run_matched5.sh` reproduce required public archive downloads and local join with previous private inputs. `audit.py` verifies SHA256 of each extracted native array, `metrics.py` calculates metrics, `fit.py` estimates models. Public GitHub contains aggregate data only, not coordinates, site rows or anonymous local pixel windows. Actions refits matched-five primary/broad from spatial block Grams and checks all estimates from saved deletion moments and paired-support counts; it does not independently retrieve sensitive source observations.

## Results

22 layers verified (5,839,002,320 downloaded range bytes), same 684 public blocks each. All 3,059 site windows fully spatially covered; validity determined separately by layer. Matched5 summer site descriptive (unweighted sites):
- Nonperm UK 1798 sites, mean NDMI .21330→.23312 (24.2% decline); BE 1260, .18507→.21237 (14.0%).
- Wetveg UK 663, .17655→.19476 (30.9% decline); BE 684, .20114→.22094 (30.3%).
- Matched-site native vs overview drying correlations nonperm UK .9915, BE .9948; wetveg UK .8153, BE .8827. Wetveg sign agreement UK .8472, BE .8728.

| Match5 summer | Species | Sites UK/BE | UK | BE | UK−BE [95% CI] | p |
|---|---:|---:|---:|---:|---:|---:|
| Nonperm full | 29 | 520/884 | +6.61 | −10.11 | +16.72 [−14.14,47.57] | .270 |
| Wetveg full | 22 | 140/397 | +11.02 | +9.30 | +1.72 [−202.54,205.98] | .986 |
| Nonperm broad | 29 | 623/923 | see results.csv | see results.csv | +19.38 [4.09,34.68] | .0156 |
| Wetveg broad | 27 | 203/415 | see results.csv | see results.csv | +15.34 [−60.09,90.77] | .664 |

Matched5 native full Holm-adjusted p .541 and .986, respectively. Nonperm full and broad retain positive UK−BE under all 29 single-species omissions; wetveg broad all 27 positive, wetveg full signs vary (−25.91 to +33.75). Broad nonperm p=.0156 is exploratory, uncorrected and direction opposite the proposed UK stronger negative effect. Matched five wetveg native vs 240m on identical site/species support: UK−BE +1.72 vs +56.91, both imprecise. Native endpoint wetveg full gap −5.52 (p=.933), nonperm full +4.63 (p=.576). No stable evidence that NDMI decline × ALAN × rhizome spread is more negative in UK. Weak precision in wetveg full (UK 11 blocks; BE 7); neither equivalent effects nor mechanistic absence established. No direct test of hydroperiod shortening or reproduction timing from NDMI alone.
