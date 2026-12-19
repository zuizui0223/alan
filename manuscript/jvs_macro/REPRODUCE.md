# Rebuilding the UK figure

The fixed cohort has 97 inventory plots at which candidate and reference wet-affinity species were present at baseline. Rebuild the table before reproducing the cover comparison. Use the [NPMS 2015–2025 ZIP](https://doi.org/10.5285/64caeed0-160f-48f1-b182-cd24a1d7dca8), the [harmonized night-light rasters v10](https://doi.org/10.6084/m9.figshare.9828827.v10) for 2014–2024, and the tracked species roster in results/all_species_forest/wet_reproduction/species.csv. The code reads the archive directly.

From the repository root, using Python with pandas, numpy, rasterio, and statsmodels:

    python scripts/npms_inventory_cohort.py NPMS.zip light_directory rebuilt_cohort.csv
    python -c "import pandas as p; p.testing.assert_frame_equal(p.read_csv('rebuilt_cohort.csv'),p.read_csv('docs/ALAN_NPMS_INVENTORY_REDETECTION.csv'))"
    python scripts/npms_inventory_recorded_cover.py NPMS.zip

The comparison verifies baseline and revisit IDs, years, habitat, centre-pixel DN change, window classification, taxon denominators, redetections and pixel IDs. The cover script reconstructs docs/ALAN_NPMS_INVENTORY_RECORDED_COVER.csv from the verified cohort and reports the slope and clustered interval. See the manuscript caption for the interpretation of recorded zeros. To render all three main figures use the figure script with the acquisition directory containing annual.duckdb and countries.zip:

    python manuscript/jvs_macro/figures.py path/to/gbif_annual

The plots are observational units. This replay does not independently validate the biological process or establish absence of overlapping records across recording schemes.

The figure script also uses matplotlib, pyshp, and duckdb. It checks 5,360 unique mapped coordinates and orders them by identifier before drawing overlapping points. Figure 3 fits the continuous light-change slope using 37 complete wetland plots, with uncertainty clustered over 31 centre pixels. The six plots in panel b are a subset of those 37. Of the original 39 wetland plots, one consistently brightening plot and one unchanged plot lack a complete cover contrast.

## Exploratory comparisons reported in the manuscript

The moth-pollen estimate is the row with `panel=long`, `adjustment=base`, `plant=seven_site_mean` and `land=all` in [site_contrasts.csv](../../results/all_species_forest/seven_moth/site_contrasts.csv). [The source description](../../results/all_species_forest/seven_moth/README.md) identifies the seven focal plants, the comparison pool, the site definition, the units and the analysis scripts. The original pollen evidence is [Walton et al., supplementary table S3](https://doi.org/10.6084/m9.figshare.12203336.v1).

Life-history exploratory estimates are retained in their analysis branch only. The single locked [temporal holdout protocol](https://github.com/zuizui0223/alan/blob/9e6247bac278ad7ba869e87811cbc50dca301113/manuscript/mechanism_comparison/FINAL_LIFE_HISTORY_HOLDOUT_20261204.md) was closed without fitting its coefficient: the original historical snapshot and identical FloraVeg workbook establish a necessary-support upper bound of eight short-lived taxa against the frozen minimum of ten. [Original source recovery audit and code](https://github.com/zuizui0223/alan/blob/e6590df5a3abef527d88d3911b36b5ef626e1e94/manuscript/mechanism_comparison/FINAL_INPUT_RECOVERY_20261207.md), [successful complete scan](https://github.com/zuizui0223/alan/actions/runs/47738577687), and [actual aggregate receipt](final_life_history_support_bound_receipt.json). No response model was fitted, and no empirical result.json from the unrealized regression was invented. No other life-history model is to be substituted. The [cabbage thistle crosswalk](https://github.com/zuizui0223/alan/blob/9e6247bac278ad7ba869e87811cbc50dca301113/manuscript/mechanism_comparison/CIRSIUM_PATHWAYS_ja.md) identifies the Swiss reproductive endpoints and recording-site comparison.

The geographical scope analysis is documented in [nonuk transfer](../mechanism_comparison/nonuk_transfer_20261204/README_ja.md), including source inputs, regional screens, matched comparisons and verification commands. [Supplementary pathways](SUPPLEMENT_PATHWAYS.md) lists the pinned evidence sources. It is not a new meta-analysis or independent replay.

### Purple loosestrife as a species-level check

The site estimate is the `plant=Lythrum salicaria` row of `site_contrasts.csv` under the same long, base, all-land conditions as the pooled seven-species row. The 133-species pool excludes all seven focal plants. At any one station, only reference species recorded there at least once enter its mean. Reconstruct the two groups from the [baseline species table](../../results/all_species_forest/wet_reproduction/species.csv) and use the long-panel fit in [the site comparison](../../scripts/analysis/alan_seven_sites.py). The species was chosen here for the availability of a field pollen-addition experiment. Its light contrast is one of the seven previously examined and shares observations with the group result.

[Waites and Ågren (2004)](https://doi.org/10.1111/j.0022-0477.2004.00893.x) studied one Swedish archipelago. From their Table 1, daytime visitation, stigma pollen, open seed output and supplemental seed output were all recorded in 1997 in populations 1, 2, 3, 28, 30, 33, 34 and 41. No population had all four records in the other two years. The visitation regression in the pollen-deposition results used these eight population means and observations made from 09:00 to 14:00. The authors' reported annual mean limitation indices are means of population-specific values of 1 minus the ratio of natural to supplemented seeds per flower (10 populations in 1996, 11 in 1997). The same islands can contribute in both years. Table 5 lists the subset with at least five experimental plants. Its 13 population-year differences across eight distinct populations were all positive, from 9.2 to 71.1 additional seeds per flower. These summaries describe one experiment. The report supplies an archipelago location; the study included no lighting treatment, spider exclusion, nighttime visitor census or seedling follow-up.

[Welling and Becker (1990)](https://doi.org/10.1016/0304-3770%2890%2990014-C) measured seedling emergence after experimental burial in North America. The Swedish pollen-addition and North American burial experiments are linked only by species. The named-species recording contrast uses the long-term GBIF archive. Combining the three numerically would imply an exposure and a shared population history that these sources do not provide.

### Comparing mechanism-related predictors at shared sites

The [frozen analysis, site inputs and code](https://github.com/zuizui0223/alan/tree/0b7eac0fefc1eb37af9a993b8426061a194b9df6/manuscript/mechanism_comparison) specify the 1999–2023 cohort, the 1-km water-distance cap and the baseline site covariates. The [site predictions](https://github.com/zuizui0223/alan/blob/0b7eac0fefc1eb37af9a993b8426061a194b9df6/manuscript/mechanism_comparison/joint_sites_predictions.csv) are from leave-one-block-out ridge models. The outcome is a within-site difference in decadal recording trends. The score is 100 × (baseline MSE − augmented MSE) / baseline MSE, with sites equally weighted. The baseline MSE was 65.64. Negative values indicate poorer geographical prediction. Intervals resample the 52 evaluation blocks, with fitted predictions fixed.

| Added predictor set | Error reduction (%) | 95% block interval (%) |
| --- | ---: | ---: |
| Initial distance to open water | +0.31 | -1.07 to +1.53 |
| Initial water area and detection frequency | -0.25 | -0.90 to +0.38 |
| Change in water area and detection frequency | -0.80 | -1.67 to -0.26 |
| Insect pollination | -0.54 | -1.06 to -0.21 |
| Self-incompatibility | -0.13 | -1.93 to +1.00 |
| Pollen carried by moths | -0.39 | -0.63 to -0.23 |
| Moth visitor linked to spider prey | +0.32 | -1.15 to +1.47 |
| All seven sets together | -1.86 | -5.28 to +0.84 |

The moth–spider indicator measures whether the literature connects a plant to a spider through a named moth visitor. All biological indicators are differences between groups in shares of baseline plants with positive records. Incomplete documentation can weaken predictive performance. The design estimates neither the fraction of the moisture-affinity difference attributable to a mechanism nor the effect of changing predation at a site.
