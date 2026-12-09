# Numerical verification supplement (author-review copy)

Associated manuscript: *Plants declining in recording frequency at brightening sites have higher moisture affinities*.

Run with Python 3.11+ and numpy, pandas, scipy:

    python -m pip install numpy pandas scipy
    python verify_review_evidence.py .

This small archive contains sufficient aggregate statistics, not the original survey database. The verification script repeats the following existing calculations without additional model selection.

| Files | What can be checked |
|---|---|
| moisture_strata.csv | Matched weighted moisture difference, indicator-class percentages, and exclusion of the two largest candidate regions. Stratum totals and counts are sufficient statistics; regional codes are replaced with labels. |
| geographical_strata.csv, geographical_counts.csv, geographical_candidate_overlap.csv | Geographically separated matched differences, candidate counts and 2×2 overlap test; all and other-declining reference comparisons. |
| uk_cluster_moments.csv, uk_wetland_direction.csv | OLS slope with finite-sample corrected pixel-cluster variance and t interval from sums of x, y, x² and xy, and the six consistently brightening wetland plots' aggregate change. Pixel/plot identifiers and individual records are excluded. |
| site_prediction_block_losses.csv | Held-out prediction mean squared errors, percentage improvement and paired block bootstrap intervals (5,000 draws with the archived seed). Block numbers are arbitrary labels. |
| archived_*.csv | Retained original adjusted estimates, permutation results, and supplementary turnover estimates. These are checkable against the manuscript, not independently refitted from this archive. |
| life_history_support_stop.json | Receipt for the previously completed original-source necessary-support bound (maximum 8 short-lived taxa against a fixed minimum of 10). No fitted life-history coefficient exists. |
| verified_results.json, SHA256SUMS.json | Calculated verification results and archive integrity manifest. |

No station or taxon keys, precise geographical coordinates, individual-level observations, licensed plant trait workbooks or individual site prediction rows are included. These aggregates are not a substitute for a full source-data and code archive; they do not reproduce original GBIF extraction, candidate selection, the environment-adjusted model, original permutation draws or published experiments from first principles. The environmental covariate medians by species are not included because the original input file is unavailable in the shared repository. Archive sharing and any journal submission require author approval.

## Original data attribution

- GBIF snapshot: https://doi.org/10.15468/dl.jeesns
- European plant indicator values: https://doi.org/10.1111/jvs.13168
- NPMS 2015–2025: National Plant Monitoring Scheme (2026). National Plant Monitoring Scheme survey data (2015–2025). NERC EDS Environmental Information Data Centre. https://doi.org/10.5285/64caeed0-160f-48f1-b182-cd24a1d7dca8 (Open Government Licence).
- Night-light rasters: https://doi.org/10.6084/m9.figshare.9828827.v10
- The National Plant Monitoring Scheme (NPMS) is organised and funded by the UK Centre for Ecology & Hydrology, Botanical Society of Britain and Ireland, Plantlife and the Joint Nature Conservation Committee. The NPMS is indebted to all volunteers who contribute data to the scheme.
