# Macgregor et al. (2019) – pollinator access and lighting duration in Silene latifolia

The Yorkshire experiment measured whether flowers set seed and the seed count and dry mass of intact, successful capsules. Lights and pollinator access were manipulated. It did not count flower visits, identify an individual daytime insect as a substitute for a missing night visit, or manipulate site moisture. Plants were placed on arable margins beside a ditch and hedge.

Five lamp treatments (unlit, high-pressure sodium or LED each full-night or part-night) rotated among five plots over four four-day experimental runs at one farm. Some of the 169 female plants were reused. There were 417 flowers, including 194 counted as successfully pollinated. The authors included damaged capsules with inferred prior seed set among these successes. They measured seed count and mass only for the remaining 148 intact successful capsules. Forty-six capsules were parasitized and larvae could move among capsules in the greenhouse. Similar conditional seed counts do not establish similar realized seed output per assigned flower. [Primary study, methods and Figs 2–4](https://doi.org/10.1002/ecs2.2550)

## Additional quantitative extraction

The values below are digitized model predictions in Fig. 4 and the light/dark ratio within each panel. They are estimates adjusted over caging, distance and reuse. Full and part-night analyses used different subsets of a common study with overlapping control observations. The fitted dark values need not coincide. The published omnibus model found no clear five-level lighting treatment by four-level caging interaction. Neither this result nor Fig. 4 estimates a zero interaction from these data.

| Regime | Probability of seed set, light / dark | Absolute change | Relative response | Seeds per intact successful capsule, light / dark | Relative response |
|---|---|---:|---:|---|---:|
| Full night | 53.35% / 36.61% | +16.74 percentage points | 1.457 | 71.07 / 69.57 | 1.022 |
| Part night (switch-off at midnight) | 30.58% / 32.37% | −1.79 percentage points | 0.945 | 74.17 / 69.47 | 1.068 |

The authors found higher seed-setting probability under full-night lighting versus its unlit control. The part-night contrast and both relative counts conditional on capsule success showed no clear treatment effect. The 12 arm predictions and their printed 95% intervals are available in the arm CSV. Their joint covariance is unavailable. No interval was calculated for a ratio from the arm error bars. The five plots and four runs cannot be counted as distinct studies. The published figure precision supports reporting percentages to roughly the nearest 0.1–0.2 points.

Across all lamp conditions combined, 72.0% of openly exposed flowers, 52.8% of night-only flowers, and 37.6% of day-only flowers set seed. The marginal day-access difference comparing open with night-only was +19.2 percentage points. Open versus day-only was +34.4 percentage points. Both comparisons pool light and dark conditions, unlike a daytime buffering contrast, which would require at least four cells (open versus night-only in both lit and dark). Pooling also weights cage treatments according to their sampling in this single experiment. For calculating a light × day-access contrast, the physical plot, run, plant and treatment data, or a reported directly estimated contrast and uncertainty, are needed.

## Reproduction and source checks

Download the [original White Rose repository PDF](https://eprints.whiterose.ac.uk/id/eprint/149121/1/Macgregor_et_al_2019_Ecosphere.pdf), SHA-256 `e0f83cc2086f2f494f175b0d1eee8495cf9153dd62f9ca7f35338ff9e5f1ad1c`. Run with Python, NumPy, PyMuPDF and Pillow.

```sh
python replay_macgregor.py /path/to/Macgregor_et_al_2019_Ecosphere.pdf /path/to/output
```

The script verifies the original PDF, locates the embedded Fig. 4 raster on journal page 10, reads the printed tick marks for each linear axis and recovers the tops of the bars and their uncertainty bars. Positions were compared with the plotted fills and labels. The two output files have one row per endpoint, regime and arm (arm_predictions), or endpoint and regime (contrasts). Previously documented access margins, directions of tests and capsule denominators remain separate from this quantitative figure extraction.

The [published R script](https://github.com/CallumJMacgregor/BioassayPaper/blob/b94e4618658d4a51f9ece36f70916229ff2aadf9/FinalScripts.R) shows a full pollinator-access × lighting analysis before nonsignificant interactions were removed. Fig. 4 uses separate subset models and the effects package to construct predictions. The versioned Zenodo archive and full reachable histories of [BioassayPaper](https://github.com/CallumJMacgregor/BioassayPaper) (6 commits, head b94e461) and [Chapter-3](https://github.com/CallumJMacgregor/Chapter-3) (27, head 624eca6) contain scripts, but no CSVs of plant and plot-level caging cells. This is a result from an existing physical experiment, with no increase in independent study count.
