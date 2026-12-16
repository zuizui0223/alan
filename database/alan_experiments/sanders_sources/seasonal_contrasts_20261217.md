# Nine-week low-light response in the Sanders field experiment

[Workflow](../../../.github/workflows/alan-sanders-season.yml) · [Verified run](https://github.com/zuizui0223/alan/actions/runs/49933319667) · [Sanders, Gaston and van Veen (2018), EIDC, Open Government Licence](https://doi.org/10.5285/d30168d3-6cbb-4d75-b73c-276e6083a1fe) · [Paper](https://doi.org/10.1016/j.cub.2018.05.078)

Across nine weekly censuses the mean aphid count was 376.1 under low light and 619.8 under dark conditions (39.3% lower). Low-light means were lower in weeks 2–8. Weeks 4–6 accounted for 81.2% of the cumulative count difference (3 × 593.315 divided by 9 × 243.698). Counts include repeat observations. The absolute difference was greater in these weeks than in the six flanking weeks (−524.43, adjusted p=.02832). The middle window comparison was added after inspecting weekly results. The middle period ratio (0.610) was close to the full-period ratio (0.607). There is insufficient evidence here for a distinct peak in proportional suppression.

|Low minus dark|Full season|Weeks 4–6|Middle minus flanks|Week 9|
|---|---:|---:|---:|---:|
|Aphids, mean difference|−243.70|−593.31|−524.43|+12.67|
|Adjusted p|.01270|.01343|.02832|1|
|Aphids, mean log(1+count) difference|−.324|−.591|−.400|+.007|
|Adjusted p|.63232|.27661|.85059|1|
|Mummies, mean difference|−14.27|−26.26|−17.98|−2.39|
|Adjusted p|.09009|.07349|.25513|.99072|

Five of six blocks had lower seasonal aphid means under low light. The seasonal difference remains negative when dropping any one block. The log sensitivity gives less weight to high counts. Mummy abundance alone cannot establish parasitism rates. This experiment supplies no estimate of Hadena parasitism or seed rescue.

## Reproduction and limitations

Run the linked workflow. The EIDC ZIP byte digest changed between downloads. The population CSV matched the archived SHA256 in audit.json and both endpoints matched final_units.csv for all 48 cages. The workflow sums the same eight aphid and six mummy columns as extract_final.py and applies ab.factor. Cage 39 uses population labels. No biomass data included.

There are 432 observations of 48 cages over 6 blocks. High doses are descriptive here. In every block condition on the four high-dose positions and compare the average of 0.1, 1 and 5 lux against dark. Enumerate 4^6 possible dark positions under the sharp no-effect null for the four included treatments, keeping each cage trajectory intact. Report two-sided exact and max-statistic p values, studentized by permutation SD. Each endpoint and scale has its own family of 15 statistics. This exploratory correction does not cover all analyses in the project. The estimates differ from the original seasonal model and share the final week with terminal_dose_20261217.py.

## Run output

Endpoint 0 is aphids and 1 is mummies. Statistics 1–9 are weeks, 10 is the seasonal mean, 11–13 are consecutive thirds, 14 is late minus early, and 15 is middle minus flanking weeks.

```text
population csv 88eb61e4338e4b984f78a3f0869b6ebc60123a956e12223a53d65c066aab2c2f
ENDPOINT 0 weekly tuples (dark, low, high)
week 1 [12.667, 16.556, 24.875]
week 2 [49.667, 39.5, 68.042]
week 3 [117.833, 83.5, 116.167]
week 4 [1117.833, 792.722, 994.5]
week 5 [1615.0, 990.944, 1366.583]
week 6 [1835.0, 1004.222, 1389.5]
week 7 [586.333, 263.444, 408.917]
week 8 [186.833, 124.333, 134.042]
week 9 [56.667, 69.333, 179.833]
period 1 9 [619.7592592592592, 376.0617283950617] 0.6067867849921814
period 4 6 [1522.611111111111, 929.2962962962963] 0.6103306941049124
SCALE float difference, exact p, within-scale max p
stat 1 3.88889 0.33691 0.9668
stat 2 -10.16667 0.14185 0.63794
stat 3 -34.33333 0.00073 0.02515
stat 4 -325.11111 0.05688 0.53442
stat 5 -624.05556 0.00195 0.02563
stat 6 -830.77778 0.02026 0.14136
stat 7 -322.88889 0.02393 0.22339
stat 8 -62.5 0.83081 1
stat 9 12.66667 0.78052 1
stat 10 -243.69753 0.00146 0.0127
stat 11 -13.53704 0.01587 0.12769
stat 12 -593.31481 0.00073 0.01343
stat 13 -124.24074 0.15259 0.67139
stat 14 -110.7037 0.19995 0.78296
stat 15 -524.42593 0.00317 0.02832
block differences [-391.704, -341.704, -416.037, -246.741, 21.926, -87.926]
SCALE log1p difference, exact p, within-scale max p
stat 1 0.1586 0.47803 0.99463
stat 2 -0.19884 0.35669 0.95874
stat 3 -0.41605 0.00513 0.13159
stat 4 -0.37345 0.07202 0.44629
stat 5 -0.75944 0.03687 0.27612
stat 6 -0.64015 0.08325 0.49585
stat 7 -0.96422 0.05371 0.34375
stat 8 0.27019 0.69336 1
stat 9 0.00709 0.9939 1
stat 10 -0.32403 0.13892 0.63232
stat 11 -0.1521 0.32153 0.94067
stat 12 -0.59101 0.03638 0.27661
stat 13 -0.22898 0.63184 1
stat 14 -0.07688 0.88281 1
stat 15 -0.40048 0.23511 0.85059
block differences [-0.423, -0.51, -1.423, -0.523, 0.55, 0.385]
ENDPOINT 1 weekly tuples (dark, low, high)
week 1 [0.0, 0.0, 0.0]
week 2 [0.333, 1.167, 0.708]
week 3 [0.0, 0.556, 0.25]
week 4 [1.5, 2.278, 3.167]
week 5 [89.667, 54.556, 81.125]
week 6 [97.0, 52.556, 85.917]
week 7 [73.333, 32.667, 34.25]
week 8 [29.833, 21.833, 15.167]
week 9 [6.833, 4.444, 9.083]
period 1 9 [33.166666666666664, 18.895061728395063] 0.5697003536199517
period 4 6 [62.72222222222222, 36.46296296296296] 0.5813404192500738
SCALE float difference, exact p, within-scale max p
stat 1 0.0 1 1
stat 2 0.83333 0.0625 0.20752
stat 3 0.55556 0.15625 0.35352
stat 4 0.77778 0.59277 0.98755
stat 5 -35.11111 0.02002 0.1377
stat 6 -44.44444 0.01611 0.10474
stat 7 -40.66667 0.02271 0.14502
stat 8 -8.0 0.57886 0.99414
stat 9 -2.38889 0.53882 0.99072
stat 10 -14.2716 0.01709 0.09009
stat 11 0.46296 0.05078 0.1709
stat 12 -26.25926 0.00879 0.07349
stat 13 -17.01852 0.08911 0.45435
stat 14 -17.48148 0.0813 0.4375
stat 15 -17.98148 0.04785 0.25513
block differences [-23.37, -21.889, -46.37, 0.667, 2.222, 3.111]
SCALE log1p difference, exact p, within-scale max p
stat 1 0.0 1 1
stat 2 0.39748 0.04688 0.16846
stat 3 0.32115 0.15625 0.37695
stat 4 0.17695 0.6377 0.99731
stat 5 -0.4961 0.0376 0.21484
stat 6 -0.61717 0.07935 0.5083
stat 7 -0.78515 0.05811 0.32397
stat 8 -0.53102 0.39673 0.96289
stat 9 -0.06132 0.91211 1
stat 10 -0.17724 0.22583 0.79004
stat 11 0.23954 0.03516 0.16113
stat 12 -0.31211 0.06104 0.38818
stat 13 -0.45916 0.29565 0.89258
stat 14 -0.69871 0.14453 0.61157
stat 15 -0.20229 0.5 0.98804
block differences [-0.45, -0.138, -1.035, -0.002, 0.308, 0.254]
```
