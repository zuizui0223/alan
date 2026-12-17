# Species contributions to low-light aphid abundance and peak counts

[Workflow](../../../.github/workflows/alan-sanders-peak.yml) · [Successful run](https://github.com/zuizui0223/alan/actions/runs/49987509409) · [Previous analysis](seasonal_contrasts_20261217.md)

Sanders, Gaston and van Veen (2018), [EIDC](https://doi.org/10.5285/d30168d3-6cbb-4d75-b73c-276e6083a1fe), Open Government Licence. The [paper](https://doi.org/10.1016/j.cub.2018.05.078) already describes a strong Megoura response. This exploratory decomposition uses the same experiment.

## Findings

Under 0.1, 1 and 5 lux the seasonal mean fell 39.3% relative to darkness. Megoura viciae fell by 254.59 individuals per cage per census, exceeding the combined decline of 243.70. The other three species together rose by 10.90 on average with substantial uncertainty. The mean within-cage share of Megoura over nine surveys fell by 27.65 percentage points. Differences among species in absolute counts can reflect baseline abundance. The log ratio of seasonal mean Megoura to the combined others, after adding one to both counts, also declined.

|Cage metric|Dark|Low light|Holm p across 14|
|---|---:|---:|---:|
|Mean total|619.76|376.06|.0190|
|Mean M. viciae|450.26|195.67|.0190|
|Mean A. pisum|103.67|70.91|.9160|
|Mean A. fabae|41.56|54.40|1|
|Mean S. avenae|24.28|55.09|.9160|
|Mean without Megoura|169.50|180.40|1|
|Peak total|2596.67|1423.39|.0103|
|Peak Megoura|1881.67|853.28|.0190|
|Peak without Megoura|715.00|668.39|1|
|Week of peak|5.50|5.28|1|
|Abundance-weighted week|5.40|5.31|1|
|Megoura fraction|.714|.437|.0317|
|log(1 + peak total)|7.848|7.057|.1328|
|Log ratio with offset|.940|−.368|.0330|

Peaks are maxima over nine weekly censuses per cage, then averaged. Subgroup maxima may occur in different weeks and cannot be added. Timing uses the mean week across tied maxima. The observed total peak was lower at each low dose than in the corresponding dark cage in all six blocks. The six dose-specific contrasts (three doses by two endpoints) are exploratory, with minimum two-sided pair-swap p=.03125 and no individual comparison passing Holm across six. No optimal dose or monotone relationship follows. Timing differences remain unresolved at weekly resolution.

## Reproduction and scope

The workflow checks the original CSV digest, validates all 432 cage-weeks, recomputes the four species including winged counts and sampling factors, and checks the final census and seasonal contrast. Comparisons use the 24 cages assigned dark or low light in six blocks. High-dose positions are held fixed. All 4^6 possible dark assignments preserve entire trajectories. Two-sided exact tests use absolute differences of means under the sharp null. Table p values apply Holm to eight initial and six follow-up outcomes jointly. Follow-ups were selected after examining the data. Multiplicity outside this analysis is unaccounted for. Removing a species is arithmetic, with no experimental removal. Neither parasitoid mediation nor transfer to pollination is identified.

## Output key

RESULT columns are dark, 0.1, 1, 5 lux, pooled low, low minus dark, exact p, block deletion minimum and maximum, initial eight-test Holm p. RESULT2 gives dark, pooled low, difference, exact p and follow-up six-test Holm p. RESULT14 is combined Holm in printed RESULT then RESULT2 order. DOSE gives zero-based index 4 for peak or 7 for mean, lux, difference and raw paired p. OMIT gives remaining low/dark ratio. BLOCK arrays follow dose order with the first eight metrics in RESULT order.

```text
population csv 88eb61e4338e4b984f78a3f0869b6ebc60123a956e12223a53d65c066aab2c2f
RESULT M.v 450.259259 162.518519 231.12963 193.351852 195.666667 -254.592593 0.001465 -309.837037 -203.903704 0.010254
RESULT A.p 103.666667 52.537037 67.018519 93.166667 70.907407 -32.759259 0.139893 -44.859259 -21.177778 0.654297
RESULT A.f 41.555556 43.12963 50.037037 70.018519 54.395062 12.839506 0.464844 -0.125926 21.888889 1
RESULT S.a 24.277778 68.555556 42.759259 53.962963 55.092593 30.814815 0.130859 22.725926 39.659259 0.654297
RESULT peak 2596.666667 1083.166667 1490.166667 1696.833333 1423.388889 -1173.277778 0.000732 -1269.933333 -993.933333 0.005859
RESULT peak_week 5.5 5.166667 5.333333 5.333333 5.277778 -0.222222 0.78125 -0.333333 -0.066667 1
RESULT centroid 5.401418 5.285799 5.354059 5.296081 5.31198 -0.089438 0.514648 -0.228252 0.036176 1
RESULT mean 619.759259 326.740741 390.944444 410.5 376.061728 -243.697531 0.001465 -296.822222 -209.22963 0.010254
DOSE 4 0.1 -1513.5 0.03125
DOSE 4 1 -1106.5 0.03125
DOSE 4 5 -899.8333 0.03125
DOSE 7 0.1 -293.0185 0.0625
DOSE 7 1 -228.8148 0.0625
DOSE 7 5 -209.2593 0.0625
OMIT M.v 1.06428
OMIT A.p 0.59128
OMIT A.f 0.55632
OMIT S.a 0.53901
BLOCK 1 [[464.89, 93.22, 86.89, 3.78, 2980.0, 6, 5.46, 648.78], [27.44, 79.11, 48.33, 47.0, 680.0, 6, 4.99, 201.89], [79.44, 34.56, 35.67, 14.0, 640.0, 4, 4.91, 163.67], [29.33, 202.89, 79.44, 94.0, 1410.0, 5, 5.19, 405.67]]
BLOCK 2 [[365.56, 122.89, 48.78, 29.11, 2240.0, 6, 5.6, 566.33], [43.56, 57.56, 30.22, 120.33, 880.0, 6, 5.18, 251.67], [235.11, 35.11, 50.56, 49.33, 1140.0, 6, 5.68, 370.11], [10.11, 4.0, 36.22, 1.78, 120.0, 6, 5.33, 52.11]]
BLOCK 3 [[562.0, 85.78, 34.67, 46.89, 2300.0, 6, 6.11, 729.33], [75.33, 56.0, 41.78, 9.67, 780.0, 6, 5.38, 182.78], [22.67, 157.56, 115.56, 3.89, 1500.0, 6, 5.39, 299.67], [63.89, 127.0, 179.67, 86.89, 2160.0, 6, 5.41, 457.44]]
BLOCK 4 [[374.67, 125.0, 41.11, 2.22, 2180.0, 6, 5.65, 543.0], [53.11, 27.44, 75.22, 0.89, 411.0, 4, 5.53, 156.67], [205.89, 98.0, 42.44, 37.0, 1766.0, 6, 5.52, 383.33], [163.11, 61.11, 87.0, 37.56, 1920.0, 6, 5.6, 348.78]]
BLOCK 5 [[275.78, 106.78, 18.33, 39.11, 2440.0, 5, 4.94, 440.0], [317.0, 42.0, 43.44, 110.22, 1740.0, 5, 5.49, 512.67], [364.22, 40.11, 51.22, 19.44, 2210.0, 5, 4.99, 475.0], [211.0, 83.11, 31.78, 72.22, 1300.0, 5, 5.28, 398.11]]
BLOCK 6 [[658.67, 88.33, 19.56, 24.56, 3440.0, 4, 4.64, 791.11], [458.67, 53.11, 19.78, 123.22, 2008.0, 4, 5.14, 654.78], [479.44, 36.78, 4.78, 132.89, 1685.0, 5, 5.63, 653.89], [682.67, 80.89, 6.0, 31.33, 3271.0, 4, 4.96, 800.89]]
RESULT2 other_mean 169.5 180.395062 10.895062 0.796143 1
RESULT2 other_peak 715.0 668.388889 -46.611111 0.827393 1
RESULT2 mv_peak 1881.666667 853.277778 -1028.388889 0.001465 0.008789
RESULT2 mv_share 0.713659 0.437136 -0.276522 0.003174 0.015869
RESULT2 log_peak 7.847835 7.057198 -0.790637 0.016602 0.049805
RESULT2 log_balance 0.939886 -0.367795 -1.307681 0.003662 0.015869
RESULT14 [0.01904296875, 0.916015625, 1, 0.916015625, 0.01025390625, 1, 1, 0.01904296875, 1, 1, 0.01904296875, 0.03173828125, 0.1328125, 0.032958984375]
```
