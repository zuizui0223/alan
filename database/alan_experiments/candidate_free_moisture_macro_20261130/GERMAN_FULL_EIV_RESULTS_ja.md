# Full original EIV: German vegetation resurvey extension

[Successful run 46311555019](https://github.com/zuizui0223/alan/actions/runs/46311555019), job 141498875833, head cf87beb1cbe24f7e670d0ff5eaff49c29bea1df8. Author EIV CSV exact historical SHA256, 8908 rows/8032 numeric valid unique names. Full direct-name join to herb layer: 998/1762 vs frozen 622/1762. Shared 1790 names across trait tables, no numeric conflict. No unverified synonym or imputed F. Exact-name missingness remains. All 1992/1999/2000 windows and group thresholds retained. Frozen and wide cohorts overlap, not independent.

|Window|Full F>7 vs <=7 min1 plots|Plot-weighted cover gap|Full continuous gradient plots|Baseline-adjusted gradient plot mean|
|---|---:|---:|---:|---:|
|1992+|355|+0.630|693|-0.093|
|1999+|181|+0.364|461|-0.289|
|2000+|171|+0.286|449|-0.356|

Group gap sign for 1999+ changes from -0.710 frozen to +0.364 full, and 2000+ -0.739 to +0.286. 1999+ full project-equal baseline-adjusted continuous gradient -0.026, contrasting plot-weighted -0.289. Not a robust unconditional moisture-specific decline.

1992+ continuous full 50km light slope on baseline-adjusted gradient -0.176 [-0.473,0.122], 129 units/19 blocks/13 projects. 1999+ full water-complete gradient 460 plots/91 coordinates/98 project-coordinate-year pairs, 50km informative 87 units/12 blocks/8 projects. Light alone on same support +0.088 [-1.024,1.200], water adjusted +0.058 [-1.125,1.241]. Light × water area change +1.613 [-0.901,4.127], detection frequency +2.555 [-0.802,5.913] per 10DN x 1pp. All 3 block scales positive in full continuous raw and adjusted gradients; all intervals include zero. Effective project information for primary 50km area interaction 3.73 and frequency 3.67. Frozen continuous results near zero or negative. Full 1999+ F>7 group gap model at 100km only, area interaction -2.719 [-9.991,4.552], frequency -3.637 [-14.492,7.217]. Two response formulations differ, geographic overlap, no unified coefficient. Some project-cluster light-only categorical intervals exclude zero (1992+ 25/50km; 1999+100km), corresponding spatial intervals include zero and effective projects small; retain both, not confirmatory. No climate/built adjustment in this German exercise. No pooled meta-analysis with GBIF record-rate outcomes. Main unchanged.

Verified full logs in german_full_eiv_verified_summary.json; all output and raster source receipts in successful artifact. Next apply full EIV exact-name coverage to previously transcribed experiments with strict experimental-unit support. 
