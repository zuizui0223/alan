# Flowering-stage composition and observation bias (2026-12-02)

New computed result on seven previously transcribed COMPADRE matrices, three species and three original studies. No new matrix or image observation acquired. See [source pilot and attribution](ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md) and [stage-specific perturbations](ALAN_COMPADRE_STAGE_SPECIFIC_20261202.md). Data source terms: CC BY-SA 4.0; original citations retained there.

## Estimand and results

Let p0 be the fraction of active stages that are flowering stages at the baseline stable stage distribution. From the committed stage-specific trajectories, let rA(t) and rB(t) be active and flowering abundance ratios relative to the unperturbed projection. Then p(t)=p0*rB(t)/rA(t). Baseline composition is constant in this deterministic, stationary, stable-start projection. Recompute p0 using 2000 power iterations, verifying baseline lambda against the published value within 2e-5. The calculation was executed on the seven original transcriptions and the previously committed 13% F and endpoint-matched U trajectories.

The 10-year active loss is matched between persistent 13% F reduction and active-origin U reduction, using the earlier fitted hypothetical perturbations. At years 1,3,5,10,20, p(t)-p0 is positive under F and negative under active-origin U in all seven matrices; these are not seven independent species. At year 3:

| Matrix | Baseline flowering fraction | F change (pp) | Matched active-origin U change (pp) | F odds ratio | U odds ratio |
|---|---:|---:|---:|---:|---:|
|245732|.4317|.587|-.008|1.0242|.9997|
|245728|.1011|.738|-.096|1.0819|.9895|
|245735|.1494|.730|-.063|1.0579|.9950|
|244960|.1593|.617|-.070|1.0464|.9948|
|244964|.2204|.631|-.039|1.0370|.9977|
|244968|.3847|1.607|-.165|1.0697|.9930|
|242350|.0102|.028|-.013|1.0275|.9874|

The two attainable endpoint-matched propagule-exit perturbations give positive shifts +.592 and +.770 pp, similar to F. Thus stage composition is potentially informative about U versus F/early recruitment, not sufficient to identify pollination vs establishment. Active-origin U includes seedlings and all other active stages, not adult mortality only. Flowering-stage membership in a projection matrix is not a count of flowers, fruit, or a photographic label. Stage definitions, other perturbations, nonlinear density dependence, and nonstable start may alter predictions.

## Observation process

If dF and dN are the probabilities of recording flowering and nonflowering active individuals, observed odds = true odds * (dF/dN). For the change in odds, the observed OR equals the biological OR times the change in relative detection. A constant preference cancels in this ideal comparison; a temporal or exposure-dependent preference does not. This is an algebraic sensitivity, not evidence that the detection probabilities are known. Year-3 F positive signal is canceled by only 2.36–7.57% relative decrease in dF/dN. The U negative signal is canceled by only approximately 0.03–1.27% relative increase. Consequently, opportunistic photo data cannot by themselves support a confident demographic mechanism from these small changes. Structured individual phenology monitoring takes priority for the flowering fraction. The direction under F should not be confused with increased reproductive output.

Executed output: [CSV](../results/compadre_flowering_observation_20261202.csv) (commit 3303ddb6cb4a76f016ccbe8b5a67045fb1567bcf). No confidence intervals or causal effects inferred. [Macro source and estimand plan](ALAN_PHENOLOGY_MACRO_SOURCE_PLAN_20261202.md). Main unchanged.
