# Stage-specific demographic sensitivity and endpoint-equivalent trajectories (2026-12-02)

New calculation on the seven previously transcribed empirical COMPADRE matrices (3 species, 3 original studies), not a new source acquisition. Input: [seven-matrix pilot](ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md); its original study attribution and CC BY-SA 4.0 conditions apply. Compare [previous all-U/F equivalence](ALAN_COMPADRE_PATHWAY_EQUIVALENCE_20261202.md). C=0 for these seven models; absence of clonal reproduction in the species is not inferred.

## Methods and assumptions

Reproduce the seven reported baseline eigenvalues (power iteration, 2000 iterations, tolerance 2e-5). For each matrix A=U+F, begin at its stable composition and repeatedly apply the same matrix for 20 annual steps. For a given process matrix E, perturb A to A-qE. E is (1) all F, (2) U from active-stage origin columns (includes seedlings and nonflowering and flowering stages), (3) U from flowering-origin columns (includes all destinations, not current-year fertility), (4) U within the seed/propagule bank, (5) U from propagule bank to active stages. Last two only when explicitly labelled seed bank exists. Non-target cells are not rescaled; reducing one transition can mean loss from the modeled system, not a pure change in conditional growth. These masks use existing pilot stage counts, not newly verified original stage labels.

First set q=.13 for every process. Next solve for q in [0,1] by 60 bisection iterations so each U perturbation matches the 10-year active-stage abundance ratio under 13% F loss, or declare unattainable if even complete removal does not reach that target. Compare early active and flowering ratios at the matched 10-year active endpoint. Check nonnegative matrices and endpoint agreement within 1e-8. The output was genuinely calculated with JavaScript, saved at commit 0997c3192cb35d353fdb64fbb999b637c3f3d8a6. Independent NumPy replay script provided; not executed in this turn. No inferential group p values or population-level pseudoreplication.

## Results

| Matrix | F loss (13%) at 10y | Active-origin U loss (13%) at 10y | Flowering-origin U loss (13%) at 10y | Active-origin U loss required to match F |
|---|---:|---:|---:|---:|
|245732|1.534|74.610|53.651|0.157|
|245728|11.326|70.472|38.156|1.354|
|245735|9.462|72.021|22.094|1.076|
|244960|12.929|71.167|20.026|1.533|
|244964|7.436|72.963|26.593|0.817|
|244968|11.883|71.542|40.117|1.387|
|242350|36.802|60.171|1.097|6.695|

All values are percentages; columns 2–4 are relative active abundance losses against unperturbed projections, column 5 is a hypothetical percentage reduction in the target U transitions, not abundance loss. The flowering-origin U target cannot reproduce the F loss for Cirsium palustre (242350) even at 100% removal.

When 10-year active abundance loss is equated, all seven matrices have larger 3-year flowering loss under active-origin U reduction than under F reduction (differences 0.47–4.01 percentage points). The six Succisa/Primula matrices show 0–0.934% flowering loss under 13% F perturbation at year 3; the matched active-origin U perturbations yield 0.470–4.421%. Cirsium yields 10.465% vs 14.012%. This motivates distinguishing flowering observations from all active-stage observations, conditional on real stage-specific effort and detection information.

Propagule exit perturbations match 13% F loss in only two of four explicit seed-bank matrices (245732 and 245728; required losses 77.623% and 51.742%). At matched 10-year endpoints their 3-year active losses are nearly indistinguishable from F (1.353 vs 1.342%; 7.083 vs 6.808%), and both have zero flowering loss to rounding. Pure propagule persistence reduction cannot match F in any of the four seed-bank models. These are model-specific counterexamples to identifying reproductive vs establishment mechanisms solely from a lag.

## Interpretation and next step

Response magnitude depends on which vital rate is altered, how large the alteration is, and life-history stage structure. Equal relative perturbations are not equal ecological exposures. Even distinct mechanisms may have indistinguishable adult trajectories; repeated flowering counts vs establishment counts can improve discrimination. The model is deterministic and density-independent; initial composition and model selection remain restrictive. Three species, seven population means, one candidate species; no formal moisture or candidate moderation. No mapping from satellite DN to vital-rate perturbations, no measured ALAN effect, and no inference of absolute decline. Keep main unchanged.

Results: [CSV](../results/compadre_stage_specific_20261202.csv). Replay: `python scripts/analysis/alan_compadre_stage_specific.py`. Compare macro life history results in PR #106: 5-yr primary -2.80 pp [-9.45,+3.84], 10-yr -5.32 [-12.84,+2.20], expanded 5-yr -0.09 [-5.23,+5.05]; no resolved macro mechanism. Future whole-release acquisition and linkage to stage-specific measured field ALAN effects remain necessary.
