# Stage-dependent observability in the screened COMPADRE panel

New executed reanalysis of the 42 admitted projections (8 taxa, 8 studies), using matrix_screen.csv at 295162b24ae0111d865b016ce85572e46c8529fa, blob 7ff0264fc5fd7fa81c8dbab971e4f8ed43d86ada. No newly acquired source matrix. Attribution/CC BY-SA 4.0 as in COMPADRE_RELEASE_ja.md. From stored active and total log ratios, compute loss = -100*expm1(log_ratio) and relative change in active fraction = 100*expm1(active_log_ratio-total_log_ratio). Active is official organized active stage and may include seedlings; total includes prop/dorm, but stage compartments may represent different units (e.g. seeds and ramets), not an observed total number of comparable individuals. The active fraction is therefore a model-stage composition metric, not demographic survival or actual photos.

11/42 projections have positive change in active fraction, 1 negative, 30 zero at reported precision. All 8 Succisa pratensis projections positive (2.534–13.106%, median 4.928% relative), all three Cirsium palustre positive (.064–.180%), one Gentiana pneumonanthe negative (-.221%). Remaining 30 equal active and total ratios; do not infer that those matrices omit dormant stages solely from equality. Matrix counts are not independent species.

Same-study, same-year unmanipulated moist minus mesic Succisa comparison, using F reduced persistently by 13%:
| Initial interval | Active loss moist / mesic (%) | Total stage loss moist / mesic (%) | Difference in active loss (pp) | Difference in total loss (pp) |
|---|---:|---:|---:|---:|
|2000–01|11.213 / 3.165|13.408 / 12.992|8.049|.416|
|2001–02|14.500 / .286|17.081 / 11.840|14.214|5.241|

The pattern is substantially smaller when including propagule/dormant stages, consistent with stage structure affecting apparent vulnerability; no causal attribution to soil moisture from two populations in one study. Same-year comparison uses a single population pair and annually repeated fixed matrices, not multiyear empirical trajectories. No new evidence of a general wetness effect. Active fraction is not the flowering fraction of previous seven-matrix pilot.

[New calculated rows](compadre_release/active_fraction_reanalysis.csv). Reproduce from frozen ledger using the formula above. Added compadre_stage_extension.R to re-use the exact 42 matrix IDs, verify all original endpoint ratios, compare F and U stage masks and output a stage inventory before flowering-class analysis. Flowering labels must be explicitly reviewed against the primary study and stage labels, not assigned based on column order. Optional CSV requires matrix_id, stage_number, flowering (0/1), source for all stages in each reviewed matrix. Unknown labels remain missing. The extension has not been executed in this runtime (R and external network unavailable); the 42-row derived calculation was executed in JS. No new photo or USA-NPN dataset obtained. Main unchanged.
