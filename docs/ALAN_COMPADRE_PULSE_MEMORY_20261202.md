# Demographic memory after a temporary perturbation (2026-12-02)

New executed calculation using the same seven COMPADRE transcriptions from [the original source and attribution](ALAN_COMPADRE_SEVEN_MATRIX_PILOT_20261202.md) (blob 6d1a1589a29edfb6bb7cf59f72e7fa0a5627aa14). Three species, three studies, seven population mean matrices, no new acquisition. CC BY-SA 4.0 applies to derived records; original study citations in the source. Not measured ALAN effects.

From a common stable stage distribution v, project baseline A and perturbation A-qE for five annual steps then restore A, or apply the same five-step pulse at steps 6–10; compare a persistent ten-step F pulse. q=.13 for F and the explicitly labelled propagule persistence and exit masks. Active-origin U scales all transitions originating in active stages (including seedlings, not adult mortality alone). Choose its pulse q by 60 bisection iterations on [0,1] to match the F active-stage ratio at step 5. Hold all other transitions unchanged; mortality vs conditional growth cannot be independently interpreted from these masks. Verify original dominant growth rate within 2e-5 and equality of the step-5 target within 1e-8. Propagule results only for the four matrices with explicitly identified seed bank stages. Initial stable composition, fixed deterministic matrices, no density dependence or migration, and 13% hypothetical perturbation are assumptions.

| Matrix | F 5-step loss at cessation % | F loss 5 steps after cessation % | Same dose later: step-10 loss % | Matched active-U loss 5 steps after cessation % |
|---|---:|---:|---:|---:|
|245732|1.410|.126|1.410|1.444|
|245728|8.287|3.244|8.287|9.270|
|245735|6.037|3.611|6.037|6.304|
|244960|7.065|6.254|7.065|7.162|
|244964|4.225|3.314|4.225|4.288|
|244968|6.644|5.546|6.644|6.766|
|242350|22.736|18.145|22.736|25.281|

All seven have smaller active deficit five steps after the reproductive pulse ends than at cessation. All seven have larger deficit after the endpoint-matched active-origin U pulse than after the F pulse at step 10. All seven have a larger step-10 deficit from the recent F pulse than from the distant F pulse despite equal dose and duration. These are model contrasts, not independent seven-species tests. The four explicit seed-bank models span very different responses; differences cannot be attributed solely to the bank because species, vital rates and study differ. No inference of universal buffering from the mere presence of a seed-bank compartment. The matching target is at step 5, unlike the earlier chronic 10-year comparison.

Even after restoration, relative abundance can settle at a persistent deficit in a linear model, because the common restored growth rate scales both projections equally. This is not evidence of irreversible loss in nature. There is no empirical light-to-vital-rate calibration, no density-dependent recovery or demography-specific detection model. Recovery here refers to changes in relative deficit, not absolute population recovery.

Output: [1,440 simulated rows](../results/compadre_pulse_memory_20261202.csv), calculated directly in JS and committed at feb9a3ba59ec57d5e5588d6b4efe5a6d379827eb. Replay script verifies output against existing CSV without overwriting it. No main changes.
