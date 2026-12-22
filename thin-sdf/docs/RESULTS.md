# Results against the frozen plan

The source of truth is the paired per-ray CSV in [results](../results/). Every sweep statistic below excludes the constructed sphere, the slab control and the two denser illustration sensors. The two scenes share cameras and fractional offsets. Arithmetic pools counts over matched conditions before taking ratios. This is a deterministic stress test.

## Prediction 1. What explains a miss?

The primary stratum has thickness below the spacing, at ratios 1/8, 1/4 and 1/2. Each scene has 345,600 such rays. The registered cutoff for sampling dominance was more than half of ordinary analytic misses lacking a reconstructed zero.

| Measurement | Tilted plate | Held-out ring |
|:--|--:|--:|
| Analytic hits | 94,552 | 54,696 |
| Analytic background | 251,048 | 290,904 |
| Ordinary misses | 82,450 | 45,535 |
| Miss rate | 87.2007% | 83.2511% |
| Range by grid translation | 86.46 to 87.55% | 82.67 to 84.13% |
| Missing a strict zero among misses | 82,450 / 82,450 | 45,535 / 45,535 |
| No value within tolerance among misses | 82,443 | 45,521 |
| Threshold reached somewhere but never accepted | 7 | 14 |
| Ordinary caps on true hits | 0 | 0 |
| Ordinary false hits | 0 | 22 |
| Late ordinary hits / joint positives | 3 / 12,102 | 1,078 / 9,161 |
| 95th percentile depth error in cell units | 1.756 | 11.599 |

Both scenes clear the threshold. The strict-zero test and the common termination band answer different questions. A value within 0.0001 can yield a hit even when no actual zero exists. Of 82,568 true plate hits without an interpolant zero, 118 were accepted by ordinary tracing. The analogous ring count is 77 out of 45,612. Conversely, on 21 true-hit rays across the two scenes, the reconstructed field entered the band without reaching zero and ordinary steps never accepted it.

## Prediction 2. Does a remedy improve detection?

| Method and event, below one cell | Plate | Ring |
|:--|--:|--:|
| Exact misses / false hits | 0 / 8 | 0 / 8 |
| Ordinary misses / false hits | 82,450 / 0 | 45,535 / 22 |
| Divided misses / false hits | 82,448 / 0 | 45,528 / 22 |
| Guard misses / false hits | 0 / 8 | 0 / 8 |
| Strict trilinear reference misses / false hits | 82,568 / 0 | 45,612 / 20 |

The guard had strictly fewer misses than the divided step on each scene. It requires access to the original signed distance. A unit step uses one grid query per iteration. A divided step also uses one. A guard iteration always uses one grid query and sometimes a second, exact-field query. The cap controls iterations. See [field calls](../figures/field-calls.png) and [timings](../tables/timing.csv).

The alternative of halving h at fixed world thickness also passed its stated test. Matched sub-cell starts require h in {1/8, 1/4} and t/h in {1/8, 1/4, 1/2}. Each finer condition uses twice the thickness ratio and identical camera rays. These paired lattices share the same fractional offset, so their world nodes generally differ.

| Paired ordinary result | Plate | Ring |
|:--|--:|--:|
| Analytic positives / negatives | 63,472 / 166,928 | 37,384 / 193,016 |
| Misses before / after | 55,682 / 34,640 | 31,228 / 18,905 |
| True hits gained / lost | 21,362 / 320 | 12,703 / 380 |
| False hits before / after | 0 / 0 | 22 / 25 |
| Grid queries before / after | 2,051,902 / 2,169,211 | 2,205,466 / 2,345,786 |

No matched condition had a net increase in sub-cell-start misses, although individual rays changed in both directions. The dense arrays have side lengths 35, 67 and 131 nodes from coarsest to finest. Halving h increases storage by factors of 7.01 and 7.47. These counts include the one-node margins and all background. [All paired refinements](../tables/refinement.csv) also include starts at or above one cell.

## Prediction 3. Can ordinary stepping actually skip?

Yes on the constructed bead. The [trace log](../results/witness.csv) shows a first step of 0.627812076077. The first reconstructed interval runs from 0.421420332348 to 0.444605071437. Both step endpoints are positive and a nonpositive interval lies between them. The divided march accepted a point at 0.421406794711. No such positive-to-positive pass beyond the first zero was measured on either full sweep. A constructed positive control demonstrates possibility without estimating frequency.

## Prediction 4. Can the baselines be trusted within the tested limits?

- All six 4,096-phase slab counts equal the closed-form prediction. At ratios 1/8, 1/4 and 1/2, the absence counts are 3,584, 3,072 and 2,048. From one cell onward all counts are zero.
- Zero strict interpolant hits occurred on true plate background. The ring had 155 across all widths. The exact and guard marches missed no analytic positives. No step exceeded its applicable reference root by more than 1e-8 for the exact, guard or divided marcher.
- The ordinary marcher landed more than 1e-10 inside the field 1,609 times on the plate and 1,546 on the ring. A negative landing is accepted. It is not evidence of jumping an entire interval. The 1e-8 depth crossing flag and the 1e-10 field-value flag need not match.
- Full-sweep caps occurred separately from bound crossings. Ordinary tracing exhausted 26 plate and 40 ring rays, including one analytic positive per scene with no strict zero. The divided step exhausted 90 plate and 152 ring rays. Three plate and ten ring analytic positives with an existing zero were among those divided caps. The exact and guarded marchers each exhausted 112 plate and 360 ring rays, all on background. A conservative bound does not ensure finite-budget convergence.
- No reference interval endpoint or tested stationary value was flagged within 1e-12 of either threshold in the paired sweep. The independently coded verifier checked all record keys and 3,474 distinct ray records, including targeted cases. It agreed on all classifications and the maximum depth difference was below 1.3e-12. This cross-check is sampled, not a formal proof.

## Exploratory checks

The [sensitivity table](../tables/sensitivity.csv) repeats the baseline, increases the cap to 8,192, then reduces the tolerance to 0.000001 at the higher cap. Raising the cap alone leaves ordinary misses unchanged. Across the full sweep, tightening the threshold leaves 138,791 ordinary misses. All 24 unusually early guard hits on the ring occurred on the same rays as unusually early exact hits. None met the quarter-cell early flag in the tighter run. Sixteen background caps remained for each of those methods. The two [extreme examples](../tables/extreme-rays.csv) were selected for explanation after inspecting the data.

The phase-six layer calculation is specific to the integer-ratio normal of this plate. Nearest-plane spacing in layer units is the distance of 2δx − 3δy + 6δz to the nearest integer for grid offset δ. Divide by seven and multiply by h for world distance to the center plane. A lower bound on signed distance to the plate is that distance minus half the thickness. This predicts complete absence when the lower bound exceeds the hit threshold. The reverse implication does not hold. A node inside the infinite slab may lie outside the finite plate or off a tested ray.
