# Data dictionary

## Model geometry

Distance is in units of a synthetic seam's height. The perimeter coordinate x wraps on [0, 2). The cross-seam coordinate y runs from 0 to 1 without wrapping. Row zero is the exposed rim. Row n−1 is the protected rim. A cell in column c and row r has centre ((c + 0.5)/n, (r + 0.5)/n). No quantity has physical units.

A scratch has a uniform axial angle on [0, π) and a centre drawn independently at each event. Project the shortest wrapped displacement onto the axis, clip the projection to the segment, and measure the remaining Euclidean distance. A hit occurs at distance at most the scratch half-width. The continuous reservoir test is independent of raster resolution. The recorded mask uses the same rule at cell centres. At a fixed seed, activation times are therefore unaffected by grid resolution.

The marked quarter of the baseline perimeter spans x = 0.75 to 1.25. At mixture weight p, expected mass inside a band of width w is p + (1−p)w/2. The nominal focused profile uses p = 0.75. The hedge uses 0.375. A 75% draw from a quarter-band yields 81.25% in-band mass. The opposite pattern translates both biased and background centres by exactly one unit. The surface has no intrinsically weak site. Its designated corner affects probabilities only.

A single repair action clears every damaged cell in one fixed disk, whether damage is old or new. Every triggered site is charged, even when a disk overlaps another or extends beyond the rims. Material budget means identical starting site count and disk radius within a case. The model permits overlapping sites. There is no volume balance or manufacturing model.

## Configurations

Every JSON contains first seed `seed`, count `pairs`, defaults `base`, and a mapping of `cases` to overrides. The same consecutive seed IDs apply to every case. The kernel draws independent pseudorandom streams using MT19937-64 seeded with 2s for loading and 2s + 1 for layouts, where s is the seed ID. The high 53 bits of an output divided by 2^53 give a uniform variate. A scratch consumes the mixture selector, horizontal draw, vertical draw and angle draw in that order, even at zero bias. Layouts share the same underlying draws through inverse cumulative transforms.

| Field | Default | Meaning |
|---|---:|---|
| n | 64 | Number of rows, with twice as many columns |
| horizon | 54 | Number of scratches applied to every history |
| budget | 128 | Active reservoirs per layout, zero for the control |
| neighbours | 4 | Orthogonal connectivity. Set 8 to add diagonal contacts |
| lag | 0 | 0 reads after the new repair. 1 reads before it and finishes repair before the next scratch |
| length | 0.46 | Scratch centre-line segment length, before rounded ends |
| halfwidth | 0.028 | Radius around the scratch segment |
| radius | 0.095 | One-shot circular repair radius |
| band | 0.5 | Width of the marked region. Changes the biased distribution of both placement and damage |
| bias | 0.75 | Chance to draw the scratch centre inside the corner component |
| shift | 0 | Perimeter distance added to all centres after the change point |
| switch_after | 0 | Number of scratches completed before translation begins |

In the timing study, move_00 begins opposite and move_54 remains aligned. Offset case suffixes in the sweep are units times 10,000, so offset_01875 adds 0.1875 seam-height units, or 9.375% of the perimeter. Bias suffixes are percentages. The zero-offset point is bias_075.

## Cases and policies

| Key | Meaning |
|---|---|
| edge | Forecast corner receives biased loading |
| uniform | Scratch centres uniform across the band |
| opposite | Identical edge pattern translated by half the perimeter |
| switch | First 27 aligned, last 27 translated. State persists |
| bare | No repair action available |
| random | Independent uniform samples |
| strata | One uniform sample per equal rectangular stratum |
| hedge | Independent samples with 37.5% corner mixture |
| focus | Independent samples with 75% corner mixture |
| focus_strata | Stratified quantiles mapped through the focus profile |

For 128 sites, stratification uses 8 rows and 16 columns. For other budgets the row count is the largest divisor up to the integer part of the square root of half the budget, with a minimum of one. Points in probability space are jittered independently. Transformed strata have equal probability mass.

## Raw ledgers

Each study has a `plan.json`, a `receipt.json` and a `trials.csv`. The key is the triple (case, seed, policy).

| Column | Meaning |
|---|---|
| first | First reading with a crossing, one-based. H+1 if no crossing by horizon H |
| damaged | Number of residual damaged cells after the last repair, regardless of lag |
| spent | Number of distinct reservoirs triggered over all H scratches |
| spent_half | Number spent at completion of scratch floor(H/2) |
| erased | Damaged cell-events cleared. The same cell can be cleared again on a later event |
| nominal | Sum of all in-grid repair disk cell counts, including duplicate visits |
| overlap | In the same event, visits to cells already covered by another disk. A triple overlap contributes two duplicates |

A reading before repair can record a path that is gone from the final mask. Even in the primary model, later repairs may close an earlier crossing. All scores retain the first crossing.

The trace CLI emits JSON Lines with a parameter record, one layout per policy, then each scratch followed by the six step records. The mask in `bits` is always post-repair. Each hex digit encodes four consecutive row-major cells, least significant bit first. `crossing` follows the configured readout timing. Scratch coordinates and direction are continuous. Step `spent`, `erased` and `overlap` are cumulative.

## Statistics

- Score is first − 1. It equals the sum from event 1 to H of the indicator that first exceeds the event. Survival at H is the fraction with first = H+1.
- `summary.csv` has mean scores, normal intervals, survival counts and Wilson bounds, residual damaged fraction, spending and disk use. `erased_area_events` divides mean erased cell-events by grid area. `overlap_share` and `erased_share` are ratios of pooled counts to pooled nominal disk visits. Bare shares are undefined.
- `contrasts.csv` subtracts the comparator from the named policy within seed. Mean score effects are in scratches. Final survival and residual area effects are in percentage points. A lower residual area is favourable. Wins, ties and losses use the score. Only-policy and only-comparator survival counts identify discordant pairs. The variable `less_damage_earlier_loss` counts pairs with lower final damage despite a shorter score.
- `low` and `high` are pointwise 95% normal intervals for means or paired differences, using the sample standard deviation divided by the square root of the number of independent seed IDs. The three planned contrasts have two-sided Bonferroni bounds with critical normal quantile 1 − 0.05/6. The sweep, sensitivity and timing results are descriptive. Smooth connecting lines do not estimate unsimulated settings.
- Main `curves.csv` reports survival through each event. `halves.csv` decomposes mean differences into integrated contributions before and after event 27. `bootstrap.csv` uses 5,000 joint resamples of complete seed IDs, with a NumPy default generator seeded at 712289 and percentile bounds.
- Main `mixtures.csv` computes the break-even probability −D_miss/(D_hit − D_miss), where the two D values are paired mean advantages under the opposite and aligned complete histories. Bootstrap limits use interior roots only. The `interior_draws` count identifies how many fall inside [0,1]. This is separate from the per-event corner mixture.
- `results/audit/min_gaps.csv` checks every event in the first four main seeds and first two sensitivity seeds for diagonal edge and diagonal opposite. The minimum path cost counts intact cells including the rims. Zero means a crossing. This audit is a computational cross-check, with no physical interpretation assigned to positive costs.
- `results/audit/independent.json` records the independent reproduction of the first four complete main seeds, ledger checks, normal intervals and curve verification. `paths.json` summarizes the separate shortest-path audit.

The analysis uses one seed as its statistical unit. Rows sharing a seed are paired, including when the same scratch draws are translated or reused at several resolutions.

The standalone comparison CSV uses percentages for survival and final damage, percentage points for differences in survival, and scratch counts for mean scores. The paired comparison uses random placement as the reference in each environment. Its own difference columns are blank.
