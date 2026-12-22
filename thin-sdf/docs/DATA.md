# Data dictionary and numerical notes

## Raw files

Each [plate](../results/plate.csv.gz) and [ring](../results/ring.csv.gz) CSV contains one header and 691,200 paired ray rows. Files are gzip streams. Use a CSV reader after decompression. Blank depths indicate no hit, including caps. Depths are rounded to twelve places for storage. Tests and invariant checks use f64 values before formatting.

| Field | Meaning |
|:--|:--|
| scene, h, ratio | Shape, grid interval, thickness divided by h |
| phase, angle | Index into offsets.csv and camera angle in degrees to local negative Z |
| x, y | Zero-based camera pixel, with x increasing rightward and y upward |
| true_t, true_end | Entry and exit of the first true material interval |
| grid_t, eps_t | Earliest point with trilinear value at or below zero or 0.0001 |
| near | Reference endpoint or stationary value within 1e-12 of zero or the acceptance threshold |
| M_t | First depth accepted by method M |
| M_status | H for hit, E for exit past range, C for exhausted iteration budget |
| M_grid, M_exact | Number of trilinear and analytic evaluations used by the marcher |
| M_cross | Passed the applicable first root by more than 1e-8, including an unevaluated final proposal at the cap |
| M_skip | Positive first landing beyond that root, including a clipped far endpoint on exit |
| M_neg | Accepted field value less than −1e-10 |

M is exact, unit, divided or guard. The applicable reference for exact and guard is the first analytic entry. Unit and divided use the first strict trilinear zero. Reference values enter only the audit flags. They do not control steps. The exit sign check is an audit-only field query and is excluded from evaluation counts. The data set has no exact or guard bound violations that would require this clipped check. A skip flag denotes the sign and root ordering. A strict negative interval between the endpoints is independently explicit in the bead example.

Ray order is h ascending, ratio ascending, phase 0 through 7, angle ascending, y ascending, x ascending. All methods on one row use the identical ray. Offsets are fractions of h relative to the world lattice. Camera and grid generation are specified in [the protocol](../PROTOCOL.md) and implemented in [model.rs](../src/model.rs).

- `map-*.csv.gz` contains two separate 320 × 320 centered orthographic views at h = 1/8, ratio 1/2 and phase 0. The plate is front-on. The ring is at 60°. Empty upper and lower margins are cropped in the figure. These rows are never added to sweep totals.
- `slab.csv` has observed and predicted absence counts for an axis-aligned slab. `witness.csv` logs evaluation number, depth, field, proposed step and both intervals for the bead. The terminal row also shows the estimate, although no further step is taken.
- `time-*.csv` holds raw elapsed nanoseconds, hits and work counts per timed block. There are eight rounds, four methods, two thickness ratios and three angles per scene. Slot is the within-round method order. Each block processes 25,600 rays, 16 repetitions of the same sensor. Work counts for each block must equal 16 times the frozen condition. The hit, call and order checks exclude duration.
- `sensitivity.csv` holds post-hoc aggregate reruns with increased cap and reduced tolerance. The original settings were also recomputed and checked against per-ray data. No original rows were replaced.
- `environment.txt` records the original compiler, build profile and versions. `plate-checkpoint.json` links frozen source, protocol, independent checker, controls and plate outputs. `holdout.sha256` covers the ring outputs. `check-*.txt` records sample sizes and maximum disagreements. The offline viewer test and standard-library count pass are recorded separately.

## Generated tables

Use [summary.csv](../tables/summary.csv) for the three strata, [conditions.csv](../tables/conditions.csv) for individual views, and the by-* files for pooled comparisons. Groups are all settings, subcell (t/h < 1) and one_or_more (t/h ≥ 1). The latter is a thickness label. It does not certify accuracy. In tables, grid means the strict interpolant reference and eps means the threshold reference. Their work columns are structural zeros. Marcher timings and evaluation counts exclude both references.

- tp, fn, fp, tn compare binary reports with analytic truth. A late hit remains a tp. A cap reports no hit. Miss and false percentages divide by analytic positives and negatives respectively. A blank percentage has a zero denominator.
- The fn partition is no_zero_fn + skipped_fn + capped_root_fn + unresolved_fn. The first count splits further into no_band_fn and band_only_fn. Cap totals can overlap the absence category. strict_missed counts reconstructed hits missed by a method, including reconstructed false positives on background. For source-aware methods this is a disagreement between surfaces.
- zero_fp and no_zero_fp divide false hits by whether a strict grid zero existed. no_zero_tp counts analytic hits that the method detected despite the absent grid zero. late means reported depth > true_end + 1e-8. late_strict also requires a grid zero, which need not be at the location of the report.
- Depth errors use all joint positive rays, including actual late reports. The absolute difference is computed before pooling. Cell units divide each difference by that row's h. Quantiles use linear interpolation. The median and 95th percentile do not describe missed rays.
- Counts in phases.csv use each shared translation separately. The displayed spread is the minimum and maximum of the eight resulting percentages. No independent-ray sampling assumption is used.
- refinement.csv pairs the same views at matched thickness. gained and lost count true-hit reversals. guard-pairs.csv compares guard and reference on the same row. timing-rounds.csv pools the three view angles within a round before calculating per-ray times and same-round ratios. timing.csv reports medians and interquartile ranges across the eight pooled rounds.
- extreme-rays.csv contains the largest absolute depth errors in cells for ordinary and guard tracing of the ring. These two rays were independently recomputed. profile.csv contains the two 501-sample windows for the ordinary example in Figure 4. layer-example.csv gives the orientation-dependent bound after projection onto the plate normal.
- The viewer uses a lossless 16-bit categorical mask per ray plus per-method evaluation counts per condition. It shows the jittered sweep. The PDF's opening illustration uses a different, denser sensor. Clicking the same physical region need not give the same percentage.

## Reference details

The dense grid has 2 × (ceil(4/h) + 1) + 1 nodes per axis and spacing h. All rays lie in a ball of radius below 4. The field is never clamped at the edge. Within a crossed cell, substituting the ray coordinates into the trilinear field gives a polynomial of degree at most three. Derivative roots delimit monotone pieces. The solver checks endpoints, returns exact matching endpoints and otherwise bisects up to 48 times on a bracket. Testing the 0.0001 threshold separately from zero avoids conflating numerical acceptance with a represented object.

The independent checker derives material intervals using all boundary events and midpoint classification. It sorts crossed grid planes, constructs Bernstein coefficients from mixed segment endpoints and recursively subdivides the curve. It independently regenerates rays and all marcher depths for four seeded pixels per condition and a small set of targeted rare events. Blank outcomes must agree exactly. A 1e-8 world-unit tolerance applies to numerical depths. See [the method sources](../JOURNAL.md#sources) for background.
