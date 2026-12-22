# Frozen before measurement | What does a finer grid buy?

This is a private prospective record, not a public registration. The adjacent CSV
is part of the freeze. The SHA-256 receipt and UTC clock are local evidence of
order, not an external timestamp. No measurement has been run when frozen.

## Population and order

Run exactly the 26 rows of cases.csv. Rows C01-C10 are free controls. Rows
P00/P02/P05/P08 vary only the top edge of one rectangle. H01-H12 are a single
withheld panel of disjoint multi-rectangle scenes. H01-H03 have integer corners,
H04-H11 have decimal coordinates, H11 contains slivers and H12 legal boundary
contacts. Withholding is by execution, not blindness to coordinates. Keep the
H panel closed until the implementation, tests and control/phase checks pass.
No pruning, retries on selected cases, fitted hyperparameters, random draws or
selective stopping. In the event of a coding defect fix it, keep this record,
describe the correction and rerun the entire affected panel.

The closed study box is [0,24] x [0,18]. All coordinates are in abstract
units. Each rectangle list is pipe-separated, with entries xmin ymin xmax ymax.
The forbidden set is the union of open interiors. Corners, point tangencies,
positive-length contact with a boundary and the outer edges are legal. Endpoints
are fixed exactly. Use full-segment tests with exact integer predicates at 240
ticks per unit. No endpoint-only sampling, inflation, rounding or smoothing.

## Matrix, references and outputs

Use grids anchored at (0,0) at h=1/q for q=1,2,4,8,16, hence from 25 x 19 to
385 x 289 vertices before exclusions. Every move costs its Euclidean length.
S4 is cardinal, S8 adds diagonals, S16 and S32 use all nonzero primitive
integer vectors of maximum absolute component at most 2 and 3 respectively.
All four stencils are fixed across resolutions. Run 520 grid searches. Use
Dijkstra with a stable row-major vertex ID, favor lower ID in equal priority
and retain the first strict best label. Compare grid distances computed from
counts by squared-length class (fixed order), in binary64. No heuristic.
Turns count changes in positive ray at interior vertices of the unsmoothed
witness. They depend on ties and are not minimized. Count settled nodes
including endpoints through goal settlement, and all direction attempts
(including out-of-box) at settled non-goals. These are work counts, not times.

For every row solve the complete visible-pair graph on endpoints plus all
rectangle corners. Use Euclidean weights for E and separately minimize again
with each stencil's continuous polygonal norm for S. These are 130 reference
solutions. A ray in a sector is a nonnegative combination of its bounding
primitive vectors, charged at their Euclidean lengths. Visibility solves count
unique pair tests and settled vertices separately. Save every witness path,
length, turn and count; for S references save geometric plus weighted length.
Report total excess 100(L-E)/E in percent; directional part 100(S-E)/E and
grid residual 100(L-S)/E in percentage points (pp). L is the grid optimum.
Use absolute length tolerance 1e-9 units for equality, monotonicity and checks.
Use the mean of the twelve case percentages with equal weights for the primary
held summary. Report medians for turns and work, per-case rows and exceptions.

## Predictions and primary comparisons

1. Free errors do not change under grid refinement. For S4 and S8 test
   |x|+|y| and max(|x|,|y|)+(sqrt(2)-1)min(|x|,|y|) directly. For all four
   stencils, aligned displacements are exact. The worst angular excess is
   100(sec(gap/2)-1) for largest gaps 90, 45, atan(1/2) and atan(1/3)
   (first two in degrees). Test the exact real-angle bisectors analytically
   and use C02, C06, C07, C08 respectively as exact or near-worst lattice
   witnesses. Do not call an irrational slope a grid endpoint. Record a
   static angular curve sampled every 0.05 degrees from 0 through 90.
2. For every case E <= S <= L and L cannot increase under either nested
   refinement. Coarse edges split in two and every old move is retained.
   Grid refinement can reduce the residual at off-grid boundaries. Predict
   at least one strict S8 decrease across P02/P05/P08 and at least one
   adjacent plateau in these three rows. P00 should have no S8 residual.
3. Across H01-H12, predict the mean S8 excess at q=16 stays above 1% and
   at least half its mean at q=1. Predict mean S32 excess at q=16 below 1.5%.
   These are finite predictions, not universal obstacle error bounds.
4. At each q=1,2,4,8 and each adjacent pair 4->8, 8->16, 16->32 compare
   widening at q against doubling q at fixed narrower stencil, on each H
   row (144 paired comparisons). Report wins/ties/losses, signed mean
   advantage 100(L_narrow,2q - L_wide,q)/E and attempted directions.
   Predict widening 8->16 wins a strict majority of the 48 pairs. Predict
   at least one strict win for doubling q against 16->32 at q=1.
   Also compare coarse S16 at q=1 to S8 at every q to locate crossovers.
5. Predict more than 100x as many median settled vertices for S8 at q=16
   as at q=1. Give no directional prediction for turns or runtime.

## Independent safeguards

Run tests of interior crossings with free endpoints, collinearity, tangency,
interior endpoints, offset sets, and metrics. Independently verify every path,
step, segment, length, turn, reference optimum and small grid optimum at
q=1 and 2 at minimum, using a different collision test and independent
shortest-distance computation. Check all controls against closed forms.
Check all matrix keys, count conventions and inequalities. Stop for impossible
values. Keep raw rows and verification evidence. Replay from a clean extraction
before delivery. Extra diagnostics must be labeled as such. No real-world
interpretation or general performance claims.
