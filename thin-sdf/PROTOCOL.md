# Thin objects in a sampled distance field

Private protocol v1, 19 December 2026. Written and hashed before the first trace. This is an internal time-stamped plan, with no third-party registration. Freeze the computational method after validating the plate and before running the ring. Record any changes, including failures, in CHANGELOG.md.

## Predictions that can fail

1. On a tilted plate thinner than one grid interval (t/h < 1), more than half the ordinary sampled marcher's analytic false negatives will have no trilinear zero on their ray. Reject if the fraction is at most half or if no misses occur. Count exhausted rays as misses in this primary fraction and show them separately. Repeat without changing settings on a held-out curved ring. Report the ring separately even if it contradicts the prediction.
2. Over the same plate stratum, a conservative step on the existing grid will remove fewer analytic misses than a guard that can query the original geometry. Reject if the guard fails to yield a strictly lower false-negative count. Predict that reducing h at fixed thickness will also reduce the pooled miss rate for matched sub-cell starts. Reject that secondary prediction if the rate fails to fall. Report paired counts for all matched starts and phase ranges, including any reversals.
3. A unit step can skip an entire nonpositive interval of the reconstructed field. Establish this on a declared adverse example, separately from how often it happens in the sweep. Reject the demonstration if the unit step does not skip the interval or the bounded step misses it. Never infer a skip just from a disagreement with geometry.
4. Safety tests. Any measured step crossing a strict first root by more than 1e-8 world units invalidates that bound's implementation (the interpolant for the divided step, the original for exact and guard). A strict interpolated hit on a true plate miss invalidates the plate implementation, since its signed distance is convex. Report cap failures and tolerance-only hits without calling them violations of the step bound. Verify that no true hit is lost by the analytic baseline, or diagnose and report exceptions. Reject the calibration if the empirical count disagrees with the slab law.

## Geometry, rays, pairing

All lengths in synthetic world units. Use f64 throughout. The common local basis is X = (3,2,0)/sqrt(13), Z = (2,-3,6)/7, Y = Z cross X. World grid axes stay fixed. The plate is a solid box of local half-extents (1.5, 1, t/2). The unopened holdout is a hollow capped cylinder with radius 1.16, radial wall thickness t and local |z| <= 0.375. Use slab intersection for the box, and intersect the capped outer cylinder then subtract the open inner cylinder for the ring. Keep the end of the first true material interval. A later hit beyond this interval can conceal a lost front surface.

Cross spacing h in {1/16, 1/8, 1/4}, ratio t/h in {1/8, 1/4, 1/2, 1, 2, 4}, viewing angle to the local negative Z axis in {0, 60, 82} degrees, and 8 independent pseudo-random 3-axis grid offsets, uniform fractions of h. Reuse the same fractions across conditions. A 40 by 40 jittered orthographic sensor covers [-1.75, 1.75]^2, one ray in each pixel, shared jitter across all conditions. At angle a the local direction is (0, sin a, -cos a), screen up is (0, cos a, sin a) and right is X. Range is [0,6] from three units before the center plane. Use SplitMix64, seed 0x5344465f5448494e for grid translations, XOR 1 for the row-major pixel stream. Convert the high 53 bits to [0,1). This gives 691,200 paired rays per scene. Grid data are unquantized exact values at vertices, reconstructed trilinearly. Every query inside the range must stay in the sampled domain.

## Comparisons

For each ray compute the true first intersection, then an independent reference for the first trilinear zero and first interpolated value <= epsilon. Traverse cells in ray order, restrict the interpolant to a cubic, partition at derivative roots, test extrema and endpoints, bisect the first crossing. Track numerical near-zero cases. Compare four marchers with epsilon = 0.0001, 512 queries maximum (iterations), range as above. Accept at field <= epsilon, including negative landings. There is no minimum step. Count ordinary exits separately from exhaustion.

* Exact uses analytic distance D for the step.
* Unit uses interpolated distance I.
* Divided uses I/sqrt(3), a Lipschitz-safe step for the interpolant.
* Guard uses I - b when I > 2b + epsilon, otherwise evaluates and steps by D, where b = sqrt(3) h/2. It requires the original field. Since |I-D| <= b by the weighted RMS distance to a cell's vertices, the far step is safe for the original. The switch also avoids small steps at the boundary of the uncertainty band.

Log paired per-ray data, not just averages. Report misses per analytic positive and false hits per analytic negative. Split unit misses by strict interpolant absence, reconstructed crossing passed, and unresolved cases. Flag observed positive-to-positive steps passing the first strict zero, negative landings, threshold-only hits, and accepted distances beyond the first true interval. Report absolute first-depth error including later hits on jointly positive rays. Treat event flags as overlapping unless specifically partitioned. Use pooled counts plus ranges over the eight shared translations, no inference of independent samples from reused rays.

Count field evaluations per ray separately for analytic and interpolated calls. Also compare local elapsed trace time, excluding sampling, oracle, output and allocation. Use only h = 1/8, t/h = 1/2 and 2, phase 0, all angles, both scenes. Warm each method, then rotate four methods across eight timed rounds with the same ray order and repeated passes. Report median and spread, not a hardware performance claim. Compare halving grid spacing at fixed t for matched starts, noting node cost.

## Controls, figures and release gate

* In a one-dimensional axis-aligned slab check 4,096 midpoint phases for each ratio. The predicted fraction with no nonpositive grid layer is max(0, 1 - t/h).
* At h=1 put a radius-0.02 sphere on a grid vertex. Launch from (-0.25,-0.25,-0.25) along the positive body diagonal. Check the reconstructed root, the unit step and the divided step.
* Test analytic intersections, interpolation, numerical bounds, polynomial roots, slab law, constructed skip and cap handling. Cross-check a deterministic subset independently. Freeze a verified plate checkpoint before holding the ring to the same comparisons. Run the documented entry point on a fresh extract and compare deterministic outputs.
* Grayscale error maps use the first offset, h = 1/8, t/h = 1/2, front plate and 60-degree ring, on a separate denser centered sensor. Do not add these rays to the sweep. Show pooled trends across all settings. Any additional sensitivity checks are exploratory and must be labeled.
