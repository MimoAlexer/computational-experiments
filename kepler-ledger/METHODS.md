# Numerical methods and interpretation

## The exact problem

Both bodies enter through the dimensionless relative coordinate q. Write
r = |q| and v = dq/dt. Fix the semimajor axis and gravitational parameter at
one. The acceleration is A(q) = -q/r³. The energy and scalar angular momentum
per unit reduced mass are H = v·v/2 - 1/r and L = q × v, with
q × v = x v_y - y v_x.

To construct the independent reference, set β = sqrt(1-e²). Given mean
anomaly M = M₀ + t, reduce it by full turns and solve E - e sin E = M
on [0, 2π] by bisection. The derivative 1 - e cos E is positive on this
grid, so the root is unique. Then

```text
q = (cos E - e, β sin E)
r = 1 - e cos E
v = (-sin E, β cos E) / r
H = -1/2
L = β
```

These relations can be checked directly. Since dE/dt = 1/r,
differentiating q gives v, and differentiating again gives -q/r³.
The reference therefore follows from a scalar root, independent of the
selected time stepper. At e = 0 it reduces to exact uniform circular
motion. The Rust tests compare against sine and cosine over many turns.
The Python audit uses a different root finder and a continuous anomaly
correction to compute the true angle.

## Four updates

For every row, use a fixed h over that single integration. The force
counter lives inside the numerical acceleration evaluator. The exact
reference, guards, invariant calculations, Hermite samples, and analysis
are outside the force budget.

- Explicit Euler updates q and v together from the old state.
  q' = q + h v and v' = v + h A(q).
- Kick-drift symplectic Euler updates v' first, then q' = q + h v'.
- Velocity Verlet uses u = v + h A(q)/2, q' = q + h u and
  v' = u + h A(q')/2. Cache the final acceleration for the next step.
- Classical RK4 applies the four-stage Runge-Kutta rule to (q,v) with
  right-hand side (v,A(q)), stages at 0, 1/2, 1/2 and 1, weights
  1/6, 1/3, 1/3 and 1/6. Each stage calls the force once.

C = B T. Equal-step rows have N = C and h = 2π/B. Their four force totals
are C, C, C+1 and 4C, respectively. Equal-work rows allocate exactly C calls
using N = C, C, C-1 and C/4. With N = C-1 Verlet takes a slightly larger
step, 2πT/(C-1). Reusing a long Verlet prefix for a shorter horizon would
violate the work rule. Every horizon is restarted.

The comparison is deterministic. Euler trajectories repeat between arms,
some RK4 costs coincide across levels, and circular phases are rotations.
Consequently a count is a description of the grid, never a confidence level.

## Common-time observations

The 32 positive sample times in each period are indexed by j = 1 to 32T.
The ratio of a sample time to h is jN/(32T). Integer comparisons of
jN with i(32T) identify the bracketing step i without accumulated clock
roundoff. All primary samples are step endpoints except interior samples
of equal-work Verlet. Its cubic Hermite interpolant uses both positions
and velocities. The denser 128-sample diagnostic can also interpolate RK4.
The interpolant never affects the next step.

From successive positions q and q', accumulate atan2(q × q', q·q')
with Kahan compensated summation. For interior samples take the accumulated
angle through the left endpoint and add the oriented angle to the sampled
position. Restore full reference turns and subtract the reference change
from its initial direction. Divide by 2π to obtain signed phase error in turns.
The primary statistic is the square root of the arithmetic mean of these
squared errors, including the endpoint once and excluding t=0.

Principal-angle increments require adequate time resolution. The declared
guard rejects increments of at least a quarter turn in magnitude or a local
estimate h L / r² at least as large. Also stop on nonpositive L, a nonfinite
or singular state, or H at or above zero. The implementation checks the
initial state and full-step endpoints. This is a conservative diagnostic.
It cannot certify substep resolution, classify permanent escape or prove that
a successful run has small error. All stops retain their first triggering
state, actual cost and diagnostic prefix length, with blank completed losses.

## Energy and angular momentum

Relative signed errors are 2(H + 1/2) and (L - β)/β. Peak and signed
extreme fields include the initial state and every accepted endpoint. For
cycle j the arithmetic mean and range use the step endpoints with exact
period coordinate in (j-1, j]. At work-matched Verlet the first bin has
B-1 endpoints and the others B. The bins describe nominal reference periods.
A numerical revolution need not occupy a whole bin.

For T >= 10, fit a straight line to all period means, calculate fitted
change S = slope (T-1), and compare with D, the last-decile mean minus the
first-decile mean. The spread R is the median range across periods. For
the primary grid the decile sizes are exact. Exploratory nonmultiples of
10 use floor(T/10) periods in each tail. Split at floor(T/2) for the two
half slopes. For T < 10 treat a run as short. The remaining rules are
applied in order.

1. Floor if peak absolute error is at most 1e-11.
2. Drift if S, D and the two half slopes share a nonzero sign and the
   smaller of |S| and |D| exceeds max(2R, 1e-11).
3. Oscillatory if the larger of |S| and |D| is at most max(R/4, 1e-11).
4. Mixed otherwise.

The label oscillatory includes approximately constant biased offsets. Inspect
peak and mean as well. This heuristic makes a trend claim harder when the
within-period variation is large. It cannot prove a long-term bound.

For the two Euler variants and Verlet, the difference in L behavior has a
direct explanation. A central kick changes v in the direction of q, and a
drift changes q in the direction of v. Each preserves L in exact arithmetic.
Explicit Euler combines both old-state updates simultaneously, leaving the
cross term h² v × A(q). Since v × A(q) = L/r³,

```text
L_next = L (1 + h²/r³).
```

The Rust tests check the single-step identity. The sweep separately counts
steps where the observed value failed to increase. Zero such steps occurred
in the 696 completed explicit rows. The counter excludes a triggering step.

## Why the initial phase matters

Denote the kick-drift velocity by v and choose a Verlet initial velocity
w = v + h A(q)/2. Verlet's first half kick then gives u = v + h A(q),
so its position update is identical to kick-drift's. The final half kick
restores the relation w' = v' + h A(q')/2, which proves positional equivalence
by induction in exact arithmetic. Both time series are integrated in the bias
check. Their largest separation over the specified refinements was 6.13e-13
or smaller.

The shifted initial energy differs by (h/2) v·A(q) + O(h²).
Here q·v = e sin E, so this becomes -h e sin E/(2r³) + O(h²).
The mean frequency n = (-2H)^(3/2) has derivative -3 at H = -1/2.
At an integer return, first-order changes in the initial orientation and
shape cancel against the same changes at the start. The frequency offset
produces a mean-anomaly error of T times the frequency shift in turns.
The angular conversion dθ/dM = β/r² then gives

```text
signed endpoint phase in turns = T h 3 e sin E₀ β / (2 r₀⁵) + O(h²)
```

This leading expression holds at fixed finite T in the small-step limit.
Its original one-period, B = 16,384 target was ≤5% magnitude discrepancy
at every non-apsidal starting phase. It missed twice at e = 0.8. At
k = 3 and 5, half of the difference isolates the odd part and half
of the sum isolates the common part. The common offset divided by h²
was approximately -6.1841, -6.1844 and -6.1845 at B = 4,096, 8,192 and
16,384. This is evidence for a finite-step quadratic correction. The
extra refinements do not turn the original miss into a pass.

## Exploratory estimate of the phase crossover

Let d denote the absolute RK4 relative energy slope per reference period
and approximate signed relative error by -d u at period coordinate u.
Because H starts at -1/2, n = (-2H)^(3/2) is approximately 1 + 1.5 d u.
Integrating the excess frequency from zero to u gives 0.75 d u² turns.
The RMS of u² over [0,T] is T²/sqrt(5).

For a small mean-anomaly offset the local multiplier is dθ/dM = β/r².
At uniform time, its mean square is the full-turn integral of
(dθ/dM)² dM divided by 2π. Change variables to θ and use
r = (1-e²)/(1+e cos θ). The remaining integrand is
(1+e cos θ)²/(1-e²)^(3/2). Averaging cosine and cosine squared gives

```text
F² = (1 + e²/2) / (1-e²)^(3/2)
estimated RK4 RMS      = 3 F d T² / (4 sqrt(5))
estimated Verlet RMS   = a T
estimated 5% threshold = 1.05 × 4 sqrt(5) a / (3 F d)
```

Estimate d from the median absolute slope over the eight RK4 starts
at T = 10. Estimate a from the median Verlet RMS at T = 10 divided by
ten. This approximation separates the variation within a cycle from
slow accumulation. It omits short transients, apsidal precession, other
frequency biases and nonlinear polar response. Long-run degradation of
the ellipse can invalidate it.

The model followed the primary grid. Its separate 15-cell check and the
resolution follow-up are documented in FOLLOWUP.md and REFINEMENT.md.
For two adjacent samples (T₀,z₀), (T₁,z₁), z is the ratio of RK4 and
Verlet median RMS losses. Interpolate on logarithmic axes via

```text
T_est = T₀ (T₁/T₀)^[log(1.05/z₀) / log(z₁/z₀)].
```

This interpolated timing is a diagnostic. The actual observations lie at
integer horizons. Eleven cells crossed later than the training window,
four had already crossed, and 32 late RK4 rows stopped by the rate guard.
No complete later sample gave back a decisive RK4 lead. A narrow transitory
reversal outside a scanned interval could have gone unobserved.
