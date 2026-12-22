# Private preregistration | Kepler ledger | version 1

Locked locally before the first numerical sweep. This is a time-stamped internal
plan, not a third-party registration. Keep this file unchanged. Log deviations,
additional analysis and failures separately. The scope is synthetic,
dimensionless planar relative motion under q'' = -q/|q|^3. No physical inputs.

## Population and allocation

Set a = mu = 1, period P = 2*pi, exact specific energy -1/2, specific
angular momentum sqrt(1-e^2). Cross the following factors fully.

- Eccentricity e = 0, 0.3, 0.6, 0.8.
- Mean anomaly at start M0 = k*pi/4, k = 0 through 7. The circle's eight
  rotations are a check of invariance, not independent observations.
- Horizons T = 1, 10, 100, 1000 exact periods. Integrate afresh for each T.
- Nominal levels B = 128, 256, 512, 1024 per period.
- Algorithms in binary64: forward (explicit) Euler, kick then drift
  symplectic Euler, velocity Verlet with a cached acceleration, classical
  four-stage RK4 on the first-order system.
- At fixed step, N = B*T and h = P/B for all methods. Planned calls are
  N, N, N+1, 4N in method order. At fixed work C = B*T calls, N is C, C,
  C-1, C/4 respectively, and h = P*T/N. Count the initial Verlet force.
  Count all RK stages. Assert actual force calls for each finished run.
  This is a force model, not a wall-time measure. The two arms share
  some identical numerical trajectories. These are 4,096 design rows,
  not 4,096 independent replications.

## Measurements

Solve E - e sin E = M by bracketed bisection, x = cos E - e,
y = sqrt(1-e^2) sin E, velocity = (-sin E, sqrt(1-e^2) cos E)/(1-e cos E).
Keep whole turns in the reference polar angle. Use exact time indices,
not repeated increments of a floating-point clock. Sum oriented step
angles atan2(cross,dot) with compensation. Primary loss is RMS error
of the *unwrapped polar angle* in turns at 32 equally spaced positive
times per exact period through T. For the off-grid Verlet times in the
fixed-work arm use cubic Hermite interpolation of positions with endpoint
velocities. Report signed endpoint error, absolute peak sampled error
and final Euclidean position error separately. Use an independent
event test and off-grid convergence check. A small wrapped endpoint is
insufficient evidence of low phase error.

Record signed relative errors in H and L with positive scales |H0| = 0.5
and L0 = sqrt(1-e^2), including every integrator endpoint for extrema and
maxima. Per nominal period, bin accepted endpoints in (j-1,j] and record
their mean and range. Use the full-span OLS change (slope times T-1),
first versus last decile mean change and median within-period range R.
When T >= 10 call drift dominant only if both half slopes, full slope and
decile change agree in sign and both full-span and decile magnitudes
exceed max(2R, 1e-11). If max absolute error <= 1e-11, use 'floor'.
If both changes have magnitude <= max(0.25R, 1e-11), call it
'oscillatory' as a finite-window diagnostic. Else report 'mixed'.
A single period is 'short'. Report scale as well as classification.
No diagnostic proves boundedness for all time. Retain full cycle traces
for selected illustrative cases and log-spaced checkpoints for the rest.

At the beginning and after each full step stop on nonfinite state,
singularity, H >= 0 (loss of negative instantaneous energy), nonpositive L,
local h*L/r^2 >= pi/2, or an absolute step angle >= pi/2, in that priority
where defined. Treat angular violations as unresolved. This conservative
screen is not a proof of accuracy or permanent escape. Store failure reason,
first violating step, time and calls. Never score a partial run as finished.
Report success fractions for every comparison and keep failures in tables.
Summarize paired successes with medians and ranges, no inferential tests.
Rank by most completions then median primary loss over the common starts
of methods tied on completions. No shared start means unranked. For paired
wins use a 5% margin and 1e-11 turn absolute floor. Show near-ties and
coverage. Compare Verlet with RK4 across arms at the same B and T, and
across horizons at the same arm and B. Count opposite decisive wins on
the same start only when all required runs finish. Distinguish changes in
the winner from changes in completion.

## Predictions fixed before measuring

1. At matched step B=512, T=1 and e <= 0.6, RK4 beats Verlet on RMS phase
   by the margin above for every start. Missing pairs count against this.
2. At fixed work B=256 and e=0.3, RK4 beats Verlet by the margin on the
   paired median at T=1 and loses by it at T=1000. Require 8/8 pairs at
   each horizon. Test the reversal even if one or both parts fail.
3. At fixed work B=256, e=0.3, T=1000, expect drift-dominant H for RK4
   and oscillatory H for Verlet for all eight starts. At matched step
   B>=256, T=1000, e<=0.6, both kick-drift Euler and Verlet should finish
   with max relative |delta L| < 1e-10 throughout. Record exceptions.
4. Kick-drift Euler positions coincide with Verlet started at
   w0=v0+h*a(q0)/2. For a noncircular orbit at an integer return the
   predicted leading signed polar phase error in turns is
   T*h*3*e*sin(E0)*sqrt(1-e^2)/(2*(1-e*cos(E0))^5).
   Test at T=1 over e=0.3,0.6,0.8 using B=1024,2048,4096,8192,16384.
   At B=16384 expect matching signs and <=5% relative discrepancy at
   all 18 non-apsidal starts, and order in [1.8,2.2] over the last
   halving for all 6 apsidal starts (k=0,4). Report failures individually.
5. Explicit Euler should obey L_next = L*(1+h^2/r^3) in exact arithmetic.
   Check one-step identity numerically and check for any non-increasing
   L step in its scored runs. Expect none.

## Independent checks and dissemination

Compare to exact circular motion and a separately coded reference. Provide
state convergence at t=2.3 and a descending negative-x-axis y=0 event
at 3*pi/4 for e=0.3 and k=1 with cubic Hermite event localization, using
step counts 64,128,256,512,1024,2048 (state test uses h=2.3/N, event
test h=2*pi/N). Check expected state orders 1,1,2,4 before roundoff.
Use independent Python spot integrations, deterministic CSV, tests for
bookkeeping and a clean-extract rerun. Release only a private report
and reproducibility archive. No service calls in the experiment.
