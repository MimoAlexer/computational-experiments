# Exploratory follow-up plan

The primary results were visible when this plan was written. They remain
unchanged. This file predates the follow-up runs. The checks below explore
mechanism, robustness and failure modes. They are not additional successes
for any missed primary prediction.

1. Repeat the full grid at 128 rather than 32 phase samples per period.
   Use the existing Hermite position readout between steps for all methods.
   Compare failure sets, paired decisions, reversal counts and the worst
   change in RMS. Dense interpolation can expose sampling effects, not
   correct an inaccurate trajectory.
2. Extend the one-period signed bias test for every start at e = 0.8
   through B = 32768, 65536 and 131072. Report the two 5% misses
   (k = 3 and 5) from the original B = 16384, regardless of improvement.
3. Locate the first decisive median phase win for Verlet at fixed work
   B=256, e=0.3 by starting fresh at each integer horizon 1 through 80.
   Check all eight starts and report any reversals thereafter.
4. Estimate a crossover horizon from 10 periods of energy drift. This
   idea follows the original e=0.3 result. Use a separate unused grid of
   e = 0.15, 0.25, 0.35, 0.45, 0.55 and B = 256, 384, 512. For each
   (e,B), run RK4 and Verlet at exact equal work for all eight k with
   the same 32-sample readout and primary stopping rules. Use T = 1 to
   10 then repeatedly ceil(1.25*T) while T <= 2048. Summaries require
   eight paired starts. Keep incomplete cells and report any reversals.

   Let d be the median absolute RK4 OLS slope of period-mean relative H
   from T=10. Let a be the median Verlet RMS phase at T=10 divided by 10.
   If the energy error is approximately d*t and dominates RK4 phase, then
   n=(-2H)^(3/2) gives delta n approximately -1.5*d*t (signed). Integrate
   once for mean anomaly in turns and use the RMS of t^2 over [0,T].
   For small anomalies the time-RMS conversion to polar angle is
   F=sqrt((1+e^2/2)/(1-e^2)^(3/2)). Thus propose RK4 RMS approximately
   3*F*d*T^2/(4*sqrt(5)), Verlet RMS approximately a*T. Predict the
   first 5%-margin Verlet lead at T_hat=1.05*4*sqrt(5)*a/(3*F*d).
   No fitted constants from later horizons. This neglects frequency
   error unrelated to H, apsidal precession, short-window transients,
   slow variation of the drift, nonlinear angular response and the
   different Verlet step when the horizon changes.

   A decisive win means the larger median exceeds the smaller by both
   5% of the smaller and 1e-11 turns. Use the bracket from the sample
   immediately before the first decisive Verlet win to that first win.
   Count how many predictions fall inside. For a scalar error relative
   to a sampled estimate, log-interpolate the ratio RK4/Verlet to 1.05
   between these samples. Separately flag crossings at or before T=10
   as retrospective, not a forecast. Report all 15 cells, the median
   and maximum absolute fractional deviation in the prospective subset,
   and the count of unresolved or out-of-window cases. No tuning after
   inspecting this grid.
