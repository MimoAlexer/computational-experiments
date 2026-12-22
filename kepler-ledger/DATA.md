# Data dictionary

The reference tree contains 26 generated CSV and JSON files plus a hash
manifest. All times, lengths, energies and angular momenta are dimensionless.
No randomness or external data enter the experiment. CSV files use UTF-8,
a header row, comma separators, a decimal point and LF line endings.
The Rust files write the floating-point observations with 17 digits after
the decimal point in scientific notation. Analysis uses the standard
Python float representation. Empty score fields denote unavailable results.

## Numerical outputs

| Path under reference | Rows excluding header | Content |
|---|---:|---|
| raw/runs.csv | 4,096 | Complete preregistered design, including 464 stops |
| raw/cycles.csv | 49,431 | Selected completed nominal period bins |
| raw/samples.csv | 3,840 | Selected phase and Cartesian samples with exact coordinates |
| raw/checks.csv | 24 | Noninteger-time state and descending-axis crossing tests |
| raw/bias.csv | 120 | Signed one-return prediction for symplectic Euler and shifted Verlet check |
| dense/runs.csv | 4,096 | Same integrations with 128 phase samples per period |
| followup/runs.csv | 9,200 | Exact-work horizon scans at 32 samples per period |
| followup/bias.csv | 24 | Additional fine resolutions at e = 0.8 |
| refine/runs.csv | 7,664 | Every integer horizon in eleven observed switch intervals |

The repeated grids and anchor rows are checks. Treating them as independent
samples would inflate any count of evidence. The raw files store every
run's outcome. The standard export compacts within-run traces. To emit
all primary period bins, see the Rust `cycles` command in README.md.

### runs.csv

The key is (arm, method, e, k, b, t). Each row identifies one integration.

| Field | Definition |
|---|---|
| arm | step means equal h, work means equal charged force calls |
| method | explicit, symplectic (kick then drift), verlet (velocity form), rk4 |
| e | Eccentricity |
| k | Mean-anomaly start index, M₀ = 2πk/8 |
| b | Nominal level per reference period, in steps or calls according to arm |
| t | Requested horizon T in exact periods, always an integer |
| steps_planned, calls_planned | Allocation if the run finishes |
| steps, calls | Actual advance count and instrumented number of acceleration evaluations, including any triggering step |
| h | Fixed dimensionless step size for this run |
| status | ok, nonnegative_energy, rate, angle, orientation, singular or nonfinite. The last four did not arise on this grid |
| stop_periods | Time of the last state in units of the exact period. Equals T on success |
| x, y, vx, vy | State at completion or first guard violation |
| phase_rms | Primary loss, RMS of unwrapped polar angle error over all scheduled positive sample times, in turns |
| phase_end, phase_max | Signed terminal error and largest absolute sampled error in turns |
| pos_end | Euclidean position error at the integer return. The exact endpoint equals the initial position |
| energy_end, angular_end | Signed relative endpoint error, scaled by the positive magnitude of the exact invariant |
| energy_max, angular_max | Peak absolute relative error through the run, checked at all step endpoints and at initialization |
| *_min_signed, *_max_signed | Signed extrema of the same invariant error series |
| *_class | short, floor, drift, oscillatory or mixed for each invariant |
| *_span | Slope of period means multiplied by T-1 |
| *_decile | Mean in the last decile less mean in the first |
| *_range | Median of the per-period maximum minus minimum |
| *_slope_first, *_slope_last | Fitted change per period in each half |
| samples | Number of observations actually scored before any stop |
| explicit_nonincreasing | Accepted explicit Euler steps with L_next <= L, set to zero for other methods |
| max_abs_step_rad | Largest observed absolute oriented step increment in radians |
| max_local_rad | Largest observed h L/r² in radians, including the initial state |

Failed rows keep the final triggering state, costs, partial sample count
and angular diagnostics. Phase, position and invariant scores are blank.
A failed row can have valid earlier trace bins. Join to runs.csv before
using a trace for any completed-run statistic.

### Trace and validation fields

- **cycles.csv** adds period, energy_mean, energy_lo, energy_hi and the
  analogous angular fields for the current period. Here phase_end is
  the signed phase error at that period boundary. phase_rms accumulates
  from the beginning and phase_rms_period covers the current period alone.
  The compact export retains periods 1, 2, 5, 10, 20, 50, 100, 200, 500
  and 1,000 when reached. It keeps every completed period in the T=1,000
  examples (e,k,B) = (0,0,256), (0.3,1,256), (0.6,2,512), (0.8,0,1024)
  for both cost rules and all methods.
- **samples.csv** keeps the first and last two periods of those examples
  as available. sample starts at 1 and periods = sample/32. The coordinate
  columns compare numerical x,y with x_exact,y_exact. phase_error is
  signed, unwrapped and measured in turns.
- **checks.csv** uses n steps to time 2.3 for the state columns. state_error
  is the Euclidean length of the joint position and velocity error. A
  separate run uses n steps per period for event_time, the first decreasing
  y=0 crossing at negative x. event_error is event_time minus 3π/4.
- **bias.csv** gives the prediction, signed phase_end and phase_over_h
  for one period. max_shifted_distance is the largest stepwise Euclidean
  separation of symplectic Euler and the velocity-shifted Verlet run.

## Analysis outputs under reference/tables

| File | Use |
|---|---|
| summary.csv | Completion and stop counts, medians, minima, maxima and class counts per method and cell |
| rankings.csv | Overall ranks, prioritizing completions, then the median on starts common to methods with that completion count. No overlap gives a blank rank |
| pairs.csv | All 6,144 paired method decisions at a common start, with statuses and raw phase losses |
| transitions.csv | For each method pair, compare two levels of one factor holding all others fixed, including k. Unresolved and near-ties are separate. first_to_second means the first named method won at source and the second at target |
| comparison.csv | Velocity Verlet and RK4 loss medians, their ratio, paired counts and eight outcomes in k order. R and V are decisive wins, = a near-tie and X an unresolved pair |
| endpoint.csv | Unwrapped and wrapped phase errors and endpoint distances for the featured eight starts |
| stops.csv | All 464 primary stops, unchanged from runs.csv |
| claims.csv | Five preregistered verdicts and the quantities used to assess them |
| bias_test.csv | Original and extra signed-error rows, successive orders, mirror odd and even components, plus even/h² |
| sampling.csv | Fractional change RMS128/RMS32 - 1 for completed primary rows |
| horizons.csv | Per-horizon RK4 and Verlet comparison on the first follow-up grid |
| forecast.csv | Absolute drift d, Verlet growth a, angle factor, threshold prediction, observed bracket and log interpolation. detail is e = 0.3. retrospective cases switched by T=10 |
| integer_scan.csv | Every resampled horizon inside the 11 prospective brackets |
| refined.csv | Refined intervals, energy-model and phase-only estimates, errors and observed later changes |
| within.csv | Separate Python replay for the first two periods of Figure 3. Actual time coordinates use the 1,000-period work budget |
| results.json | Numerical audit totals, claim verdicts, sampling sensitivity and coarse follow-up findings |
| refinement.json | Fine-bracket audit and comparator statistics |

A decisive win requires an absolute loss difference exceeding both 5% of
the smaller loss and 1e-11 turns. Near-ties are separate. No failed method
wins a phase comparison. The four-method rankings use a separate ordering
that gives completion priority. A majority of pairwise start wins can
differ from the winner by start medians. Neither is an independent vote.
