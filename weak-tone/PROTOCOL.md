# Before looking at the data

## Question and hypothesis

Can the same single-frequency detector prefer a different window after a longer
record separates a weak sinusoid from a strong neighbour? I expect a low noise
bandwidth to help on short records and a lower sidelobe response to matter as
the gap grows in bins. I also expect an apparently excellent hit rate to be
misleading when a threshold calibrated in empty noise meets a strong neighbour.

This is a private, local, time-stamped protocol, not an external registration.
Freeze it before any trial data or analytical power curves. Keep the original
file, digest, all cells and failed predictions. Fix implementation errors openly
and rerun the same design. Any post hoc work must be labelled separately.

## Fixed signal and score

- Real records, 4,096 samples per second. Take prefixes of length 512, 1,024
  and 2,048 samples (125, 250, 500 ms) from a common trial. No DC removal.
- At n = 0,...,N-1 use independent real Gaussian noise of standard deviation
  0.10. The two optional components are cosines of peak amplitude 1.0 at
  f_s = 1,024 - 32/3 Hz and 0.020 at f_w = 1,024 Hz. Draw independent uniform
  phases in [0,2*pi) for the two tones per trial. The primary gap in native
  DFT bins is 4/3, 8/3, 16/3. The strong tone is always off-grid.
- Prespecified control at N = 1,024 and 2,048 holds the gap at 4/3 native
  bins by replacing f_s with 1,024 - (4/3)*4,096/N. At 512 the arms coincide.
  Also test the weak tone with the strong tone absent.
- At each N compare identical records using a rectangular window, periodic
  Hann (0.5 - 0.5 cos u) and periodic three-term Blackman
  (0.42 - 0.50 cos u + 0.08 cos 2u), u = 2*pi*n/N.
- Score S = 2 |sum_n w[n] x[n] exp(-i*pi*n/2)| / sum_n w[n]. Decide present
  if S strictly exceeds a fitted threshold. This is one known target frequency,
  with unknown phase, no search, fitting of the strong tone, subtraction,
  neighbourhood scan, or choice of the best bin. No zero padding in inference.
  The real tone's negative-frequency image must be retained.
- Use time-domain noise, direct weighted quadrature projections and linear
  superposition of the individual responses. Test against full real records.
  Use binary64. Do not add crates or require a graphics processor.

## Sampling and thresholds

Use SplitMix64 starting states 0xA17E202612190001 for 19,999 calibration
trials and 0xA17E202612190002 for 12,000 evaluation trials. These initial
states define separated pseudorandom streams. Use the upper 52 bits of each
draw with a half-unit offset and divide by 2^52. Draw strong phase then weak
phase, then 1,024 pairs of standard normals via Box-Muller, cosine then sine.
Share phases, noise and prefixes within a trial, across all windows, arms and
signal states. Calibration never uses the evaluation data.

For each N and window fit T0 from noise only. For each N, gap and window
also fit Ts from the strong tone plus noise with no weak tone. Use the 19,800th
smallest score (one-based) for each, giving 1% expected exceedance on a new
exchangeable continuous observation. On fresh draws record six rates.

| Threshold | Null state | Alternative state | Purpose |
| --- | --- | --- | --- |
| T0 | noise | noise + weak | isolated target baseline |
| T0 | noise + strong | noise + strong + weak | leakage diagnostic only |
| Ts | noise + strong | noise + strong + weak | main power comparison |

Always report the false-alarm rate together with power. Matched refers to a
matched *null population*, not a matched filter. No threshold tuning, extra
seeds, early stopping or rejected trials. The nominal size is per one test.

## Predictions and decision rule

Four confirmatory differences in detection probability, left minus right.
Use the fixed-Hz arm unless specified. I predict each exceeds 0.05.

| ID | N | Scene | Left | Right |
| --- | ---: | --- | --- | --- |
| H1 | 512 | strong neighbour, Ts | rectangular | Blackman |
| H2 | 1,024 | strong neighbour, Ts | Blackman | Hann |
| H3 | 2,048 | strong neighbour, Ts | Hann | rectangular |
| H4 | 512 | isolated weak tone, T0 | rectangular | Hann |

Use 3,999 nonparametric bootstrap replicates per difference with NumPy
Generator(PCG64(2026121900 + hypothesis number)). For each replicate draw
19,999 calibration indices with replacement and separately 12,000 evaluation
indices with replacement. Use the same indices for the two windows and refit
both thresholds. Use linearly interpolated 0.00625 and 0.99375 quantiles for
a two-sided 98.75% percentile interval. This Bonferroni allocation targets
approximately 95% simultaneous coverage for four comparisons. Mark supported
only if the lower bound exceeds +0.05. If the upper bound is at most +0.05,
mark contradicted at the chosen margin. Otherwise mark inconclusive.
An unresolved prediction is not a pass. All other comparisons are descriptive.

Report pointwise 95% Wilson intervals for individual evaluation proportions
conditional on the fitted thresholds. Show counts. Do not treat paired arms as
independent. Evaluate only after the following prespecified checks succeed,
or explicitly report a failed check and withhold confirmatory interpretation.

## Checks and failure criteria

1. Unit on-grid amplitude, coherent gain (1, 0.5, 0.42), equivalent noise
   bandwidth in bins (1, 1.5, 1.726757369614512), direct time-domain projection
   versus linear combination, and the same estimate on an 8x padded grid
   must agree with their reference to 1e-10 absolute. Illustrate 4x padding
   of 512 versus 2,048 genuine samples on the same 2 Hz grid.
2. A separate Python implementation must check leakage RMS including the
   image against an independent Fourier calculation to 1e-10 absolute,
   and predicted probabilities by phase quadrature with changes of at most
   1e-6 on refinement. Use the Gaussian projected-noise distribution.
3. The noise quantile must agree within 5% relative with
   2*sigma*sqrt(ENBW*ln(100)/N). The exact null exceedance of each fitted
   threshold must be between 0.005 and 0.015 under the generating model.
   Held-out noise-only and matched strong-present false alarms must each
   be between 0.004 and 0.016. These are diagnostic guardrails.
4. At each fitted threshold compare every observed evaluation rate to the
   independently predicted probability p. Allow 6*sqrt(p*(1-p)/12000)
   + 2/12000 absolute error. Do not demand a 1% strong-only false-alarm
   rate under T0. The discrepancy is a result.
5. Recompute thresholds, counts and intervals from the trial CSV. Repeat the
   public entry point in a clean output directory and check deterministic
   files byte for byte on this environment. Test that an existing directory
   is refused. Save the raw records, environment, analysis and a verified
   checkpoint before any optional extension.

## Boundaries

The outcome is detectability by this amplitude test in a specified synthetic
population. It is not identification of two peaks, a general resolution limit,
an audio benchmark or evidence about any device. The control holds separation
in bins, not noise variance, constant. The continuous transform changes with
observation duration or window shape. Padding samples that transform on a
denser grid and does not add observations. No hardware performance claims.
