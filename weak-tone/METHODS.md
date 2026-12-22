# What the detector measures

The question is a binary decision at a known target frequency. The model,
thresholds, four tests and failure criteria are in [PROTOCOL.md](PROTOCOL.md).
This note gives the derivation and audit details. The experiment is a worked
illustration of established tradeoffs in window selection.

## One coefficient

For real input x and a periodic window w, write

    Z(x) = (2 / sum w) sum_j w[j] x[j] exp(-2πi k j/N)
    k    = N/4
    S    = |Z(x)|

The factor two accounts for the two images of a real cosine. At this specific
bin, the second image of an exactly on-grid target has zero window response.
The coherent gain sum(w)/N is 1, 0.5 or 0.42. The normalized target phasor
is 0.020 exp(iψ) for any of the windows. The Rust projection exploits the
sequence 1, -i, -1, i and precomputes real cosine and sine responses for the
neighbour. It uses the same time-domain noise vector in every cell of a trial.

## Leakage of a real cosine

At a gap d = (target - neighbour)N/Fs measured in native bins, define

    K(x) = exp[-iπ x(1-1/N)] sinc(x) / sinc(x/N)
    R(x) = K(x) + sum_{m>=1} a_m [K(x-m)+K(x+m)] / (2 a_0)

Here sinc(x) = sin(πx)/(πx), continued to 1 at zero. K is the normalized
geometric sum, periodic in N, with the removable singularities handled
explicitly. The window coefficients for the constant, first cosine and
second cosine are (1,0,0), (0.5,-0.5,0), and (0.42,-0.50,0.08).

With the strong cosine at unit peak and phase φ, the exact complex leakage is

    L(φ) = R(d) exp(iφ) + R(N/2 - d) exp(-iφ)
    RMS  = sqrt(|R(d)|² + |R(N/2 - d)|²)

The second term matters because the samples are real. The RMS averages over
strong phase only, in units of peak amplitude after normalization. It is
distinct from the RMS of a time-domain sine. At zero phase the amplitude
in the padding figure is |L(0)|. Applying the window before padding leaves
the sum and original normalization at each old bin unchanged. At a fixed
4/3-bin gap, the image term and projected noise still change with N.

## A probability check without simulation

Let B = N sum(w²)/(sum w)² denote the equivalent noise bandwidth in bins.
Because k = N/4, the real and imaginary axes draw on disjoint samples. The
two sets have equal window energy for these lengths and cosine windows.
For independent zero-mean Gaussian samples of variance σ², the normalized
quadrature variance on each axis is s² = 2σ² B/N. Hence the noise-only
score is Rayleigh and its upper 1% quantile is

    t0 = s sqrt(2 ln 100) = 2σ sqrt(B ln 100 / N).

Conditional on the complex mean μ, S²/s² is noncentral chi-square with
2 degrees of freedom and noncentrality |μ|²/s². The oracle evaluates its
upper tail at (t/s)² and averages over the independent phases. The strong-only
mean is L(φ), the two-tone mean L(φ) + 0.020 exp(iψ). The mean for an isolated
weak tone has constant magnitude 0.020.

The independent Python implementation uses a finite geometric sum for the
window response, SciPy window generators and FFTs for cross-checking, and
64 then 128 equally spaced phase values on each axis to test convergence.
A scalar root search sets the model strong-only exceedance to 0.01. The
empirical threshold used by the detector always comes from the separate
calibration records.

The columns p_noise and p_weak use the noise-only cutoff. The columns
p_false_naive and p_hit_naive use that same cutoff in the presence of the
neighbour. The final two fields p_false_matched and p_hit_matched use the
neighbour-plus-noise cutoff. Their counterparts in evidence/oracle.csv are
model probabilities conditional on the actual fitted thresholds. The fields
ending in _ideal use theoretical 1% thresholds. The oracle checks 90 entries,
including repeated isolated controls across modes. They are correlated.

## How to read the four intervals

Each paired difference is a contrast of indicators using separate cutoffs
but shared random draws. For example, at 512 samples, the rectangular-only
and Blackman-only counts are 2,858 and 1,605. Their difference divided by
12,000 is 0.1044167. Reusing the same trial indices in both windows preserves
this dependence. The bootstrap samples calibration and testing separately,
refitting both cutoffs before counting paired hits. Marginal Wilson intervals
condition on a fitted cutoff. They do not replace this paired analysis.

The first interval ran from 8.41 to 12.08 percentage points. The analytic
population difference at exactly equal false-alarm probability was 8.16
points. The fitted thresholds put the two true false-alarm probabilities at
1.138% and 0.905%. At those cutoffs the model predicts a 9.39-point gap.
The particular test draws put it at 10.44. The observed interval missed
the ideal target by 0.25 points. The four five-point decisions still hold,
including under the ideal model. The miss is retained without changing seeds,
thresholds or the original intervals. A single experiment cannot establish
frequentist coverage.

## Post hoc checks using the same records

The overlap and phase analysis followed the verified checkpoint. It introduces
no further calibration, sample, hypothesis test or fitted classifier. The
relative angle in Figure 1 is arg(exp(iψ)/L_rect(φ)) wrapped to [-180°,180°).
Each phase group is 30° wide. Both windows use the rectangular reference.
The angle between the two leakage phasors is about 180° because the target is
in the first rectangular sidelobe and the central Blackman lobe. It is not a
claim that two detectors can never agree. Near zero relative angle the weak
target reinforces rectangular leakage. Near either end of the phase axis
it reinforces Blackman leakage instead.

A useful identity checks the phase reconstruction for every short record.

    S_both² - S_strong² - S_weak² + S_noise² = 2 Re[conj(Z_weak) L(φ)]

Here Z_weak denotes the noiseless weak phasor. The four scores on the left
all contain the same noise, which cancels. The diagnostic checks both
windows against the identity to 1e-12 absolute. For the longer records,
Hann and Blackman logged 11,650 joint hits, 95 Hann-only, 53 Blackman-only
and 202 joint misses. The difference of 42 is a net count.

## Verification boundaries

- The time-stamped private protocol and checksums retain the primary
  comparisons and failure criteria. The reported validation tolerances
  are diagnostic screens, not a measure of statistical significance.
- The independent recount checks every row, exact rank, count and Wilson
  bound. FFT replay checks 360 selected scores and all 3,465 spectrum points.
  The model probabilities use a different calculation from the Rust loop.
- This setup fixes the target on-grid and gives the detector a stable
  nuisance distribution. The three lengths do not identify a crossover
  frequency, a universal window ranking or a two-peak resolution limit.
  Random phase cancellation can also make the score smaller with a target
  present. A different statistic could use that information.
- The results describe synthetic records. The article makes no claim about
  hearing, hardware, a particular recording chain or CPU throughput.

## Background

- F. J. Harris studied windows for nearby harmonic interference in the
  [Proceedings of the IEEE, 66(1), 51–83 (1978)](https://doi.org/10.1109/PROC.1978.10837).
- The periodic option of the SciPy
  [Hann](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.hann.html)
  and [Blackman](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.blackman.html)
  routines supplies independent coefficient checks.
- The [MathWorks padding example](https://www.mathworks.com/help/signal/ug/amplitude-estimation-and-zero-padding.html)
  illustrates how interpolation affects off-bin estimates.
- The probability calculation uses the
  [Rice distribution](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.rice.html)
  through the [noncentral chi-square survival function](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ncx2.html).
- See [NIST on Wilson intervals](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm)
  and [SciPy on paired and percentile bootstraps](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.bootstrap.html).
  The two-split resampling and the multiplicity allocation are choices of this protocol.
