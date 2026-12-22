# Methods and derivations

## Target and numerical model

The target is the **population variance of this finite stream**, V = Σ(x − μ)² / n. There is no n − 1 correction or inference about a population parameter. For a prefix, x and μ refer only to that prefix. The central comparison treats the actual stored binary64 values as exact numbers. It never uses an estimator under test as ground truth.

Calculations in Rust use scalar binary64 operations, round to nearest with ties to even, in the expression order in `src/kernels.rs`. The build invokes no fast-math or explicit fused multiply-add operations. Ordinary loops add left to right. All quantities used for the sweeps are far from overflow and subnormal ranges. The CLI restricts n to 1 through 65,536, p to 0 through 58, scale to −12 through 12 and the integer baseline multiplier q to −7 through 7.

## Reconstructing the observations

A case specifies h = 2^(scale − 10) and B = q × 2^(p + scale − 2). The stored input is x = fl(B + th). The two operands are exactly representable. This addition is the only rounding from latent observation to stored reading. In integer tick units B/h = q × 2^(p+8). The main and cross-check grids set q to zero for the label p = 0.

For each seed, SplitMix64 starts from that unsigned state, adds 0x9E3779B97F4A7C15 before each mix, uses the standard two multiply/xor steps modulo 2^64, and returns the high 12 bits for each draw. With state zero the first full word is 0xE220A8397B1DCDAF. Uniform ticks subtract 2,048 from one draw. Triangular ticks subtract a second draw from the first. The deterministic families draw no random words. The rare families use ticks 1 or 2 for all but the last point, which is one tick lower. The alternating family starts at tick zero.

Each ordered comparison first selects the required prefix in generated order. It then leaves it untouched, sorts ascending, sorts descending, or alternates the smallest and largest remaining stored readings. Reordering occurs after storage. A stable sort of values tied in binary64 would make no difference here.

## Two exact oracles

For tick residuals r, D = n Σr² − (Σr)². Then V = D h² / n² exactly. We calculate D once on latent ticks and once on stored residuals (x − B) / h. The measurement grid is an integer lattice scaled by a power of two. Rounding to a coarser binary64 grid still gives an integer number of ticks. The difference between B and x is small and exactly representable throughout this bounded experiment. Rust checks integrality and exact reconstruction. A separate Python implementation rounds the signed integer B/h + t directly to 53 significant bits, using discarded integer bits for exact tie decisions. It evaluates the different identity

    D = Σ count(r) × (n r − Σ r)² / n

where the inner sum counts every reading. The integer check includes zero remainder. Small Rust tests also compare D to the sum of squared differences over every unordered pair. These checks exercise different arithmetic paths.

The absolute value of a latent tick is at most 4,095. Since B is representable, the distance between a stored value and its latent value is no larger than the distance to B. Therefore a stored residual is at most 8,190 ticks in magnitude. The code enforces the conservative bound 8,192. With n ≤ 2^16, both nonnegative terms in D are at most 2^58. Checked signed 128-bit arithmetic leaves ample room. Squaring an absolute baseline inside this oracle would invalidate that argument.

## Operations compared

| Label | Formula and data access |
| --- | --- |
| raw | One pass maintaining S = Σx and Q = Σx². Return Q/n − (S/n)². |
| two_pass | First pass m = Σx/n. Second pass q = Σ(x − m)². Return q/n. |
| corrected | Same first pass. Also accumulate s = Σ(x − m) during pass two. Return (q − s²/n)/n. |
| welford | One pass starting at m = Q = 0. For index i starting at one, d = x − m, m ← m + d/i, Q ← Q + d(x − m) with the updated m. Return Q/n. |
| shifted | Welford after subtracting the first reading in the current order from every reading. |
| chan | Build a Welford state per contiguous block. Merge using the count-weighted equations below. Return the final Q/n. |
| chan_shift | Subtract the first reading of the entire ordered vector from every observation before forming blocks. All states use the same coordinate system. |

A state is (count, mean, sum of squared deviations). For left and right states (a,u,Q) and (b,v,R), define d = v − u, n = a + b, w = (a × b)/n. The merged mean is u + d × (b/n). The merged sum is (Q + R) + (d × d) × w. Count products fit exactly in binary64 in this domain.

A size-one leaf is a single observation. Larger leaves run Welford in input order. The balanced tree joins consecutive neighbors at each level, carrying an odd final node unchanged. Left folds associate from the left. Right folds associate from the right without reversing the operands. Each triple starts with the exact same immutable leaf states. Varying chunk size also changes those states, so a cross-chunk comparison includes more than tree shape. All main-grid and cross-check cases use four orders and chunk sizes 1, 16, 64 and 257. The [design record](PROTOCOL.md) and the per-case plan fields specify the other sweeps.

The primary data run simulates the floating-point operation graph on one thread. An additional schedule replay forms leaves concurrently by static contiguous assignments and joins independent pairs concurrently at each balanced level. Small levels run serially. The two unbalanced folds parallelize only leaf construction. Worker limits 2, 3, 4 × four input cases × two orders × three chunks × two choices of origin × three trees give 432 results. The test compares leaf counts, means and sums bitwise, followed by final state and output checks. This is a correctness test on one host. It does not measure parallel speedup.

## The one-step identities

Let the observations be two adjacent integers with binary64 spacing one and both in [2^52, 2^53). Write O and E for the odd and even endpoints. Let n be a power of two from 2 through 65,536, o the count of O and f = o/n. The exact population variance is f(1−f). In a perfect singleton tree, an all-O subtree carries O, and every other subtree carries E. At an equal merge with one of each mean, d = ±1, the multiplier b/n is ½ and the midpoint rounds to E. This proves the classification by induction.

For mixed data, the maximal all-O subtrees partition the odd observations. Each meets a sibling of size s whose mean is E. Exactly s/2 enters the squared-deviation sum. Other merges contribute zero. Every such quantity and their sum are small dyadics. The unshifted tree therefore returns f/2. If the whole sample is constant it returns zero, including f = 1. At f = 1/2 the incorrect mean is compatible with an exact variance.

One exceptional value one tick below an odd majority gives o = n−1 and a balanced estimate (n−1)/(2n), exactly n/2 times the truth. A one-unit translation swaps parity, giving 1/(2n). Their ratio is n−1. On the rare-last sequence the singleton left fold introduces a single correction (n−1)/n and returns the truth exactly at these lengths.

For two-reading Welford leaves the pairs EE, EO, OE and OO have respective M₂ values 0, 1, 0 and 0. Only OO carries the odd mean. In a mixed root, every maximal pure-odd subtree contributes half its size at the first mixed join. This adds exactly one per OO pair. Together with EO pairs the total M₂ counts the odd entries in second positions. The constant-root exception remains essential.

The common-origin control gives residuals 0 and ±1, with a single choice of sign per stream. Exact means in a size-s subtree have denominator s. At an equal merge the between-block correction is (k₁ − k₂)²/(2s), where k₁ and k₂ count the nonzero residuals in the siblings. The full M₂ is k(2s−k)/(2s). The integers involved, including alignment of child sums, fit within 53 bits here. Every perfect-tree operation with singleton leaves is therefore exact. Unequal merges, arbitrary data or larger Welford leaves need a separate argument.

## Why a neighboring length can behave so differently

Here the exceptional reading is last. Let r be the largest power of two dividing n. If n > r, let t be the largest power of two dividing n − r. Otherwise set t = 0. The balanced carry rule first completes a trailing perfect subtree of size r. For an odd majority its M₂ is (r−1)/2. If t > 0 the next join has a larger pure-majority sibling of size t. It contributes rt/(r+t) and moves the mean back to the majority endpoint because t is strictly larger. All later between-block corrections vanish. For an even majority and r > 1 the trailing subtree has already snapped to the majority and its M₂ is 1/2. For r = 1 there was no midpoint tie.

Thus for the rare-last input and either parity, the predicted real-expression M₂ before final division is

    1/2                                  if the majority is even and r > 1
    (r−1)/2 + rt/(r+t)                   otherwise.

Evaluate the expression with the same binary64 rounding at the unequal join and divide by n. For n = 4,095 the two final binary digits give r = 1 and t = 2, hence M₂ near 2/3. At n = 4,096, r = 4,096 and t = 0, so the odd-majority M₂ is 2,047.5. At n = 4,097 the values r = 1 and t = 4,096 give M₂ near one. The audit in `tools/check_tables.py` tests all 64 matching rare-last singleton rows. A rare-first input follows a different path.

## More than one tick

For one exceptional reading at signed distance ±g, the controls use a majority of 2^52 + 2,048 or 2^52 + 2,049. The exponents of n range from 1 through 16 and those of g from 0 through 10. This keeps both signs safely within the same interval of unit spacing. During exact halving the displacement from the majority in a block of size s is g/s. Its next correction is g²/(2s). For n ≤ g their sum is g²(1−1/n). For n ≥ 2g, the sum through size g is g²−g. The next correction adds g/2. After that tie the displacement is zero for an even majority, or one for an odd majority. In the odd case the remaining corrections sum to (n−2g)/2. These are the expressions in the paper. A separate integer path recurrence checks all 704 results.

## Error, summaries and limitations

For a floating estimate z, the analysis reads the archived bits and takes the exact integer ratio of z. It computes z − Vstored and z − Vlatent by integer cross multiplication. It rounds for reporting only after subtraction. The audit recomputes the rational differences independently with Python Fraction. A value matching a rounded display of the truth may still have a nonzero exact residual.

Relative estimator error is (z − Vstored)/Vstored. Summaries take the median of its absolute value, with the midpoint of the two central observations for even-sized groups. Percentile columns use nearest rank. An over-1% flag is a strict exact comparison. Tree range is (largest estimate − smallest estimate)/Vstored. Distinct bit counts include signed zero. Relative quantities for zero truth are left blank. Quantization summaries divide by Vlatent instead. A zero estimator with positive truth is a false zero. No result is clamped. The strict range-bound diagnostic checks z > (maximum − minimum)²/4. A last-bit excess can trigger it, so it is reported separately from practical error.

These deterministic, tightly bounded dyadic samples are stress tests. The control changes one scale factor with no overflow or underflow. The triangular cross-check changes several design variables at once. It checks whether the qualitative effects travel, without isolating which change caused their magnitude. Repeated orders, prefixes, translations, trees and seeds are deliberately paired. Their row counts do not define a random sample of deployed systems. The study does not cover weighted inputs, missing values, binary32, arbitrary precision libraries, extended accumulators, compiler fast-math or alternate rounding modes. No speed conclusion follows from the noisy timing record. No priority claim is made.

## Background

* B. P. Welford, [Note on a Method for Calculating Corrected Sums of Squares and Products](https://doi.org/10.1080/00401706.1962.10490022), Technometrics 4, 419-420 (1962).
* T. F. Chan, G. H. Golub and R. J. LeVeque, [Algorithms for Computing the Sample Variance: Analysis and Recommendations](https://doi.org/10.1080/00031305.1983.10483115), The American Statistician 37, 242-247 (1983). [Yale technical report](https://www.cs.yale.edu/publications/techreports/tr222.pdf).
* J. L. Barlow, [Error analysis of a pairwise summation algorithm to compute the sample variance](https://doi.org/10.1007/BF01385641), Numerische Mathematik 58, 583-590 (1990). A stable computation can still show a large relative forward error when variance is extremely small relative to the scale of the inputs.
