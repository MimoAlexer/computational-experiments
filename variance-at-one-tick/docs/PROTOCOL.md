# Protocol before the main sweep

This is a design record for a computational demonstration, not a public preregistration. The adjacent-value example was developed with small exploratory checks. The separate triangular distribution uses disjoint random streams, a different offset sign and magnitude, a non-power-of-two length, and a smaller scale. Its role is to check transport, not to make significance claims.

## Questions

1. Can the merge tree alone take a variance outside the bound imposed by the observed range? Can changing the low bit of every observation reverse the direction of error while all inputs stay exact?
2. When do everyday seeded data start to give large errors in raw moments, ordinary and corrected two-pass methods, Welford updates, or Chan merges? How much of that error was already in storage?
3. Does a common origin help across orders and distributions? Does reproducible scheduling imply accuracy?

## Set design

* Let h = 2^(scale - 10) and B = (base_q/4) 2^(p + scale). Real readings are B + h t with integer ticks t. Convert once to binary64. Record two exact rational variances, before and after conversion. All denominators use the population convention.
* Uniform map: n = 4096, seeds 10001 through 10016, tick values from the high 12 bits of successive SplitMix64 outputs minus 2048, base_q = 6, scale = 0. The p grid is 0, 8, 12, 16, 18, 20, 22 through 28, 30 through 40 by twos, 41 through 54, 56. The p = 0 control always has B = 0.
* Cross-check: triangular ticks from the difference of two successive high-12-bit draws. n = 4093, seeds 20001 through 20016, base_q = -5, scale = -7. Use p = 0, 22, 24, 26, 28, 32, 38, 42, 46, 48, 50, 52, 53, 54, 55, 56.
* Prefix sweep: first eight uniform seeds, n = 16 to 65536 in powers of two, p = 26, 38, 48, 52. Reuse the same stream prefix at each size. Compare with that prefix's exact stored variance, not a population distribution parameter.
* Scale sweep: first eight uniform seeds at n = 4096. Hold B = 1.5 x 2^38 while scale runs from -12 through 12 in steps of 3. Separately hold p = 38 and rescale both baseline and spread by factors 2^(-12) and 2^12 as a negative control.
* Structural examples: B = 2^52, h = 1. One last observation differs by -1 from a majority of B+1 or B+2. Also alternate between B and B+1. Use powers of two and probe adjacent lengths around 4096. Try singleton and non-singleton Welford leaves. For perfect singleton trees, enumerate all two-level input patterns of lengths 2, 4, 8 and 16 in both translations. Check an extension where the rare reading is 1 to 1024 steps away in powers of two, on both sides of both majority parities.
* Map and cross-check orders: given, ascending, descending, alternating lowest and highest. Diagnostic suites need only given and ascending. For the full maps use contiguous chunks of 1, 16, 64 or 257. Merges use left and right folds preserving orientation, plus a balanced adjacent-pair tree carrying an unpaired tail. The same immutable leaf states feed every tree. Real worker threads check scheduling separately.

## Reporting rules

Split total signed error into input and estimator components. Use the exact stored variance for estimator errors, and compare stored and latent variances separately. Report zero truth as its own stratum. Keep negative, false zero, genuine zero and nonfinite estimates. Count bit-pattern differences and measure the tree range divided by stored variance within matched groups. Summaries across seeds use medians and extremes or explicit counts, without pretending correlated orders and prefixes are independent samples. Use 1% as a visible error threshold for descriptions, not an accuracy standard.

Timings are descriptive and single-threaded only. Use fixed resident buffers, separate generation, warm up all candidates, rotate order, time identical numbers of readings per batch and keep every batch. No speed comparison if any method has p90/p10 above 1.20 or median absolute deviation above 5% of its median. Timings remain outside the deterministic replay check.
