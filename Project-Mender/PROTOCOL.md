# Project Mender | benchmark protocol

Internal design note, fixed after the 96-seed development pilot and before running the analysis samples. This is not an external preregistration.

## Question

With a finite, identical nominal repair budget, how many scratches can a synthetic seam tolerate before its first connected damage path? Compare concentrated and uniform placement on exactly the same damage histories. Screen for a reversal when the assumed corner becomes uninformative or moves. A related game mechanic inspired the premise. No game assets or data enter the simulation.

## Design fixed for evaluation

* Keep the development values in configs/pilot.json. At 54 events the pilot still had variation in both focused and uniformly sampled survival across the scenarios. Time until first crossing avoids collapsing early failures to a common final status.
* Main analysis uses 4,096 new independent paired seed IDs starting at 100001. One seed fixes both the layout draws and the loading stream, separately. All policies and environments share the corresponding draws. The primary contrast is focus minus random in the mean number of completed crossing-free events, restricted to the first 54. The three primary environments are edge, uniform and opposite. Positive differences favor focus. Expect gain at the marked corner, losses for uniform and opposite. The halfway switch is exploratory.
* Record first crossing T in 1..54, or 55 when censored. Score = T - 1. Secondary outcomes are survival through 54, end damaged fraction, and spending. Continue after first crossing. No-repair control is deliberately zero budget. Active layouts have the same reservoir count and radius in each comparison.
* Report paired marginal 95% Monte Carlo intervals on mean differences, plus a joint check using Bonferroni over the three primary contrasts. Compare analytical standard errors with resampling whole seed IDs. Summarize endpoint survival with Wilson intervals and paired differences with discordant counts. Sensitivity and sweep intervals are pointwise and descriptive.
* Sweep 2,048 distinct seeds from 300001 over 21 mixture weights and 16 nonzero displacements. Reuse the zero-displacement, 0.75-weight point for both curves. Identify sign-change brackets only on the sampled grid. Explore a second question by mixing whole edge/opposite histories with probability of a correct forecast, independent of outcomes.
* Sensitivity uses 1,024 distinct seeds from 200001, shared across settings. Vary one factor at a time, including resolution, adjacency, readout timing, stock, scratch geometry, repair radius and band width. Band width affects the placement distribution and the biased loading component. Resolution preserves continuous geometry.
* Independently check path status by a minimum-intact-cell path calculation on a fixed seed subset. Check per-event subsets, edge-translation symmetry for the bare control, nonreactivation, and order invariance. Compare the topology measure with residual area.
* This is a synthetic connectivity benchmark, with no conversion to waterproofing, transport, enclosure lifetime or coating specifications.
