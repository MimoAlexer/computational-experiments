# Can a one-time clock correction preserve cause and effect?

Private preregistration for Alex's journal | 2026-12-19 UTC | version 1

This is a synthetic experiment. No real traffic, services or clocks are being measured. This plan is frozen before running any traces. Its separately saved private copy records the order of work. Reasoned predictions and small fixtures are specified in advance. No external registry or blinded operator is claimed.

## Design fixed before measurement

One trace has four processes A through D and 48 request/reply transactions. Each transaction is a request send, a receive, a reply send and a reply receive, in that order. Draw a uniform ordered pair of different processes for each transaction, a start jitter from 0 through 19,999 microseconds, one shared link jitter from 0 through 1,999 microseconds, and service from 500 through 3,499 microseconds. Use a deterministic SplitMix64 stream reduced modulo the range. Time is signed integer microseconds.

For zero-based transaction i, the start is (i div B) * B seconds + 0.5 seconds + start jitter. Thus clustering changes idle gaps and the distribution of clock ages as well as simultaneous activity. For one seeded random ranking of nodes, lower to higher takes 10 + L ms, higher to lower takes 10 - L ms, plus link jitter in both directions. Round trip is held fixed for a given transaction. Generate the graph before assigning clocks. Each process executes in true-time order with ties by (transaction, phase). Edges are successive local events and each send to its matching receive. The transitive closure is the reference. Independent transactions may become causally connected through shared processes.

Independently permute profiles [-S, -S/2, S/2, S] ms, [-D, -D/2, D/2, D] ppm and signs [-1, -1, +1, +1] across nodes. Reuse exogenous draws across all cells of one seed. The wall reading is true time plus initial offset plus elapsed time times ppm / 1,000,000 truncated toward zero, plus a persistent step J on the receiver of transaction 24 starting 1 microsecond after its request receipt. This deliberately puts a step inside a reply interval. It tests susceptibility, not natural failure rates.

Each node echoes a synthetic reference probe at time zero. The reference sends at -a and observes the response at +b, with a = 10 + sign * C and b = 10 - sign * C in ms. Subtract the node's reading at zero minus the midpoint of the two reference timestamps from every subsequent reading. This estimates a constant offset plus (a - b)/2. Reversing C reverses each bias without changing the graph, raw readings or round trip. This is an idealized single calibration, with no filtering or later resynchronization.

## Frozen partitions

- Development, d00000 onward. Seeds 1 through 16. Full product S in {0, 12, 60} ms, D in {0, 100, 500} ppm, C in {-8, 0, 8} ms, L in {0, 8} ms, B in {1, 8}, J in {-40, 0, 40} ms. 324 cells per seed and 5,184 traces.
- Fresh-seed holdout, h00000 onward. Seeds 1001 through 1008. Same grid, 2,592 traces. Primary numerical comparison.
- Shifted holdout, x00000 onward. Seeds 2001 through 2008. S = 24 ms, D = 250 ppm, C in {-5, 5} ms, L = 5 ms, B = 4 and J in {-20, 0, 20} ms. 48 traces. Report separately.
- Nested loop order is seed, S, D, C, L, B, J, with J fastest. Three hand-calculated fixtures are outside these partitions. Run development and exact checks first. Freeze simulator source before generating holdouts. Report any change or failed prediction. No stopping based on observed effects.

## Comparisons and predictions

Sort raw, midpoint-corrected, Lamport, and hybrid logical clock (HLC) timestamps. Primary HLC uses corrected readings. A secondary HLC uses raw readings to separate calibration from logical repair. Break native ties by (node, local sequence), never a global chronological ID. Lamport takes one plus the maximum preceding local or incoming send value, with absent values zero. HLC takes the largest available wall, preceding local physical or incoming physical field. If that maximum occurs on prior stamps, increment the highest associated counter. Otherwise use zero. Compare four-component vector stamps against both directions of graph reachability on every pair. Vectors merge incoming maxima then increment the local component.

1. With C = D = J = 0, midpoint correction removes even large fixed offsets exactly. With S = D = J = 0, nonzero C can introduce strict reversed messages on originally perfect clocks.
2. Corrected message inversions occur with drift alone at D = 500 and short links (C = J = 0, L = 8). A targeted negative step reverses local order in each main-grid trace with J = -40. A positive step cannot reverse a local wall clock with these rates. For every message a strict physical reversal occurs exactly when the residual error at send minus that at receive exceeds one-way delay. Equality is a tie.
3. Lamport and both HLCs must have zero reversed causal pairs and zero native causal ties. Vector comparison must match the graph everywhere. Any failure is an implementation error to investigate, not a competing estimate.
4. Every total display positions every concurrent pair. Even a perfect causal sort can reverse strictly distinct true times of concurrent events. Predict that corrected HLC has lower such reversal rate than Lamport in each holdout, but a nonzero rate. Predict a larger concurrent share for B = 8 than B = 1 on the main grid.
5. Corrected HLC can have worse absolute time fidelity than the corrected wall it consumes. Look for at least one worse trace in each holdout. Report both improvement and deterioration counts. No aggregate direction is assumed.

## Endpoints and checks

Count reversed final sort positions on message edges (primary), local edges and all reachable unordered pairs. Count native key ties separately, including ties on concurrent pairs. Report concurrent share among all unordered pairs and chronological disagreements only among concurrent pairs of distinct true times. Report absolute display error against true time for each wall or HLC physical field in ms, with mean absolute error and pooled nearest-rank 95th percentile. Lamport and vectors have no physical display error. Pool numerators and denominators within split. Use seed-level ranges to show variation, never treat correlated pairs or repeated clock variants as independent trials. Coupled seeds permit matched contrasts. Partition-specific summaries, calibration and link contrasts, clock-step direction and burst contrasts are descriptive.

Hand work uses ms. Twin consists of A to B at (10,12,13,15) and C to D at (11,17,18,20), perfect clocks and only B with (a,b) = (9,1) instead of (5,5). Expect 12 causal and 16 concurrent pairs, 2 corrected causal reversals including 1 of 4 messages, and 2 HLC versus 3 Lamport concurrent disagreements. Step is the A to B chain with symmetrical probes and a -40 ms B step at 12.5 ms. Expect one local reversal. Tie is D to A at (10,12,13,15), A initially 2 ms slow, symmetric probes. A raw native tie reverses the request by node order.

Independently reconstruct edges, reachability, timestamps and all per-trace metrics from saved records in a second language on development and fresh-seed indices divisible by 97, every shifted trace and all three fixtures. Validate repeated generation byte for byte after clean extraction. All post-run analyses outside this plan are exploratory.
