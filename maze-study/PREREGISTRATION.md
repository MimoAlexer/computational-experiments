# How carving a maze changes its shape
Private, prospective protocol for an original computational experiment. Version 1.
This local record and its SHA-256 digest are frozen before computing any experimental outcomes. The UTC time is the project computer's clock, not a public registration or an independent timestamp. Any deviations must be disclosed.

## Scope and hypotheses
A maze is an unrooted labeled spanning tree of the open w by h grid of cells. Legal edges join orthogonal neighbors. No wrapping, obstacles, forced passages, exits or extra edges. A dead end is a degree-one cell, endpoints included. Choose the following five conditions.

- dfs_random and dfs_nw run depth-first search with backtracking and uniform choices among unvisited neighbors, starting at a uniform cell or the northwest cell.
- kruskal considers a uniform permutation of undirected edges and joins disconnected components. There is no root.
- wilson_random and wilson_nw attach loop-erased simple random walks to a uniform or northwest root. Launch walks from the first remaining cell in row-major order. No weighting or cutoff.

Primary prediction for each large grid: uniformly started DFS gives (1) a lower mean fraction of leaves, (2) a higher mean all-pairs path length, (3) a higher mean diameter and (4) a higher mean sampled route tortuosity than each of rootless Kruskal and uniformly rooted Wilson. These are population-mean predictions over generator draws, never claims about each maze. The Kruskal versus Wilson ordering is an open secondary question.

## Exact stage and production audit
Before the larger runs enumerate every labeled tree on 2x2, 3x2 and 3x3. Index cells by y*w+x from the top left, edges east then south per row-major cell starting at bit 0. Compare subset connectivity counts with reduced Laplacian determinants. Compute exact rational laws for all five conditions by DFS decision trees, Kruskal component merge choices, and Wilson simple first-hit paths using killed-walk minors. Independently check every probability with a Python standard-library implementation using different reasoning (local DFS orders, Kruskal precedence, Wilson hitting probabilities). Report support and total variation from the uniform law, including exact ties. A single equal law refutes a claim of nonuniformity on every grid for that condition. One unequal mass refutes uniformity on that graph.

Then make 250000 production draws per tiny graph and condition. For M = 5 times the sum of tree counts, let L = ln(2M/0.01). For each tree of probability p flag any impossible outcome or absolute frequency error > sqrt(2p(1-p)L/N) + 2L/(3N). This conservative Bernstein/union rule has at most 1% family false alarms under independent draws. Report empirical total variation from the appropriate exact law regardless of flags. Stop and diagnose failed exact checks or flags before continuing. Preserve any flagged audit and disclose changes. No tuning of seeds or sample counts.

## Larger stage
Use 16x16, 32x32, 64x64 and 64x16 (width first), the last matching 32x32 in area. Panels A and B each contain 1024 blocks per grid. A block has one tree per condition. Draw a shared uniform generation root for the two random-root methods. Use each method's own stream for generation, replaying the same stream in its NW variant. Kruskal appears just once per block. Independently draw 32 ordered pairs with replacement across pairs, each uniform over distinct cells. Use the same pairs for all five trees. Measure NW to SE and NE to SW separately, whatever the root.

Use the xoshiro256++ PRNG with four SplitMix64 seed words. Master key 0x4d415a455f323631. Stream key = SplitMix64 finalizer(master XOR ((stage<<56) | (grid_index<<48) | (panel<<40) | (block<<8) | tag)). Indices start at zero in the grid orders above. Stage 1 is tiny with panel 0 and block = draw number. Stage 2 is large. Tags 1 root, 2 route pairs, 3 DFS, 4 Kruskal, 5 Wilson. Use rejection to remove modulo bias. Use no unrecorded randomness.

## Outcomes
All distances count edges. For each tree measure
- leaves / all cells, leaves on the perimeter / perimeter cells (corners included once) and interior leaves / interior cells
- exact mean path length over unordered distinct pairs via sum of s(n-s) across all edge cuts divided by n(n-1)/2
- diameter by two breadth-first sweeps
- mean of the 32 individual path length / Manhattan distance ratios, our grid tortuosity measure
- mean of those 32 lengths, total turns divided by total possible turns on those paths, and both fixed diagonal lengths.
A turn is a change of axis at an internal vertex. The turn fraction is zero if no turn is possible. These secondary measures distinguish detour from turning and endpoints. Check that every tree is connected with n-1 legal edges. Retain raw observations, seeds, masks and route data. The paired main image uses A, 32x32, block 0, NW to SE, DFS random and Wilson random. Do not select for size of the effect. Also show all three main methods.

## Inference and decision rules
The unit of replication within a panel is a fresh maze block, not a cell or path. Use independent streams between blocks. Compute means, sample SDs and normal-approximation 95% intervals (mean +/- 1.96 SE). Compute contrasts on within-block differences. Pool A and B for descriptive summaries only, retaining separate panel estimates. Report raw reversal and tie counts per contrast. A single strict reversal refutes an individual universal ordering only. If one occurs, identify the first by grid, panel, block for DFS random versus Wilson random on NW to SE length, a secondary endpoint illustration.

For the four primary outcomes, two comparators, four grids and two independent seed panels, use paired mean differences +/- 3.5 SE across the 1024 blocks per panel, conservative Bonferroni normal approximation for 64 two-sided intervals at family level 5%. Orient differences so the prediction is positive. A given outcome replicates only if all 16 lower limits exceed zero. All four must replicate to call the full prediction replicated. Any upper limit below zero is a counterexample to that mean prediction within scope. Any other failure to clear zero is inconclusive. No optional stopping. Describe the secondary contrasts with pointwise intervals only, including Kruskal versus Wilson, perimeter versus interior, random versus fixed starts for DFS and Wilson, and diagonal route lengths. An interval covering zero is not proof of equality. No extrapolation to all grid sizes, human difficulty, or optimal maze design.

## Reproduction
Run the exact stage, independent audit, tiny sampler check and large stage in that order, then compare a fresh clean-extract build against recorded table hashes. Report tests, independent review and any limitations. All work and output stay private.
