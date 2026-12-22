# What can be inferred from an equal run?

A script deletes old lines, inserts new lines and keeps a sequence of ordered
equal pairs. Its localization is the two sets of unmatched positions. Different
orders of consecutive insertions and deletions can have the same localization.

## Shortest-path oracle

Write n and m for the old and new lengths. If L positions match, the edit
cost is n + m − 2L. Thus minimizing the cost maximizes L. A pair (i,j) can
occur in an optimum precisely when its lines agree and the least cost before
it plus the least cost after it equals the global minimum. Necessity follows
by replacing a suboptimal prefix or suffix. Sufficiency follows by joining
the two optimal pieces around the free match.

Let E be the union of those feasible pairs and L the optimum number of matches.
Every optimal alignment chooses L members of E. If the size of E equals L,
they all choose the same pairs. If it exceeds L, at least two optimal pair sets
are needed to supply the union. The unmatched old and new sets fix the ordered
matching of their complements. This also proves uniqueness of localization.
A position is forced changed exactly when no feasible matched pair touches it.

If a planted history costs more than the minimum, exact localization by a
shortest algorithm is impossible because the target sets themselves fix the
cost. A unique optimum can still disagree with that history. Conversely,
knowing the edit mechanism can sometimes identify an intervention even among
several shortest scripts. A known single fresh substitution leaves one visible
mismatch at the same old and new index.

## Copies and deletions

Fix an old file of n lines. Its R maximal equal runs have lengths r summing
to n, with S singleton runs. Choosing an old occurrence uniformly picks a
particular run with probability r/n. Growing that run from r to r+1 has
r+1 different one-insertion localizations, all observationally equivalent.
Greedy Myers picks the rightmost. In the copy case all patience anchors outside
the run survive in order and none can bisect the equal run. The region ultimately
falls back to the same prefix-greedy choice.

For r ≥ 2, inserting in an interior gap lets both outside-facing matches keep
their external neighbor, including the boundary sentinel. Inserting at an end
sacrifices one of those agreements. The other neighbor comparisons cannot improve,
so Context picks an interior gap. For r = 1 both ends tie and match-first chooses
the right one.

| Intervention | Probability per possible position within the chosen run |
|---|---|
| Uniform deletion | Each old location has probability 1/r |
| Adjacent copy | Each endpoint has 1/(2r), each interior position has 1/r |
| Uniform enlarged run | Each new position has probability 1/(r+1) |
| Endpoint only | Each endpoint has 1/2, every interior position has zero |

An interior gap has two adjacent-copy routes and an endpoint has one.
Multiplying these probabilities by r/n and summing across runs yields

| Rule | Myers and Patience | Context |
|---|---|---|
| Delete | R/n | R/n |
| Adjacent | R/(2n) | (R − S/2)/n |
| Uniform | sum over runs of r/(r+1), divided by n | same |
| Endpoint | 1/2 | S/(2n) |

For the adjacent rule the difference is the number of nonsingleton runs
divided by 2n. For an unconditioned IID alphabet of size K write q = 1/K.
A nonsingleton run can begin at position zero with probability q. At positions
1 through n−2 the previous line must differ and the next must agree, with
probability (1−q)q. Thus the expected gap for that ideal IID model is
[q+(n−2)(1−q)q]/(2n). It equals 12.5 percentage points for n = 64 and K = 2.
The implemented draws exclude entirely constant files to allow swaps. The
reported conditional predictions use the files actually sampled. The expected
gap conditional on those 1,024 binary files was 12.48092651 points.

No deterministic position rule can beat 1/(r+1) given the uniform enlarged-run
law and a fixed visible pair. With an unknown mixture of mechanisms, the
snapshots cannot reveal the mixture weight here. The intervention only changes
the hidden identity. This gives a concrete limit on what these scores measure.

## Minimal witnesses

| Old | New | Equally short tapes | Consequence |
|---|---|---|---|
| AA | A | DM, MD | Either old position can be deleted |
| A | AA | IM, MI | Either new position can be inserted |
| AA | AAA | IMM, MIM, MMI | Each new position is compatible |
| AB | BA | DMI, IMD | Keep B or keep A at cost two |
| A | B | DI, ID | Two tapes but just one localization |
| XAA | AAX | DMMI is uniquely optimal in localization | Forcing the X anchor uses IIMDD at cost four |

M is a match, D a deletion and I an insertion. A planted two-substitution
history for AB becoming BA costs four and needs both old and both new positions.
No two-edit explanation can recover it.

## The fresh-replacement diagnostic

A single fresh marker must be inserted, leaving exactly one deletion available.
The unchanged prefix can be matched optimally. At the mismatch a deletion first
permits insertion at that same position and then complete suffix agreement.
The forward match-delete-insert rule therefore needs no neighbor bonus in this
case. Matching every unchanged index also attains the largest neighbor score.
The only unavoidable disagreements are with the new marker as a neighbor.

The independent CSV audit enumerates every feasible old deletion for all 6,144
repeated-family fresh replacements. Of these 3,653 already had one shortest
localization, the neighbor score uniquely selected 1,099 more, and 1,392 still
had multiple top-scoring localizations. Selecting the rightmost among the top
deletions misses 880. This is a post-run analysis of the same data.
