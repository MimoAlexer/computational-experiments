# Data dictionary

## Units and keys

The primary unit for a method comparison is one original document within a
family and edit rule. There are 1,024 documents per family, each 64 lines.
All line positions are zero-based. Each CSV is plain UTF-8 with a header, decimal
points and LF line endings. A dot in a list or optional metric field means
empty or inapplicable. Sets of positions are sorted space-separated integers.
Read encoded documents and seed values as strings.

Use these relative paths within the extracted folder.

| Scope | Files | Histories | Patches |
|---|---:|---:|---:|
| data/main | 5,120 | 36,864 | 110,592 |
| data/holdout | 2,048 | 16,384 | 49,152 |
| Registered total | 7,168 | 53,248 | 159,744 |
| data/exploratory | Same files | Same histories | 212,992 diagnostic records |

The three copy labels reuse the same visible input pair. They must stay paired.
The totals count histories rather than distinct text pairs. Other arms also
share the base file. A single intervention often has a natural denominator of
6,144 across the repeated-text families. Within each family it is always 1,024.

## Files in main and holdout

### documents.csv

The key is (family, rep). The seed_hex field gives the state of the document
stream before its first draw. The old field encodes the original file. The runs,
singletons and widths columns record maximal contiguous equal runs.

Each character stands for one entire line. The value of a line is the character
itself, optionally followed by a newline if writing text to disk. Byte equality
of two symbols is exact line equality. The Rust API uses interned u16 values in
the order ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_.!?
with the last two values reserved for fresh lines. The dot is a valid line only
inside a document field. Numeric symbol order never supplies identity.

Families are unique (a permutation of all 64 values), iid2, iid4, iid16, iid64,
ribbons (four symbols, alternating run values with lengths 1, 2, 4 or 8 and the
last truncated), and echoes (four independent eight-line templates from eight
symbols in order A B A C B D A D). Templates may coincide by chance. Ribbons
and echoes are the held-out families. Uniform draws use finite-range rejection.

### histories.csv

The key is (family, rep, arm). The field new is the visible edited file.
The optional source is the shared old-side index used for the copy family.
The truth_old and truth_new fields are the ID-derived removed and inserted
positions. The planted cost is the sum of their sizes. The field optimal gives
the minimum insert/delete cost from the independent matching oracle.

The stable occurrence IDs can be reconstructed exactly. Within each base
document the old IDs are 1000 plus the zero-based index. Remove truth_old,
carry all other IDs forward in order, then place 2000 and, if needed, 2001
at truth_new in ascending order. IDs of new occurrences are local to the
particular history. Surviving lines must retain both their value and order.
No ID arrays are passed into the diff algorithms.

| arm | Intervention |
|---|---|
| delete | Drop one uniform old occurrence |
| insert | Insert a new absent value at a uniform gap, only for controls |
| adjacent | Copy a uniform source immediately before or after itself by fair coin |
| flat | Put that new ID uniformly in the same enlarged run |
| edge | Put that new ID at the first or last position of the same enlarged run |
| fresh | Replace one uniform line with an absent value |
| two_fresh | Replace two nonadjacent lines by two distinct absent values, only for controls |
| two | Replace two nonadjacent positions by independently drawn differing values from the alphabet |
| swap | Rewrite an unlike adjacent pair as the opposite ordering with two fresh IDs |
| retype | Remove a line and insert its value with a fresh ID at a final position at least two away |

The possible_edges field counts the union of possible old/new matched index
pairs over all shortest scripts. It is not a count of paths. The unique flag is
one if the optimum determines one pair of changed sets. The forced_old and
forced_new fields list positions changed by every shortest script, even when
a different script was planted. The class field first compares the planted
and shortest costs. When they differ it is longer. Otherwise it is unique
or ambiguous according to the optimum.

### patches.csv

The key adds method to the history key. The order is myers, patience, context.
The tape column has one letter per operation. M copies the current old line
and advances both cursors. D consumes an old line. I emits the new literal at
the current new cursor and advances that cursor. Rust stores the literal inside
the patch and replays before any serialization. For compactness the exported
CSV references new in histories.csv for insertion payloads.

Here old and new mean predicted changed positions. The cost is the number of
D and I operations. Hunks are maximal consecutive blocks drawn from D and I.
No context lines are added or merged across matches. The two tp fields record
the intersection sizes with the corresponding planted sets. The old_exact and
new_exact indicators compare full sets by side. Exact is their conjunction.

### summary.csv

Each row describes one (family, arm, method). The n value is 1,024. Counts and
rates of exact recovery share the same denominator. Conditional expectations
are exact averages over possible edit draws given the sampled old documents,
only for the designated arms. The per-side exact fields include true empty
sets. F1 is 2 times overlap divided by the sum of predicted and true counts
and averaged only where the true side is nonempty. The nonempty fields give
those denominators. Spurious is the fraction of true empty sides for which
any mark was predicted.

Mean cost and mean hunks include empty scripts. The long_count and long_rate
fields concern the algorithm exceeding optimal cost. Mean excess averages
cost minus optimum over all rows in the cell, including zeros. The final three
exact fields are counts of hits by planted-history class. Divide each by its
own class size in strata.csv if a conditional rate is needed.

### paired.csv

Keys are family, arm, first and second. The four mutually exclusive count
columns give first-only hits, second-only hits, both hits and neither hit.
Delta is first minus second, in proportions. Multiply by 100 for percentage
points. For d in {−1,0,+1} per document, low95 and high95 are the mean of d
plus or minus 1.96 times its sample standard deviation divided by sqrt(n).
Conditional_delta is the difference of the corresponding exact conditional
predictions where available. A zero-width interval records no sample variation
and need not imply no variation under other populations or edit mechanisms.

### strata.csv

The columns shortest_unique, shortest_ambiguous and plant_longer partition
the histories within family and arm. The all_unique_optima field also includes
longer plants with a unique optimum. Invisible counts old and new snapshots
that are exactly equal. The remaining columns give mean costs and total true
or forced marks on each side. Always distinguish planted counts from forced
counts, especially when the planted history is more expensive.

## Exploratory data

The two CSVs under data/exploratory use the same history key. Bonus 0 ignores
neighbors and 1 counts equal immediate left and right neighbors. The tie field
is MDI or MID, the preference order among operations that achieve the optimum.
The on/MDI diagnostic reproduces every original Context tape. The summary
gives counts, exact rates and mean hunks. The extra tapes use the same encoding
as registered patches. No new document sets were generated for this check.

## Figures

The first five plates are vector PDFs in the order they appear in the draft.
The sixth is an offline HTML figure. It embeds the complete old and new strings,
the three labels, the common Myers/Patience prediction, the Context prediction,
and the paired intervals for all 6,144 copy pairs. It has no remote requests.
Open it from the extracted folder in a browser with JavaScript enabled.
A square grayscale PNG contains the wordless cover.
