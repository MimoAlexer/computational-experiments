# Reading the clock-order data

Start with `tables/split.csv`. The primary rows have `split=fresh`. The development and shifted grids have different purposes and are kept separate. Rates are descriptive for deliberately selected stresses. The same random schedule recurs under many clock settings, so pair counts are denominators, not independent trials. All files are UTF-8 CSV with a header and LF line endings. Integer time and absolute-error fields are in microseconds unless a column ends in `_ms`.

## Raw tables

- `data/traces.csv` has one row per trace. Join the other raw files on `trace`. The IDs d00000 through d05183 are development, h00000 through h02591 use new seeds and x00000 through x00047 change the factor levels as well. The three named IDs twin, step and tie are exact examples excluded from every pooled table. The zero factor values in their manifest are placeholders. Use their clock records and PROTOCOL.md.
- `data/clocks.csv` has four node rows per trace. Node 0 is A, 1 is B, 2 is C and 3 is D. The initial offset, rate, inbound and outbound calibration times, inclusive step boundary and signed step amount are explicit. A zero step has no effect. Calibration is independent of application link jitter. The simulated reference never enters the application DAG.
- `data/events.csv` holds all event-level observations with enough information to reconstruct the DAG. The key is (trace, id). The rows for each trace are grouped and topologically indexed from zero. `tx` starts at zero. Phases 0, 1, 2 and 3 are request send, request receive, reply send and reply receive. `seq` starts at one per node. `local` and `msg` are predecessor event IDs, with -1 for absence. Message links cover the two receives. The receive-to-reply relation follows local order, possibly through intervening events.
- `data/metrics.csv` has one row per trace and method. Methods are raw wall time (`raw`), midpoint-corrected wall time (`corrected`), Lamport (`lamport`), corrected-input HLC (`hlc`) and raw-input HLC (`raw_hlc`). Vectors are evaluated as a partial order and do not enter the five-way sort comparison.

The trace factors are the magnitude of the outer initial offset in ms (`skew_ms`), outer drift rate magnitude (`drift_ppm`), signed calibration bias parameter C (`calibration_ms`), application half-asymmetry L (`link_ms`), transactions per cluster B (`burst`) and one signed clock jump (`step_ms`). A negative C reverses node assignments relative to its positive counterpart. B is also the interval in seconds between cluster windows. PROTOCOL.md gives the design and exact controls.

## Times and sort keys

In events.csv, `true_us` is the simulated time. `raw_us` includes offset, rate and step. `offset_hat_us` is the single probe estimate subtracted to obtain `corrected_us`. Raw and corrected walls sort numerically. Lamport sorts by the integer `lamport`. HLC sorts lexicographically by `(hlc_us, hlc_counter)`. The secondary HLC uses `(raw_hlc_us, raw_hlc_counter)`. Append `(node, seq)` to each native key to get a unique display order. Event ID is never a display key.

`v0` through `v3` are the four vector components. Event x precedes y exactly when all its components are at most those of y and some component is smaller. If neither vector precedes the other, the pair is concurrent. The separate reachability check does not use any clock fields.

## Metrics

All counts are within one trace before pooling. Each unordered pair is considered once. For each causal category the corresponding `_inv` suffix counts reversed final display positions and `_ties` counts equal native keys. Tied native keys can become either reversed or preserved. These counts can overlap.

| Field | Denominator or meaning |
| --- | --- |
| events | Number of events |
| messages | Direct request and reply transmissions |
| locals | Direct process-successor edges |
| causal | All reachable pairs, including direct and transitive edges |
| concurrent | Unordered pairs with no path either way |
| concurrent_ties | Equal native keys among all concurrent pairs |
| concurrent_distinct_time | Concurrent pairs after excluding equal true times |
| concurrent_inv | Disagreements with true chronology among the preceding distinct-time pairs |
| abs_sum_us | Sum of absolute errors, using only a physical field for HLC |
| p95_us, max_us | Per-trace nearest-rank 95th percentile and maximum absolute error |

Lamport has empty physical-error fields. Every total ordering gives even a concurrent pair a direction. The disagreement count concerns chronology and cannot be read as a causal violation. The partition identity is causal + concurrent = events × (events - 1) / 2, applied within each trace.

## Derived tables

- `split.csv` pools numerators and denominators by split and method. `mae_ms` divides pooled summed error by event count and 1,000. `p95_ms` is the pooled nearest-rank value computed from individual events, never an average of trace percentiles. `max_ms` is the largest individual error. The last three columns decompose strict physical inversions and the two outcomes of native message ties for raw and corrected time.
- `seed.csv` reports the same pooled rates per seed. `cells.csv` groups by all six factors within a split. `marginals.csv` changes one factor at a time while pooling the rest of the grid. These views overlap. `*_inv_pct` is the count divided by its own denominator in percent. `concurrent_inv_pct` uses concurrent_distinct_time. `concurrent_share_pct` divides concurrent by the sum of concurrent and causal. `native_concurrent_tie_pct` uses all concurrent pairs.
- `controls.csv` contains overlapping restricted subsets. Fixed offsets only sets D=C=J=0, including S=0. Nonzero fixed only adds S>0. Perfect wall sets S=D=J=0. Bad calibration means |C|=8, and symmetric means C=0. The drift-only controls set S=C=J=0, D=500. Step-only controls set S=C=D=0. Suffixes L0 and L8 fix link asymmetry. The any_S contrast holds D=J=0 and |C|=8.
- `paired.csv` counts trace-level improvements, equalities and deteriorations, both overall and by step. Compare HLC display MAE against its own input wall, correction against raw message inversion counts, and corrected HLC against Lamport concurrent chronological disagreements.
- `transitions.csv` follows the same message edge before and after correction. Fixed means reversed only under raw, introduced means reversed only under correction. These are exploratory paired counts.
- `mechanism.csv` is an exploratory check on the perfect-wall, asymmetric calibration subset. Pool opposite calibration signs separately for each seed and burst. At L=0 the count of reversed messages should be exactly twice the count at L=8. The check applies to these chosen delays only.

## A quick audit

The 7,824 sweep traces contain 1,502,208 events and 143,460,864 unordered within-trace pairs. The three small examples add 16 events and 40 pairs. The fresh holdout includes 497,664 events, 248,832 messages, 487,296 local edges, 44,100,126 causal pairs and 3,426,786 concurrent pairs. No concurrent pair in this split shares a true timestamp. Development has 162 equal-time concurrent pairs.

For a minimal inspection, filter events.csv to `trace=twin`, sort by the chosen key and follow the `msg` and `local` columns. The request between events 0 and 2 appears backward after correction. Events 1 and 2 have incomparable vectors. The supplied replay source reconstructs all 12 CSVs, with SHA-256 digests in results.sha256.
