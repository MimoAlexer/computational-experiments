#!/usr/bin/env python3
"""Independent replay of synthetic trace CSVs. Python 3.10+, standard library only.

The default checks every 97th d/h trace starting at 0, all shifted traces
and all exact fixtures. --all checks the full experiment. --trace NAME also
accepts a directory containing just that trace. No Rust code is called.
"""
import argparse
import csv
import sys
from collections import Counter, defaultdict, namedtuple
from itertools import groupby
from operator import itemgetter
from pathlib import Path

TRACE = "trace split seed skew_ms drift_ppm calibration_ms link_ms burst step_ms"
CLOCK = "trace node offset_us drift_ppm in_us out_us step_at_us step_us"
EVENT = ("trace id tx phase node seq local msg true_us raw_us offset_hat_us "
         "corrected_us lamport hlc_us hlc_counter raw_hlc_us raw_hlc_counter v0 v1 v2 v3")
METRIC = ("trace method events causal causal_inv causal_ties messages message_inv "
          "message_ties locals local_inv local_ties concurrent concurrent_ties "
          "concurrent_distinct_time concurrent_inv abs_sum_us p95_us max_us")
Clock = namedtuple("Clock", CLOCK.split()[1:])
Event = namedtuple("Event", EVENT.split()[1:])
METHODS = ("raw", "corrected", "lamport", "hlc", "raw_hlc")
FIXTURES = {"twin", "step", "tie"}
NODES = range(4)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path, columns):
    """Check row widths and access columns by name, independent of file order."""
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, strict=True)
        head = next(reader, [])
        fields = columns.split()
        require(len(set(head)) == len(head) and set(fields) <= set(head),
                f"{path.name}: missing or duplicate columns, got {head}")
        ordered = itemgetter(*(head.index(field) for field in fields))
        for row in reader:
            if len(row) != len(head):
                raise ValueError(f"{path.name} line {reader.line_num}: wrong width")
            yield ordered(row)


def expect_set(actual, expected, label):
    actual, expected = set(actual), set(expected)
    if actual != expected:
        raise ValueError(f"{label}: missing {sorted(expected-actual)[:5]}, "
                         f"unexpected {sorted(actual-expected)[:5]}")


def select(folder, args):
    ids = [r[0] for r in rows(folder / "traces.csv", TRACE)]
    require(len(ids) == len(set(ids)), "duplicate manifest IDs")
    if args.trace is not None:
        require(args.trace in ids, f"missing trace {args.trace!r}")
        selected = {args.trace}
    else:
        complete = {f"{p}{i:05}" for p, n in (("d", 5184), ("h", 2592), ("x", 48))
                    for i in range(n)} | FIXTURES
        expect_set(ids, complete, "manifest")
        selected = {s for s in ids if args.all or s in FIXTURES
                    or s[0] == "x" or int(s[1:]) % 97 == 0}
    return set(ids), selected


def input_tables(folder, manifest, selected):
    clocks, metrics = defaultdict(dict), defaultdict(dict)
    for trace, *fields in rows(folder / "clocks.csv", CLOCK):
        require(trace in manifest, f"clocks: unknown trace {trace}")
        if trace in selected:
            clock = Clock(*map(int, fields))
            require(clock.node not in clocks[trace], f"{trace}: duplicate clock")
            clocks[trace][clock.node] = clock
    for trace, method, *fields in rows(folder / "metrics.csv", METRIC):
        require(trace in manifest, f"metrics: unknown trace {trace}")
        if trace in selected:
            require(method not in metrics[trace], f"{trace}: duplicate metric {method}")
            metrics[trace][method] = fields
    for trace in selected:
        expect_set(clocks[trace], NODES, f"{trace} clocks")
        expect_set(metrics[trace], METHODS, f"{trace} methods")
    return clocks, metrics


def graph(events):
    """Find incoming edges without using local, msg, row order or clock stamps."""
    processes, transactions = defaultdict(list), defaultdict(dict)
    for e in events:
        require(e.node in NODES and e.phase in NODES, f"bad node or phase at {e.id}")
        require(e.phase not in transactions[e.tx], f"duplicate phase in tx {e.tx}")
        transactions[e.tx][e.phase] = e
        processes[e.node].append(e)
    expect_set(transactions, range(len(transactions)), "transaction IDs")
    local, messages = {}, {}
    for node, process in processes.items():
        process.sort(key=lambda e: e.seq)
        for i, e in enumerate(process):
            require(e.seq == i + 1, f"gap or duplicate on node {node} at seq {i+1}")
            if i:
                local[e.id] = process[i-1].id
    for tx, phases in transactions.items():
        expect_set(phases, NODES, f"tx {tx} phases")
        a, b, c, d = (phases[k] for k in NODES)
        require(a.node == d.node and b.node == c.node and a.node != b.node
                and a.seq < d.seq and b.seq < c.seq, f"bad endpoint order in tx {tx}")
        messages[b.id], messages[d.id] = a.id, c.id
    parents = []
    for e in events:
        expected = local.get(e.id, -1), messages.get(e.id, -1)
        require((e.local, e.msg) == expected, f"event {e.id} expected edges {expected}")
        incoming = [p for p in expected if p != -1]
        require(all(events[p].true_us <= e.true_us for p in incoming),
                f"true time goes backward at event {e.id}")
        parents.append(incoming)
    return parents, local, messages


def backward_dfs(parents, sink):
    """Bit j in the result means there is a nonempty path from j to sink."""
    todo, seen = list(parents[sink]), set()
    while todo:
        source = todo.pop()
        if source not in seen:
            seen.add(source)
            todo.extend(parents[source])
    require(sink not in seen, f"cycle through event {sink}")
    return sum(1 << j for j in seen)


def rank_masks(keys):
    """For each event, masks of strictly smaller keys and equal keys (incl. self)."""
    buckets = defaultdict(int)
    for i, key in enumerate(keys):
        buckets[key] |= 1 << i
    less, cumulative = {}, 0
    for key in sorted(buckets):
        less[key] = cumulative
        cumulative |= buckets[key]
    return [less[k] for k in keys], [buckets[k] for k in keys]


def verify_vectors(events, past):
    # Local history is a chain. Count each node's events in the inclusive past.
    nodes = [sum(1 << e.id for e in events if e.node == j) for j in NODES]
    vectors = [e[-4:] for e in events]
    for i, v in enumerate(vectors):
        inclusive = past[i] | (1 << i)
        expected = tuple((inclusive & node).bit_count() for node in nodes)
        require(v == expected, f"event {i} expected vector {expected}, got {v}")

    # Compare *all* directed pairs, including the reverse of every causal pair.
    # Intersect the four componentwise <= sets, then require one strict <.
    le = [(1 << len(events)) - 1] * len(events)
    strict = [0] * len(events)
    for component in zip(*vectors):
        lt, eq = rank_masks(component)
        for i in range(len(events)):
            le[i] &= lt[i] | eq[i]
            strict[i] |= lt[i]
    for i, ancestors in enumerate(past):
        require((le[i] & strict[i]) == ancestors, f"vector precedence mismatch at {i}")


def hybrid(wall, incoming):
    # The largest inherited pair wins unless the wall is strictly ahead.
    if not incoming:
        return wall, 0
    physical, counter = max(incoming)
    return (wall, 0) if wall > physical else (physical, counter + 1)


def replay(events, clocks, parents, past):
    keys = {m: [None] * len(events) for m in METHODS}
    # Every edge strictly increases ancestor count, including equal-time edges.
    for i in sorted(range(len(events)), key=lambda j: past[j].bit_count()):
        e = events[i]
        c = clocks[e.node]
        product = e.true_us * c.drift_ppm
        drift = (abs(product) // 1_000_000) * (-1 if product < 0 else 1)
        raw = e.true_us + c.offset_us + drift
        if e.true_us >= c.step_at_us:
            raw += c.step_us
        require((c.in_us - c.out_us) % 2 == 0, f"fractional midpoint on node {e.node}")
        estimate = c.offset_us + (c.in_us - c.out_us) // 2
        corrected = raw - estimate
        logical = 1 + max((keys["lamport"][p][0] for p in parents[i]), default=0)
        hlc = hybrid(corrected, [keys["hlc"][p] for p in parents[i]])
        raw_hlc = hybrid(raw, [keys["raw_hlc"][p] for p in parents[i]])
        expected = (raw, estimate, corrected, logical, *hlc, *raw_hlc)
        require(expected == e[8:16], f"event {i} expected clocks {expected}, got {e[8:16]}")
        for method, key in zip(METHODS, ((raw,), (corrected,), (logical,), hlc, raw_hlc)):
            keys[method][i] = key
    return keys


def measurements(events, past, local, messages, keys):
    n = len(events)
    causal = sum(mask.bit_count() for mask in past)
    concurrent = n * (n - 1) // 2 - causal
    earlier, _ = rank_masks([e.true_us for e in events])
    # A strictly earlier true-time event cannot be a descendant.
    independent = [earlier[i] & ~past[i] for i in range(n)]
    distinct = sum(mask.bit_count() for mask in independent)
    for method, native in keys.items():
        display = [(key, e.node, e.seq) for key, e in zip(native, events)]
        before, _ = rank_masks(display)
        _, equal = rank_masks(native)
        causal_inv = sum((past[i] & ~before[i]).bit_count() for i in range(n))
        causal_ties = sum((past[i] & equal[i]).bit_count() for i in range(n))
        concurrent_inv = sum((independent[i] & ~before[i]).bit_count() for i in range(n))
        all_ties = sum(mask.bit_count() - 1 for mask in equal) // 2
        if method in {"lamport", "hlc", "raw_hlc"}:
            require(not (causal_inv or causal_ties), f"{method} violates causal order")

        def edge_counts(edges):
            return (len(edges), sum(display[p] > display[j] for j, p in edges.items()),
                    sum(native[p] == native[j] for j, p in edges.items()))

        errors = ("", "", "")
        if method != "lamport":
            absolute = sorted(abs(native[e.id][0] - e.true_us) for e in events)
            errors = sum(absolute), absolute[(95*n + 99)//100 - 1], absolute[-1]
        values = (n, causal, causal_inv, causal_ties, *edge_counts(messages),
                  *edge_counts(local), concurrent, all_ties - causal_ties, distinct,
                  concurrent_inv, *errors)
        yield method, values


def audit_one(trace, rows_for_trace, clocks, recorded, totals):
    events = sorted((Event(*map(int, row[1:])) for row in rows_for_trace),
                    key=lambda e: e.id)
    n = len(events)
    require([e.id for e in events] == list(range(n)), "event IDs have gaps or duplicates")
    require(n == 192 or trace in FIXTURES, f"expected 192 events, got {n}")
    parents, local, messages = graph(events)
    past = [backward_dfs(parents, i) for i in range(n)]
    verify_vectors(events, past)
    keys = replay(events, clocks, parents, past)
    for method, values in measurements(events, past, local, messages, keys):
        for field, expected, got in zip(METRIC.split()[2:], values, recorded[method],
                                        strict=True):
            require(str(expected) == got, f"{method} {field} expected {expected!r}, got {got!r}")
    totals.update(traces=1, events=n, messages=len(messages), local_edges=len(local),
                  pairs=n*(n-1)//2, directed_vector_checks=n*(n-1), metric_rows=len(METHODS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, metavar="OUTPUT_DIR")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--all", action="store_true", help="audit every trace")
    mode.add_argument("--trace", metavar="NAME", help="audit only this trace")
    args = parser.parse_args()
    manifest, selected = select(args.folder, args)
    clocks, metrics = input_tables(args.folder, manifest, selected)
    totals, seen = Counter(), set()
    data = rows(args.folder / "events.csv", EVENT)
    for trace, block in groupby(data, key=itemgetter(0)):
        require(trace in manifest, f"events: unknown trace {trace}")
        if trace not in selected:
            continue
        require(trace not in seen, f"events: noncontiguous group for {trace}")
        seen.add(trace)
        try:
            audit_one(trace, block, clocks[trace], metrics[trace], totals)
        except ValueError as error:
            raise ValueError(f"{trace}: {error}") from error
    expect_set(seen, selected, "event groups")
    print("Independent replay OK", *(f"{k}={v}" for k, v in totals.items()))


if __name__ == "__main__":
    try:
        main()
    except (OSError, csv.Error, ValueError) as error:
        sys.exit(f"Independent replay FAILED: {error}")
