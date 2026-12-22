"""Independent, dependency-free oracle for the Rowshift Rust probe interface.

Run python3 tests/oracle.py PATH_TO_EXE to check both probes. The --self-test
option checks the oracle's hand examples and corpus only, without invoking Rust.
An LRU line survives iff fewer than the associativity's worth of *distinct*
competitors in the same set have intervened since its last reference. We count
those competitors from the trace itself. No simulated cache state or production
code is used here. A separate shadow decision counts all intervening lines.
"""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse
import random
import subprocess

# Each expected token names the set-cache result and then the shadow result.
# H = hit, C = first use, X = conflict, K = capacity. h/m = shadow hit/miss.
HAND = (
    (2, 1, (0, 1, 0, 1), "Cm Cm Hh Hh"),          # disjoint sets
    (2, 1, (0, 2, 0, 2), "Cm Cm Xh Xh"),          # alternating conflicts
    (2, 1, (0, 1, 2, 0), "Cm Cm Cm Km"),          # two intervening lines
    (2, 1, (0, 1, 3, 0, 3, 1), "Cm Cm Cm Hm Hh Km"),  # set hit, shadow miss
    (1, 2, (0, 1, 0, 2, 0, 1), "Cm Cm Hh Cm Hh Km"),  # LRU differs from FIFO
    (2, 2, (0, 2, 0, 4, 0, 2), "Cm Cm Hh Cm Hh Xh"),  # same-set LRU
    (4, 1, (1023, 3, 7, 1023), "Cm Cm Cm Xh"),   # high tags still matter
    (2, 1, (0, 1, 0, 3, 0), "Cm Cm Hh Cm Hh"),   # refresh shadow on hit
    (1, 1, (0, 0, 1, 1, 0), "Cm Hh Cm Hh Km"),   # single-line cache
)

# One row, two columns, two lines alternating as A B A B. A 16-word shift
# changes the destination set. Counts are H,C,X,K for reads, then for writes.
HAND_CASES = (
    ((1, 2, 0, 0, 0, "row", 0, 2, 1), "0 1 1 0 0 1 1 0"),
    ((1, 2, 0, 0, 16, "row", 0, 2, 1), "1 1 0 0 1 1 0 0"),
    ((1, 2, 0, 0, 0, "col", 1, 1, 1), "0 1 0 1 0 1 0 1"),
)


def events(lines, sets, ways):
    last = {}
    for pos, line in enumerate(lines):
        prev = last.get(line)
        last[line] = pos
        if prev is None:
            yield "Cm"
            continue
        intervening = set(lines[prev + 1:pos])
        if len(intervening) < ways:  # not enough distinct lines to evict anywhere
            yield "Hh"
            continue
        shadow_hit = len(intervening) < sets * ways
        index = line % sets
        rivals = sum(x % sets == index for x in intervening)
        if rivals < ways:
            yield "Hh" if shadow_hit else "Hm"
        else:
            yield "Xh" if shadow_hit else "Km"


def case_counts(rows, cols, pa, pb, offset, order, tile, sets, ways):
    # Sorting a complete grid by block and coordinate keys avoids sharing the
    # actual loop structure, including clipped tile logic, with the simulator.
    def key(point):
        i, j = point
        block = (i // tile, j // tile) if tile else ()
        return block + ((i, j) if order == "row" else (j, i))

    lines = []
    for i, j in sorted(product(range(rows), range(cols)), key=key):
        lines.append((i * (cols + pa) + j) // 16)
        lines.append(65536 + (offset + j * (rows + pb) + i) // 16)
    counts = Counter((k % 2, event[0])
                     for k, event in enumerate(events(lines, sets, ways)))
    return " ".join(str(counts[op, kind]) for op in (0, 1) for kind in "HCXK")


def exact(got, want, context):
    if got != want:
        raise AssertionError(f"{context}\nexpected {want!r}\nreceived {got!r}")


def traces():
    for sets, ways, lines, want in HAND:
        exact(" ".join(events(lines, sets, ways)), want, ("hand", sets, ways, lines))
        yield (sets, ways, *lines), want
    # Exhaust every word of lengths 1 through 6 over the four listed tags in
    # five geometries. The alphabet includes three even tags for 2-way thrash.
    for sets, ways in ((1, 1), (1, 2), (2, 1), (2, 2), (4, 1)):
        for n in range(1, 7):
            for lines in product((0, 1, 2, 4), repeat=n):
                yield (sets, ways, *lines), " ".join(events(lines, sets, ways))
    rng = random.Random(0x5A17)
    for sets, ways in ((4, 2), (4, 4), (8, 8), (32, 16), (64, 8), (512, 1)):
        for _ in range(16):
            # Alternate a hot set with a more diffuse reference stream.
            hot = rng.randrange(sets)
            tags = min(ways + 2, 1024 // sets)
            lines = [hot + sets * rng.randrange(tags) if rng.randrange(3)
                     else rng.randrange(1024) for _ in range(96)]
            yield (sets, ways, *lines), " ".join(events(lines, sets, ways))


def cases():
    for args, want in HAND_CASES:
        exact(case_counts(*args), want, ("hand matrix", args))
        yield args, want
    shapes = ((1, 1), (1, 17), (18, 1), (2, 3), (3, 2),
              (7, 19), (17, 5), (9, 16), (17, 31), (33, 21))
    layouts = ((0, 0, 0), (1, 0, 1), (0, 1, 15),
               (3, 16, 16), (8, 0, 112), (0, 8, 496))
    grid = product(shapes, layouts, ("row", "col"), (0, 1, 3, 8, 16, 32),
                   ((2, 1), (4, 2), (8, 4)))
    for shape, layout, order, tile, geometry in grid:
        args = (*shape, *layout, order, tile, *geometry)
        yield args, case_counts(*args)
    # Sweep realistic set counts and exercise both footprint and stride effects.
    for ways in (1, 2, 4, 8, 16):
        n = 512 if ways == 8 else 128
        for args in ((n, 96, 0, 0, 0, "row", 0, 512 // ways, ways),
                     (96, 129, 16, 0, 8, "col", 16, 512 // ways, ways)):
            yield args, case_counts(*args)


def check(exe, probe, corpus):
    requests, answers = [], []
    for args, want in corpus:
        requests.append(" ".join(map(str, args)))
        answers.append(want)
    if exe is not None:
        completed = subprocess.run([str(exe), probe], check=True, text=True,
                                   input="\n".join(requests) + "\n",
                                   stdout=subprocess.PIPE)
        got = completed.stdout.splitlines()
        exact(len(got), len(answers), f"{probe} response count")
        for k, (actual, expected) in enumerate(zip(got, answers)):
            exact(actual, expected, f"{probe} input {k + 1}: {requests[k]}")
    print(f"{probe}: {len(answers):,} "
          + ("Rust responses matched" if exe else "oracle expectations generated"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", nargs="?", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test == (args.executable is not None):
        parser.error("supply either an executable or --self-test")
    exe = args.executable.resolve() if args.executable is not None else None
    check(exe, "trace", traces())
    check(exe, "case", cases())
    print(f"{len(HAND)} hand traces and {len(HAND_CASES)} hand matrices verified.")


if __name__ == "__main__":
    main()
