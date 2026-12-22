#!/usr/bin/env python3
"""Independent exact check of the tiny-grid laws. Only the stdlib is needed.

Usage: python3 audit_exact.py path/to/exact.csv
The Rust output is used only as the last comparison target. No RNG, fitted
parameters, Rust library, Monte Carlo frequencies or floating point are used.
"""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import factorial

GRIDS = ((2, 2), (3, 2), (3, 3))
METHODS = ("dfs_random", "dfs_nw", "kruskal", "wilson_random", "wilson_nw")
ONE = Fraction(1)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def grid(w, h):
    vertices = range(w * h)
    # Sorting (low, high) gives the east edge before the south edge.
    edges = [(u, v) for u in vertices for v in vertices if u < v
             and abs(u % w - v % w) + abs(u // w - v // w) == 1]
    adj = [[] for _ in vertices]
    bits = {}
    for i, (u, v) in enumerate(edges):
        adj[u].append(v)
        adj[v].append(u)
        bits[u, v] = bits[v, u] = 1 << i
    return adj, edges, bits


def enumerate_trees(adj, bits):
    """Every rooted tree has exactly one assignment of parents towards 0."""
    trees = {}
    for rest in product(*adj[1:]):
        parent = (0,) + rest
        reached = {0}
        for v in range(1, len(adj)):
            chain = set()
            while v not in reached and v not in chain:
                chain.add(v)
                v = parent[v]
            if v in chain:
                break
            reached.update(chain)
        else:
            mask = sum(bits[v, parent[v]] for v in range(1, len(adj)))
            require(mask not in trees, f"duplicate rooted assignment {mask}")
            tree = [[] for _ in adj]
            for v in range(1, len(adj)):
                tree[v].append(parent[v])
                tree[parent[v]].append(v)
            trees[mask] = tree
    return trees


def routes(tree, root):
    """Each tuple starts at its own vertex and ends at the chosen root."""
    path = [None] * len(tree)
    path[root] = (root,)
    stack = [root]
    while stack:
        v = stack.pop()
        for u in tree[v]:
            if path[u] is None:
                path[u] = (u,) + path[v]
                stack.append(u)
    return path


def dfs_probability(adj, edges, path):
    """Random local permutations induce uniform choices among unseen neighbors.

    In undirected DFS, every edge joins an ancestor and descendant. For the
    prescribed tree, an ancestor must encounter its own child before any
    deeper neighbor in that child's subtree. The constraints suffice since
    there are no cross edges between sibling subtrees. Count all permitted
    neighbor orders independently at each vertex.
    """
    before = [[] for _ in adj]
    for u, v in edges:
        if v in path[u]:
            u, v = v, u
        if u not in path[v]:
            return Fraction(0)
        child = path[v][path[v].index(u) - 1]
        if child != v:
            before[u].append((child, v))
    p = ONE
    for neighbors, constraints in zip(adj, before):
        if constraints:
            good = sum(all(order.index(a) < order.index(b)
                           for a, b in constraints)
                       for order in permutations(neighbors))
            p *= Fraction(good, factorial(len(neighbors)))
    return p


def kruskal_probability(mask, edges, bits, path):
    """Count total edge orders producing one tree, including rejected edges.

    Every non-tree edge must follow every tree edge on its unique path.
    This is necessary because its endpoints must already be connected at
    rejection, and sufficient by induction along the order.
    """
    to_root = [sum(bits[a, b] for a, b in zip(p, p[1:])) for p in path]
    must_precede = [0 if bits[a, b] & mask else to_root[a] ^ to_root[b]
                    for a, b in edges]
    full = (1 << len(edges)) - 1

    @lru_cache(maxsize=None)
    def count(remaining):
        if not remaining:
            return 1
        total = 0
        candidates = remaining
        while candidates:
            bit = candidates & -candidates
            candidates ^= bit
            if not (must_precede[bit.bit_length() - 1] & remaining):
                total += count(remaining ^ bit)
        return total

    ways = count(full)
    count.cache_clear()
    return Fraction(ways, factorial(len(edges)))


def make_wilson_oracle(adj):
    """Recover each prescribed loop-erased path using ordinary hitting odds."""

    @lru_cache(maxsize=None)
    def hitting(a, b):
        # h[v] is the chance of reaching the existing tree a before the
        # forbidden prefix b. Solve deg(v) h[v] = sum of neighbor h values,
        # with h=1 on a and h=0 on b. The reduced system is positive definite.
        free = [i for i in range(len(adj)) if i not in a and i not in b]
        rows = [[Fraction((len(adj[v]) if u == v else 0) - (u in adj[v]))
                 for u in free] + [Fraction(sum(x in a for x in adj[v]))]
                for v in free]
        for k in range(len(free)):
            pivot = rows[k][k]
            rows[k] = [entry / pivot for entry in rows[k]]
            for i, row in enumerate(rows):
                if i != k and row[k]:
                    rows[i] = [x - row[k] * y for x, y in zip(row, rows[k])]
        h = [Fraction(int(i in a)) for i in range(len(adj))]
        for v, row in zip(free, rows):
            h[v] = row[-1]
        return tuple(h)

    def probability(path, root):
        # Launch in reverse index order. The target tree specifies exactly
        # one accepted trajectory at each launch. At v, sum over arbitrary
        # excursions returning to v before the final departure. These give
        # the same factor for every exit. The final step v -> u is therefore
        # proportional to the chance from u of reaching the tree before
        # touching any prefix vertex, including v. This normalizes locally.
        a = frozenset([root])
        p = ONE
        for v in reversed(range(len(adj))):
            b = frozenset()
            while v not in a:
                b = b.union([v])
                h = hitting(a, b)
                u = path[v][1]
                p *= h[u] / sum(h[x] for x in adj[v])
                v = u
            a = a.union(b)
        return p

    return probability


def check_grid(w, h, observed):
    adj, edges, bits = grid(w, h)
    trees = enumerate_trees(adj, bits)
    n = len(adj)
    wilson_probability = make_wilson_oracle(adj)
    for method in METHODS:
        table = observed[w, h, method]
        require(table.keys() == trees.keys(),
                f"{w}x{h} {method} missing or unexpected masks: "
                f"{sorted(table.keys() ^ trees.keys())[:10]}")
        require(sum(table.values()) == 1, f"{w}x{h} {method} mass != 1")
    dfs_mass = [Fraction(0)] * n
    for mask, tree in sorted(trees.items()):
        dfs, wilson = [], []
        for root in range(n):
            path = routes(tree, root)
            dfs.append(dfs_probability(adj, edges, path))
            dfs_mass[root] += dfs[-1]
            wilson.append(wilson_probability(path, root))
            require(wilson[-1] == Fraction(1, len(trees)),
                    f"Wilson error on {w}x{h} mask {mask}, root {root}")
            if root == 0:
                kruskal = kruskal_probability(mask, edges, bits, path)
        expected = {
            "dfs_random": sum(dfs) / n, "dfs_nw": dfs[0], "kruskal": kruskal,
            "wilson_random": sum(wilson) / n, "wilson_nw": wilson[0],
        }
        for method, p in expected.items():
            got = observed[w, h, method][mask]
            require(got == p, f"{w}x{h} {method} mask {mask}: "
                    f"CSV has {got}, independent calculation gives {p}")
    require(all(p == 1 for p in dfs_mass), f"DFS root masses: {dfs_mass}")
    print(f"{w}x{h}: {len(trees)} trees, {n} DFS and Wilson roots, "
          f"{len(METHODS) * len(trees)} rational probabilities match")
    return len(trees)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", help="exact tree probabilities from Rust")
    args = parser.parse_args()
    observed = defaultdict(dict)
    with open(args.csv, encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        require({"w", "h", "method", "mask", "num", "den"}
                <= set(reader.fieldnames or []), "missing CSV columns")
        for row in reader:
            key = (int(row["w"]), int(row["h"]), row["method"])
            mask, num, den = (int(row[k]) for k in ("mask", "num", "den"))
            require(0 <= num <= den and den > 0, f"invalid mass: {row}")
            require(mask not in observed[key], f"duplicate: {key} mask {mask}")
            observed[key][mask] = Fraction(num, den)
    expected = {(w, h, m) for w, h in GRIDS for m in METHODS}
    require(set(observed) == expected,
            f"unexpected/missing conditions: {set(observed) ^ expected}")
    count = sum(check_grid(w, h, observed) for w, h in GRIDS)
    print(f"PASS: {count} labeled trees, {count * len(METHODS)} exact checks")


if __name__ == "__main__":
    main()
