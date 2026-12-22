"""Offline experiment runner. Only the Python standard library and a C++17 compiler."""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
KERNEL = ROOT / "build" / "mender"
FLAGS = ["-O3", "-std=c++17", "-ffp-contract=off", "-Wall", "-Wextra", "-pedantic"]
FIELDS = ("n", "horizon", "budget", "neighbours", "lag", "length", "halfwidth",
          "radius", "band", "bias", "shift", "switch_after")
POLICIES = ("bare", "random", "strata", "hedge", "focus", "focus_strata")
HEADER = ("case", "seed", "policy", "first", "damaged", "spent", "spent_half",
          "erased", "nominal", "overlap")
SOURCES = [ROOT / "mender" / s for s in ("kernel.cpp", "model.hpp", "runner.py")]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def atomic(path, data):
    """Replace only complete project outputs, even if interrupted."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
    os.replace(f.name, path)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def parse(path):
    cfg = json.loads(Path(path).read_text(encoding="utf8"))
    check(set(cfg) == {"seed", "pairs", "base", "cases"}, "invalid config keys")
    check(type(cfg["seed"]) is int and 0 <= cfg["seed"] <= 2**62, "bad seed")
    check(type(cfg["pairs"]) is int and 1 <= cfg["pairs"] <= 1_000_000, "bad pairs")
    check(set(cfg["base"]) == set(FIELDS), "check base parameters")
    check(isinstance(cfg["cases"], dict) and cfg["cases"], "empty cases")
    cases = {}
    for name, overrides in cfg["cases"].items():
        check(re.fullmatch(r"[a-z0-9][a-z0-9_-]{0,49}", name), "bad case name")
        p = {**cfg["base"], **overrides}
        check(set(p) == set(FIELDS), f"{name} contains an unknown option")
        check(all(type(v) in (int, float) and math.isfinite(v) for v in p.values()),
              f"{name} requires finite numeric inputs")
        for k in (*FIELDS[:5], "switch_after"):
            check(type(p[k]) is int, f"{k} must be an integer")
        check(8 <= p["n"] <= 512 and 2 <= p["horizon"] <= 2000, "bad grid or horizon")
        check(0 <= p["budget"] <= 5000 and p["neighbours"] in (4, 8), "bad budget or adjacency")
        check(p["lag"] in (0, 1) and 0 <= p["switch_after"] < p["horizon"], "bad timing")
        check(0 < p["length"] and 0 < p["halfwidth"] and
              p["length"] + 2*p["halfwidth"] < 1, "bad scratch size")
        check(0 <= p["radius"] < .5 and 0 < p["band"] < 2, "bad patch or band")
        check(0 <= p["bias"] <= 1 and 0 <= p["shift"] <= 1, "bad exposure")
        cases[name] = p
    return cfg, cases


def compile_kernel():
    compiler = os.environ.get("CXX", "c++")
    KERNEL.parent.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=KERNEL.parent) as d:
        temp = Path(d) / "mender"
        subprocess.run([compiler, *FLAGS, str(SOURCES[0]), "-o", str(temp)], check=True)
        os.replace(temp, KERNEL)
    return subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]


def kernel_input(name, seed, count, p):
    return " ".join(map(str, [name, seed, count, *(p[k] for k in FIELDS)])) + "\n"


def checked_chunk(data, name, seed, count, p):
    """Refuse to merge truncated, out-of-order or physically impossible ledgers."""
    rows = csv.reader(io.StringIO(data.decode("ascii")))
    for s in range(seed, seed+count):
        for pol in POLICIES:
            row = next(rows, ())
            check(len(row) == len(HEADER) and row[:3] == [name, str(s), pol],
                  "invalid kernel row order")
            t, area, used, mid, cleared, disk, overlap = map(int, row[3:])
            if pol == "bare":
                first, bare_area = t, area
                check(used == mid == cleared == disk == overlap == 0, "bare active")
            check(1 <= first <= t <= p["horizon"] + 1 and
                  0 <= area <= bare_area <= 2*p["n"]**2, "grid invariant failed")
            check(0 <= mid <= used <= p["budget"] and 0 <= cleared <= disk-overlap
                  and overlap >= 0, "budget invariant failed")
    check(next(rows, None) is None, "unexpected kernel data")


def run(args):
    cfg, cases = parse(args.config)
    out = args.out
    provenance = {
        "config": cfg, "compiler": compile_kernel(), "flags": FLAGS,
        "source_sha256": {p.name: sha(p.read_bytes()) for p in SOURCES},
        "policies": list(POLICIES), "case_order": list(cases), "batch_size": args.batch,
    }
    identity = json.dumps(provenance, indent=2, sort_keys=True).encode() + b"\n"
    meta = out / "plan.json"
    if meta.exists():
        check(meta.read_bytes() == identity,
              "different inputs, compiler, batch or code. Use a fresh output path")
    else:
        check(not out.exists() or not any(out.iterdir()), "nonempty output without a plan")
        atomic(meta, identity)
    chunks = out / ".parts"
    ledger = out / "trials.csv"
    receipt = out / "receipt.json"
    if receipt.exists() and ledger.exists():
        manifest = json.loads(receipt.read_text())
        if manifest["sha256"] == sha(ledger.read_bytes()) and manifest["plan_sha256"] == sha(identity):
            print(f"Verified complete experiment in {out}")
            return
    ordered = []
    for name, p in cases.items():
        for j in range(0, cfg["pairs"], args.batch):
            start = cfg["seed"] + j
            count = min(args.batch, cfg["pairs"]-j)
            path = chunks / f"{name}.{start}.csv"
            digest = path.with_suffix(".sha256")
            if path.is_file() and digest.is_file() and sha(path.read_bytes()) == digest.read_text():
                data = path.read_bytes()
            else:
                request = kernel_input(name, start, count, p)
                data = subprocess.check_output([KERNEL], input=request.encode())
                checked_chunk(data, name, start, count, p)
                atomic(path, data)
                atomic(digest, sha(data).encode())
            ordered.append(path)
        print(f"{name:24} {cfg['pairs']} matched seeds complete", flush=True)
    data = (",".join(HEADER)+"\n").encode() + b"".join(p.read_bytes() for p in ordered)
    atomic(ledger, data)
    manifest = dict(sha256=sha(data), plan_sha256=sha(identity),
                    rows=cfg["pairs"]*len(cases)*len(POLICIES))
    atomic(receipt, json.dumps(manifest, indent=2).encode()+b"\n")
    print(f"Wrote {manifest['rows']:,} rows, SHA-256 {manifest['sha256']}")


def trace(args):
    _, cases = parse(args.config)
    check(args.case in cases, "case absent from configuration")
    check(0 <= args.seed <= 2**62, "seed out of range")
    compile_kernel()
    print(json.dumps({"type": "params", "case": args.case, "seed": args.seed,
                      **cases[args.case]}), flush=True)
    subprocess.run([KERNEL, "--trace"], input=kernel_input(
        args.case, args.seed, 1, cases[args.case]), text=True, check=True)


def main():
    parser = argparse.ArgumentParser(prog="python3 -m mender",
                                     description="Finite-reservoir scratch benchmark")
    sub = parser.add_subparsers(required=True)
    action = sub.add_parser("run", help="compile, simulate and checkpoint a configuration")
    action.add_argument("--config", type=Path, default=ROOT / "configs" / "smoke.json")
    action.add_argument("--out", type=Path, default=ROOT / "runs" / "smoke")
    action.add_argument("--batch", type=int, default=128, help="seeds per checkpoint")
    action.set_defaults(func=run)
    action = sub.add_parser("trace", help="write a replayable JSONL trace to stdout")
    action.add_argument("--config", type=Path, default=ROOT / "configs" / "main.json")
    action.add_argument("--case", default="edge")
    action.add_argument("--seed", type=int, default=100001)
    action.set_defaults(func=trace)
    args = parser.parse_args()
    try:
        check(1 <= getattr(args, "batch", 1) <= 10000, "batch must be 1 to 10000")
        args.func(args)
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as e:
        parser.error(str(e))

