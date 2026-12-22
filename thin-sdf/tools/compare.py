#!/usr/bin/env python3
"""Compare a fresh replay with the shipped results. Python standard library."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path


def raw_hash(path):
    opener=gzip.open if path.suffix==".gz" else open
    with opener(path,"rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def timed(path):
    with path.open() as source:
        rows=list(csv.DictReader(source))
    if len(rows)!=192:
        raise ValueError(f"{path}: incomplete timing")
    for row in rows:
        if int(row.pop("elapsed_ns"))<=0:
            raise ValueError(f"{path}: invalid duration")
    return rows


def main(reference,replay):
    paths=["plate.csv.gz","ring.csv.gz","map-plate.csv.gz","map-ring.csv.gz",
           "witness.csv","offsets.csv","slab.csv"]
    if (replay/"sensitivity.csv").is_file():
        paths.append("sensitivity.csv")
    if reference.resolve()==replay.resolve():
        raise ValueError("Use two different directories")
    for name in paths:
        h=raw_hash(reference/name)
        if h!=raw_hash(replay/name):
            raise ValueError(f"{name}: uncompressed CSV differs. Check compiler, target and math library.")
        print(f"{name}  {h}")
    for scene in ("plate","ring"):
        name=f"time-{scene}.csv"
        if timed(reference/name)!=timed(replay/name):
            raise ValueError(f"{name}: work counters or order changed")
    print("PASS. Deterministic files agree byte for byte. Timed ray, hit and call counts agree.")
    print("Wall-clock durations, environment logs and checkpoint timestamps are excluded.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference",nargs="?",type=Path,default=Path("results"))
    p.add_argument("replay",nargs="?",type=Path,default=Path("replay"))
    a=p.parse_args()
    main(a.reference,a.replay)
