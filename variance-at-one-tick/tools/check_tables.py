#!/usr/bin/env python3
"""Validate the journal's three numeric tables and the off-power-of-two rule.

Read output bits and integer numerators directly. No derived CSV is consulted.
"""
import argparse
import csv
import math
import re
import struct
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as F
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(p):
    with p.open(newline="", encoding="utf8") as f:
        yield from csv.DictReader(f)


def markdown():
    source = (ROOT / "docs/journal.md").read_text(encoding="utf8")
    tables = []
    for text in source.split("\n\n"):
        if not text.startswith("|"):
            continue
        table = [[cell.strip() for cell in s.strip("|").split("|")] for s in text.splitlines()]
        tables.append(table[2:])
    require([len(t) for t in tables] == [4,6,8], "article table structure")
    for image in re.findall(r"\]\(\.\./figures/([^)]*)\)", source):
        require((ROOT / "figures" / image).is_file(), f"missing figure {image}")
    return tables


def check_rounded(text, value):
    printed = Decimal(text)
    if not printed:
        require(value == 0, "a displayed zero is not exact")
    else:
        unit = Decimal(1).scaleb(printed.as_tuple().exponent)
        require(abs(value - F(printed)) <= F(unit) / 2, f"incorrect rounding {text} vs {float(value)}")


def trailing(n, odd):
    # Analytic path for a rare-low reading at the final position.
    # r and t are the last two nonzero binary digits of the length.
    r = n & -n
    rest = n-r
    t = rest & -rest
    if r>1 and not odd:
        return .5/n
    return ((r-1)/2 + r*t/(r+t)) / n


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",nargs="?",type=Path,default=ROOT/"results/data")
    args=p.parse_args()
    cases={r["id"]:r for r in read(args.data/"cases.csv")}
    references={k: F(int(c["stored_num"]),int(c["n"])**2) *
                F(4)**(int(c["scale"])-10) for k,c in cases.items()}
    methods=["raw","two_pass","corrected","welford","shifted","chan","chan_shift"]
    counters=defaultdict(Counter)
    groups=defaultdict(list)
    paths=0
    for r in read(args.data/"estimates.csv"):
        cid=r["id"]
        c=cases[cid]
        m=r["method"]
        truth=references[cid]
        x=struct.unpack(">d",bytes.fromhex(r["bits"]))[0]
        require(math.isfinite(x),f"nonfinite in article data {cid}")
        err=abs(F(x)-truth)
        for name in (m,"total"):
            counts=counters[name]
            counts["rows"]+=1
            counts["negative"]+=x<0
            counts["false"]+=x==0 and truth>0
            counts["true"]+=x==0 and truth==0
            counts["over"]+=truth>0 and 100*err>truth
        if (c["suite"] in ("map","cross") and c["p"] in ("26","38","48","52")
                and r["order"]=="given" and (r["tree"]=="none" or
                (r["tree"]=="balanced" and r["chunk"]=="64"))):
            groups[c["suite"],m,c["p"]].append(err/truth)
        if (c["suite"]=="rare" and r["order"]=="given" and m=="chan" and
                r["chunk"]=="1" and r["tree"]=="balanced"):
            require(x==trailing(int(c["n"]),c["dist"]=="rare1"),f"tail formula {cid}")
            paths+=1
    tab1,tab2,tab3=markdown()
    ncell=0
    for row in tab1:
        for m,text in zip(["raw","two_pass","corrected","welford","chan"],row[1:]):
            group=groups["map",m,row[0]]
            require(len(group)==16,"missing Table 1 seeds")
            check_rounded(text,median(group))
            ncell+=1
    for row,m in zip(tab2,methods[1:]):
        for suite,text in zip(("map","cross"),row[1:]):
            group=groups[suite,m,"52"]
            require(len(group)==16,"missing Table 2 seeds")
            check_rounded(text,median(group))
            ncell+=1
    for row,m in zip(tab3,methods+["total"]):
        for field,text in zip(("rows","negative","false","true","over"),row[1:]):
            require(int(text.replace(",",""))==counters[m][field], f"Table 3 {m} {field}")
            ncell+=1
    require(paths==64 and ncell==72,"missing article cells or path tests")
    print(f"Verified {ncell} table entries from raw bits and exact variance fractions.")
    print(f"Matched {paths} analytical predictions for the final exceptional reading.")


if __name__=="__main__":
    main()
