#!/usr/bin/env python3
"""Follow-up diagnostic. Trace the Welford mean against exact prefix means."""
import argparse
import csv
import math
from pathlib import Path

from independent_check import Case, bits, inputs, require
from analyze import read_csv, writer


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    answers = {(r["id"],r["order"]):r["bits"] for r in read_csv(args.data / "estimates.csv")
               if r["method"]=="welford"}
    args.out.mkdir(exist_ok=False, parents=True)
    count = locked = 0
    with writer(args.out / "mean_updates.csv",
                "id suite seed p order last_change updates_after_first blocked_nonzero final_mean_error_in_scale_units frozen_center_ratio") as record, \
         writer(args.out / "trace.csv",
                "id suite seed p order i x_centered exact_prefix_mean running_mean shifted_mean") as trace:
        for r in read_csv(args.data / "cases.csv"):
            if r["suite"] not in ("map", "cross") or int(r["p"]) not in [38,42,43,44,45,46,48,50,52]:
                continue
            c = Case(int(r["id"]),r["suite"],r["dist"],int(r["seed"]),int(r["n"]),int(r["p"]),
                     int(r["scale"]),int(r["base_q"]))
            for order in ("given", "ascending"):
                x = inputs(c, order)
                h = math.ldexp(1,c.scale-10)
                b = c.anchor * h
                m = m2 = shifted = 0.0
                changes = blocked = total = squares = 0
                last_change = 1
                follow = c.seed == 10001 and c.p == 48
                for i, v in enumerate(x,1):
                    t = int((v-b)/h)
                    total += t
                    squares += (t-int((x[0]-b)/h))**2
                    d = v-m
                    new = m+d/i
                    if i>1 and new != m:
                        last_change = i
                        changes += 1
                    if d and new == m:
                        blocked += 1
                    m = new
                    m2 += d*(v-m)
                    shifted += ((v-x[0])-shifted)/i
                    if follow:
                        trace([c.id,c.suite,c.seed,c.p,order,i,v-b,total*h/i,m-b,(x[0]-b)+shifted])
                require(bits(m2/c.n)==answers[r["id"],order], "Welford trace mismatch")
                ratio = None
                if not changes:
                    # Squared distances to x[0] are exactly summable on this lattice.
                    require(m2 == squares*h*h, "fixed-center mechanism mismatch")
                    ratio = c.n*squares/int(r["stored_num"])
                    locked += 1
                err = ((m-b)/h - total/c.n)/1024
                record([c.id,c.suite,c.seed,c.p,order,last_change,changes,blocked,err,ratio])
                count += 1
    print(f"Traced {count} Welford runs, {locked} with no mean updates after initialization.")


if __name__=="__main__":
    main()
