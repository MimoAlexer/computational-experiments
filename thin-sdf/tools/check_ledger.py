#!/usr/bin/env python3
"""Independent full raw count pass for the article, requiring no third-party packages."""
import csv
import gzip
from collections import Counter
from pathlib import Path
import sys


def count(path):
    all_rows=Counter()
    thin=Counter()
    with gzip.open(path,"rt",newline="") as f:
        reader=csv.reader(f)
        col={k:i for i,k in enumerate(next(reader))}
        for row in reader:
            true=bool(row[col["true_t"]])
            strict=bool(row[col["grid_t"]])
            eps=bool(row[col["eps_t"]])
            ordinary=bool(row[col["unit_t"]])
            safe=bool(row[col["divided_t"]])
            guard=bool(row[col["guard_t"]])
            exact=bool(row[col["exact_t"]])
            all_rows["rays"]+=1
            all_rows["ordinary_fn"]+=int(true and not ordinary)
            all_rows["unit_skip"]+=int(row[col["unit_skip"]])
            all_rows["negative"]+=int(row[col["unit_neg"]])
            if true and not (exact and guard):
                raise ValueError("True hit lost by guard or exact")
            if true and not ordinary and strict:
                raise ValueError("Strict reconstructed hit exists on ordinary false negative")
            if true:
                limit=float(row[col["true_t"]])-.25*float(row[col["h"]])
                early=float(row[col["guard_t"]])<limit
                if early != (float(row[col["exact_t"]])<limit):
                    raise ValueError("Guard and exact early event mismatch")
                all_rows["early"]+=int(early)
            if float(row[col["ratio"]])>=1:
                continue
            thin["positives"]+=int(true)
            thin["negatives"]+=int(not true)
            thin["unit_fn"]+=int(true and not ordinary)
            thin["unit_fp"]+=int(not true and ordinary)
            thin["guard_fp"]+=int(not true and guard)
            thin["divided_fn"]+=int(true and not safe)
            thin["miss_no_band"]+=int(true and not ordinary and not eps)
            thin["late"]+=int(true and ordinary and float(row[col["unit_t"]])>float(row[col["true_end"]])+1e-8)
            thin["gain"]+=int(true and not ordinary and safe)
            thin["loss"]+=int(true and ordinary and not safe)
            if true and ordinary!=safe and (strict or not eps):
                raise ValueError("Changed true hit outside tolerance-only band")
    return all_rows,thin


if __name__=="__main__":
    root=Path(sys.argv[1] if len(sys.argv)>1 else "results")
    targets={
        "plate":([691200,87602,0,1609,0],[94552,251048,82450,0,8,82448,82443,3,3,1]),
        "ring":([691200,50940,0,1546,24],[54696,290904,45535,22,8,45528,45521,1078,8,1]),
    }
    for scene,(full,subcell) in targets.items():
        a,b=count(root/(scene+".csv.gz"))
        for values,keys,d in [(full,"rays ordinary_fn unit_skip negative early",a),
                              (subcell,"positives negatives unit_fn unit_fp guard_fp divided_fn miss_no_band late gain loss",b)]:
            goal=dict(zip(keys.split(),values,strict=True))
            if d!=goal:
                raise ValueError(f"{scene}: got {d}, expected {goal}")
        print(scene,"all",dict(a))
        print(scene,"subcell",dict(b))
    print("PASS. Both raw sweeps agree with the article counts and paired changes.")
