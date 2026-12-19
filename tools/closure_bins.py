#!/usr/bin/env python3
"""Median closure quantities per H bin from xfoil_closure_fit.py output, next to the
Drela-Giles closure used by rustfoil.

    python3 tools/closure_bins.py closure_data.csv
"""

import csv
import statistics
import sys

from falkner_skan import rustfoil_closure


def main() -> None:
    rows = list(csv.DictReader(open(sys.argv[1])))
    edges = [2.2 + 0.1 * k for k in range(14)] + [3.6 + 0.25 * k for k in range(18)]
    print("   H   |   n  | H* xf   rf   | ReCf/2 xf   rf   | Re2CD/H* xf  rf  (median, IQR)")
    for lo, hi in zip(edges, edges[1:]):
        sel = [r for r in rows if lo <= float(r["H"]) < hi]
        if len(sel) < 5:
            continue
        hm = statistics.median(float(r["H"]) for r in sel)
        hs = statistics.median(float(r["Hs"]) for r in sel)
        cf = statistics.median(float(r["ReCf2"]) for r in sel)
        d2v = sorted(float(r["Re2CDHs"]) for r in sel)
        d2 = statistics.median(d2v)
        iqr = d2v[3 * len(d2v) // 4] - d2v[len(d2v) // 4]
        hs_r, cf_r, d2_r = rustfoil_closure(hm)
        print(
            f" {hm:5.2f} | {len(sel):4d} | {hs:.4f} {hs_r:.4f} | {cf:7.4f} {cf_r:7.4f} |"
            f" {d2:.4f} {d2_r:.4f} ({iqr:.4f})"
        )


if __name__ == "__main__":
    main()
