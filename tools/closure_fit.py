#!/usr/bin/env python3
"""Least-squares fit of laminar closure functions H*(H) and Re_theta Cf/2 (H) to the
binned black-box data from xfoil_closure_fit.py.

    python3 tools/closure_fit.py closure_data.csv

Forms (C1-continuous at the break point):
    H*      = a + b (h0 - H)^2 / H + c (h0 - H)^3 / H     (H < h0)
            = a + d (H - h0)^2 / H                          (H >= h0)
    ReCf/2  = e (h1 - H)^3 / (H + 1) + f                   (H < h1)
            = f + g (1 - 1 / (H - h1 + 1))^2                (H >= h1)
"""

import csv
import statistics
import sys

import numpy as np
from scipy.optimize import least_squares


def hs_form(p, h):
    a, b, c, d, h0 = p
    return np.where(h < h0, a + b * (h0 - h) ** 2 / h + c * (h0 - h) ** 3 / h, a + d * (h - h0) ** 2 / h)


def cf_form(p, h):
    e, f, g, h1 = p
    x = np.maximum(h - h1, 0.0)
    return np.where(h < h1, e * (h1 - h) ** 3 / (h + 1.0) + f, f + g * (1.0 - 1.0 / (x + 1.0)) ** 2)


def binned(rows, key):
    hs = np.array([float(r["H"]) for r in rows])
    vs = np.array([float(r[key]) for r in rows])
    edges = np.concatenate([np.arange(2.2, 3.6, 0.05), np.arange(3.6, 8.0, 0.2)])
    out = []
    for lo, hi in zip(edges, edges[1:]):
        m = (hs >= lo) & (hs < hi)
        if m.sum() >= 4:
            out.append((statistics.median(hs[m]), statistics.median(vs[m]), m.sum()))
    return np.array(out)


def main() -> None:
    rows = list(csv.DictReader(open(sys.argv[1])))
    bh = binned(rows, "Hs")
    bc = binned(rows, "ReCf2")
    w_h = np.sqrt(bh[:, 2])
    w_c = np.sqrt(bc[:, 2])
    ph = least_squares(lambda p: (hs_form(p, bh[:, 0]) - bh[:, 1]) * w_h, [1.528, 0.07, 0.0, 0.03, 4.3]).x
    pc = least_squares(lambda p: (cf_form(p, bc[:, 0]) - bc[:, 1]) * w_c, [0.07, -0.07, 0.03, 5.5]).x
    print("H*  a b c d h0 =", ", ".join(f"{v:.5f}" for v in ph))
    print("Cf  e f g h1   =", ", ".join(f"{v:.5f}" for v in pc))
    print("   H   |  H* data  fit   | ReCf/2 data  fit")
    for (h, v, _), (h2, v2, _) in zip(bh, bc):
        print(f" {h:5.2f} | {v:.4f} {hs_form(ph, h):.4f} | {v2:7.4f} {cf_form(pc, h2):7.4f}")


if __name__ == "__main__":
    main()
