#!/usr/bin/env python3
"""Fit of the separated branches (large H) of the laminar closure to black-box XFOIL data
(xfoil_closure_fit.py, with and without --bubbles), keeping the attached branches and
break points of closure_fit.py:

    H*      = a + d x^3 / ((x + c) H),          x = H - h0  (H >= h0)
    ReCf/2  = f + g (1 - 1 / (y / k + 1))^2,    y = H - h1  (H >= h1)

    python3 tools/closure_fit_separated.py closure_data.csv bubble_data.csv
"""

import csv
import sys

import numpy as np
from scipy.optimize import least_squares

# Attached branches (src/bl_equations.rs, laminar_closure)
A, H0 = 1.52809, 3.97162
F, H1 = -0.03493, 5.49715


def main() -> None:
    rows = [r for path in sys.argv[1:] for r in csv.DictReader(open(path))]
    h = np.array([float(r["H"]) for r in rows])
    hs = np.array([float(r["Hs"]) for r in rows])
    cf = np.array([float(r["ReCf2"]) for r in rows])

    sel = h > H0
    x = h[sel] - H0

    def hs_res(p):
        d, c = p
        return A + d * x**3 / ((x + c) * h[sel]) - hs[sel]

    ph = least_squares(hs_res, [0.015, 1.4]).x
    print(f"H*: d = {ph[0]:.5f}, c = {ph[1]:.4f}, rms {np.sqrt(np.mean(hs_res(ph) ** 2)):.2e},"
          f" {sel.sum()} points, H max {h.max():.2f}")

    sel = h > H1
    y = h[sel] - H1

    def cf_res(p):
        g, k = p
        return F + g * (1.0 - 1.0 / (y / k + 1.0)) ** 2 - cf[sel]

    pc = least_squares(cf_res, [0.006, 1.0]).x
    print(f"Cf: g = {pc[0]:.5f}, k = {pc[1]:.4f}, rms {np.sqrt(np.mean(cf_res(pc) ** 2)):.2e},"
          f" {sel.sum()} points")


if __name__ == "__main__":
    main()
