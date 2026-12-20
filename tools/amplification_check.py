#!/usr/bin/env python3
"""Envelope amplification integrated along the states of an XFOIL boundary-layer dump.

Integrates dn/ds of the rustfoil correlation (and variants of the factor (m+1)/2 l(H)) along
XFOIL's laminar upper (or lower) surface and prints where n reaches n_crit, for comparison
with XFOIL's transition location.

    python3 tools/amplification_check.py dump --re 1e6 [--lower] [--ncrit 9]
"""

import argparse
import math


def af_poly(h):
    hmi = 1.0 / (h - 1.0)
    return -0.05 + 2.7 * hmi - 5.5 * hmi**2 + 3.0 * hmi**3


def af_published(h):
    # Drela & Giles (1987): (m + 1)/2 l with l = (6.54 H - 14.07)/H^2,
    # m = (0.058 (H - 4)^2/(H - 1) - 0.068)/l
    l = (6.54 * h - 14.07) / h**2
    return 0.5 * (l + 0.058 * (h - 4.0) ** 2 / (h - 1.0) - 0.068)


def af_poly_exp(h):
    hmi = 1.0 / (h - 1.0)
    return af_poly(h) + 0.1 * math.exp(-20.0 * hmi)


def rate(h, theta, rt, af):
    hc = min(max(h, 1.05), 20.0)
    hm = min(hc, 4.0)
    log_crit = 2.492 * (1.0 / (hm - 1.0)) ** 0.43 + 0.7 * (math.tanh(14.0 / (hm - 1.0) - 9.24) + 1.0)
    onset = 0.5 * (1.0 + math.tanh((math.log10(max(rt, 1.0)) - log_crit) / 0.04))
    dn_drt = 0.01 * math.sqrt((2.4 * hc - 3.7 + 2.5 * math.tanh(1.5 * hc - 4.65)) ** 2 + 0.25)
    return max(onset * dn_drt * af(hc) / max(theta, 1e-9), 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("--re", type=float, default=1e6)
    ap.add_argument("--ncrit", type=float, default=9.0)
    ap.add_argument("--lower", action="store_true")
    ap.add_argument("--trace", type=float, default=0.0, help="print n up to this x/c")
    args = ap.parse_args()
    rows = []
    for line in open(args.dump):
        if line.startswith("#"):
            continue
        v = [float(t) for t in line.split()]
        if len(v) >= 9:
            rows.append(v)
    foil = []
    for r in rows:
        if foil and r[0] <= foil[-1][0] + 1e-9:
            break
        foil.append(r)
    # Stagnation point: sign change of Ue
    st = next(i for i in range(1, len(foil)) if foil[i][3] * foil[i - 1][3] <= 0.0)
    side = foil[st:] if args.lower else foil[:st][::-1]
    for name, af in (("poly", af_poly), ("published", af_published), ("poly+exp", af_poly_exp)):
        n = 0.0
        prev = None
        x_tr = None
        for r in side:
            th, h, ue = r[5], r[7], abs(r[3])
            g = rate(h, th, args.re * ue * th, af)
            if prev is not None:
                n_new = n + 0.5 * (g + prev[1]) * abs(r[0] - prev[0])
                if n_new >= args.ncrit:
                    f = (args.ncrit - n) / (n_new - n)
                    x_tr = prev[2] + f * (r[1] - prev[2])
                    break
                n = n_new
            if args.trace and name == "poly" and r[1] <= args.trace:
                print(f"  x {r[1]:.4f} H {r[7]:6.3f} Re_theta {args.re * abs(r[3]) * r[5]:7.1f}"
                      f" rate {g:8.2f} n {n:6.3f}")
            prev = (r[0], g, r[1])
        print(f"{name:10s} x_tr {x_tr}")


if __name__ == "__main__":
    main()
