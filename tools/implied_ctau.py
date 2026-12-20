#!/usr/bin/env python3
"""Shear stress implied by an XFOIL boundary-layer dump (turbulent part of the upper surface).

From the kinetic-energy equation with XFOIL's states the dissipation 2 C_D follows; with the
rustfoil dissipation closure this gives the shear-stress coefficient ctau. It is compared with
the equilibrium value of the rustfoil closure, and XFOIL's H* and Cf with the rustfoil closure.

    python3 tools/implied_ctau.py dump --re 1e6 --x0 0.02 --x1 0.6
"""

import argparse
import math

GA, GB, GC = 6.70, 0.75, 18.0


def hstar(h, rt):
    rt = max(rt, 200.0)
    h0 = 3.0 + 400.0 / rt if rt > 400.0 else 4.0
    if h < h0:
        hr = (h0 - h) / (h0 - 1.0)
        return (0.5 - 4.0 / rt) * hr * hr * 1.5 / (h + 0.5) + 1.5 + 4.0 / rt
    grt = math.log(rt)
    hdif = h - h0
    rtmp = h - h0 + 4.0 / grt
    return hdif * hdif * (0.007 * grt / rtmp**2 + 0.015 / h) + 1.5 + 4.0 / rt


def cf(h, rt):
    grt = math.log(max(rt, 200.0))
    return 0.3 * math.exp(max(-1.33 * h, -20.0)) * (grt / math.log(10.0)) ** (
        -1.74 - 0.31 * h
    ) + 0.00011 * (math.tanh(4.0 - h / 0.875) - 1.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dump")
    ap.add_argument("--re", type=float, default=1e6)
    ap.add_argument("--x0", type=float, default=0.02)
    ap.add_argument("--x1", type=float, default=0.6)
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
    le = min(range(len(foil)), key=lambda i: foil[i][1])
    up = foil[: le + 1][::-1]
    up = [r for r in up if args.x0 <= r[1] <= args.x1]
    print(
        "    x      H    H* xf  H* rf  Cf xf   Cf rf  ctau impl  ctau eq   ratio"
        "  dlnct/ds impl  rf"
    )
    prev = None
    for a, b, c in zip(up, up[1:], up[2:]):
        # Dump arc length runs from the upper trailing edge, against the flow here
        ds = a[0] - c[0]
        th, h, ue, hs = b[5], b[7], abs(b[3]), b[8]
        cf_loc = b[6] / ue**2
        rt = args.re * ue * th
        dhs = (c[8] - a[8]) / ds
        dlnue = (math.log(abs(c[3])) - math.log(abs(a[3]))) / ds
        two_cd = th * dhs + hs * cf_loc / 2.0 - hs * (h - 1.0) * th * dlnue
        hs_rf = hstar(h, rt)
        us = min(max(0.5 * hs_rf * (1.0 - (h - 1.0) / (GB * h)), 0.0), 0.98)
        ctau = (two_cd - cf_loc * us - 0.30 * (0.995 - us) ** 2 / rt) / (2.0 * (0.995 - us))
        hkc = max(h - 1.0 - GC / rt, 0.01)
        cq2 = 0.5 / (GA * GA * GB) * hs_rf * (h - 1.0) * hkc**2 / (max(1.0 - us, 0.01) * h**3)
        # Lag equation of rustfoil at this state (d ln ctau / ds)
        delta = min((3.15 + 1.72 / max(h - 1.0, 0.05)) * th + h * th, 12.0 * th)
        k = 5.6 * 1.333 / (1.0 + us)
        eq = ((h - 1.0) / (GA * h)) ** 2
        rate = k / delta * (math.sqrt(cq2) - math.sqrt(max(ctau, 1e-12))) + 2.0 * (
            (0.5 * cf_loc - eq) / (GB * h * th) - dlnue
        )
        impl = ""
        if prev is not None and ctau > 0 and prev[1] > 0:
            impl = f"{math.log(ctau / prev[1]) / (prev[0] - b[0]):9.2f}"
        prev = (b[0], ctau)
        print(
            f"{b[1]:.4f} {h:6.3f} {hs:6.4f} {hs_rf:6.4f} {cf_loc*1e3:6.3f} "
            f"{cf(h, rt)*1e3:6.3f}  {ctau:.3e}  {cq2:.3e}  {ctau/cq2:5.2f}"
            f"  {impl:>9s}  {rate:9.2f}"
        )


if __name__ == "__main__":
    main()
