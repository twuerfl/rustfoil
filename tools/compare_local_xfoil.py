#!/usr/bin/env python3
"""Compare rustfoil (hybrid and newton mode) with a locally installed XFOIL (python package
`xfoil`, see xfoil_ref.py) for arbitrary airfoils, including flaps.

Run with the python interpreter that has the `xfoil` package:

    python tools/compare_local_xfoil.py --naca 0009 --flap 0.75 10 --alpha -4 8 2
    python tools/compare_local_xfoil.py --dat tests/data/airfoils/gaw1.dat --alpha -4 8 2
"""

import argparse
import csv
import io
import math
import pathlib
import subprocess

import numpy as np
from xfoil import XFoil
from xfoil.model import Airfoil

from xfoil_ref import coordinates

ROOT = pathlib.Path(__file__).resolve().parent.parent


def rustfoil_polar(args, mode: str, alphas) -> dict:
    cmd = ["cargo", "run", "--quiet", "--release", "--", "polar", "--format", "csv",
           "--re", str(args.re), "--ncrit", str(args.ncrit), "--mode", mode,
           "--alpha-start", str(alphas[0]), "--alpha-end", str(alphas[-1]),
           "--alpha-step", str(args.alpha[2])]
    cmd.append("--published-closure")  # the constants that belong to XFOIL
    cmd += ["--naca", args.naca] if args.naca else ["--dat", args.dat]
    if args.flap:
        cmd += ["--hinge-x", str(args.flap[0]), "--flap-deg", str(args.flap[1])]
    out = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True).stdout
    rows = list(csv.DictReader(io.StringIO(out)))
    return {round(float(r["alpha"]), 3): r for r in rows}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--naca")
    parser.add_argument("--dat")
    parser.add_argument("--flap", type=float, nargs=2, metavar=("HINGE_X", "DEG"))
    parser.add_argument("--re", type=float, default=1e6)
    parser.add_argument("--ncrit", type=float, default=9.0)
    parser.add_argument("--alpha", type=float, nargs=3, default=[-4.0, 8.0, 2.0])
    args = parser.parse_args()
    a0, a1, da = args.alpha
    alphas = [round(a0 + k * da, 3) for k in range(int(round((a1 - a0) / da)) + 1)]

    xf = XFoil()
    xf.print = False
    x, y = coordinates(args)
    xf.airfoil = Airfoil(x, y)
    xf.repanel(n_nodes=160)
    xf.Re = args.re
    xf.n_crit = args.ncrit
    xf.max_iter = 200
    ref = {}
    for a in alphas:
        cl, cd, cm, _ = xf.a(a)
        if math.isnan(cl):
            xf.reset_bls()
        ref[a] = (cl, cd, cm)

    pol = {m: rustfoil_polar(args, m, alphas) for m in ("hybrid", "newton")}
    print("  alpha |  Cl xf  hyb    newt  |  Cd xf    hyb     newt   |  Cm xf  hyb    newt")
    dev = {m: {"cl": [], "cd": [], "cm": []} for m in pol}
    for a in alphas:
        cl, cd, cm = ref[a]
        r = {m: pol[m].get(a) for m in pol}
        if any(v is None for v in r.values()):
            continue
        g = lambda m, k: float(r[m][k])
        print(
            f" {a:6.2f} | {cl:6.3f} {g('hybrid', 'CL'):6.3f} {g('newton', 'CL'):6.3f} |"
            f" {cd:.5f} {g('hybrid', 'CD'):.5f} {g('newton', 'CD'):.5f} |"
            f" {cm:6.3f} {g('hybrid', 'CM'):6.3f} {g('newton', 'CM'):6.3f}"
        )
        if math.isnan(cl):
            continue
        for m in pol:
            dev[m]["cl"].append(g(m, "CL") - cl)
            dev[m]["cd"].append((g(m, "CD") - cd) / cd)
            dev[m]["cm"].append(g(m, "CM") - cm)
    for m in pol:
        rms = {k: math.sqrt(np.mean(np.square(v))) if v else float("nan") for k, v in dev[m].items()}
        print(f"  {m:7s} RMS: dCl {rms['cl']:.3f}, dCd {100 * rms['cd']:.1f} %, dCm {rms['cm']:.3f}")


if __name__ == "__main__":
    main()
