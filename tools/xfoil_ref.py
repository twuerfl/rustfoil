#!/usr/bin/env python3
"""Reference values from a locally installed XFOIL (python package `xfoil`, built from
https://github.com/DARcorporation/xfoil-python), used as a black box.

    python3 tools/xfoil_ref.py --naca 0009 --alpha 0 2 4 6 8
    python3 tools/xfoil_ref.py --dat tests/data/airfoils/gaw1.dat --alpha -4 0 4 8
    python3 tools/xfoil_ref.py --naca 0009 --flap 0.75 10 --alpha 0 4

Flaps are deflected with rustfoil's geometry command (same geometry for both programs).
"""

import argparse
import math
import pathlib
import subprocess
import tempfile

import numpy as np
from xfoil import XFoil
from xfoil.model import Airfoil

ROOT = pathlib.Path(__file__).resolve().parent.parent


def coordinates(args) -> tuple[np.ndarray, np.ndarray]:
    """Airfoil coordinates (Selig order) from rustfoil's geometry export."""
    with tempfile.TemporaryDirectory() as tmp:
        out = pathlib.Path(tmp) / "foil.dat"
        cmd = ["cargo", "run", "--quiet", "--release", "--", "geometry", "--output", str(out)]
        if args.naca:
            cmd += ["--naca", args.naca]
        else:
            cmd += ["--dat", args.dat]
        if args.flap:
            cmd += ["--hinge-x", str(args.flap[0]), "--flap-deg", str(args.flap[1])]
        subprocess.run(cmd, cwd=ROOT, check=True)
        rows = []
        for line in out.read_text().splitlines()[1:]:
            parts = line.split()
            if len(parts) == 2:
                rows.append((float(parts[0]), float(parts[1])))
    xy = np.array(rows)
    return xy[:, 0], xy[:, 1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--naca")
    parser.add_argument("--dat")
    parser.add_argument("--flap", type=float, nargs=2, metavar=("HINGE_X", "DEG"))
    parser.add_argument("--re", type=float, default=1e6)
    parser.add_argument("--ncrit", type=float, default=9.0)
    parser.add_argument("--alpha", type=float, nargs="+", required=True)
    args = parser.parse_args()

    xf = XFoil()
    xf.print = False
    x, y = coordinates(args)
    xf.airfoil = Airfoil(x, y)
    xf.repanel(n_nodes=160)
    xf.Re = args.re
    xf.n_crit = args.ncrit
    xf.max_iter = 200
    print("alpha,cl,cd,cm")
    for a in args.alpha:
        cl, cd, cm, _ = xf.a(a)
        if math.isnan(cl):
            xf.reset_bls()
        print(f"{a:.2f},{cl:.4f},{cd:.5f},{cm:.4f}")


if __name__ == "__main__":
    main()
