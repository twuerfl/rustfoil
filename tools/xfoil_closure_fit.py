#!/usr/bin/env python3
"""Black-box calibration data for the laminar closure: runs an XFOIL executable (path in
$XFOIL) on a set of cases, reads the boundary-layer DUMP files and collects, at laminar
stations, the closure quantities as functions of H:

- H* and Re_theta Cf/2 directly from the dump,
- Re_theta 2CD/H* from the kinetic-energy equation, d ln H*/ds = (2CD/H* - Cf/2)/theta
  + (H - 1) d ln ue/ds, by central differences along the surface.

    XFOIL=/path/to/xfoil python3 tools/xfoil_closure_fit.py > closure_data.csv
"""

import math
import os
import pathlib
import re as regex
import subprocess
import tempfile

CASES = [
    (naca, re, alpha)
    for naca in ["0006", "0009", "0012", "0018", "2412", "4412", "6409"]
    for re in [2e5, 5e5, 1e6, 3e6]
    for alpha in [-4.0, -2.0, 0.0, 2.0, 4.0, 6.0, 8.0]
]


def run_case(xfoil: str, naca: str, re: float, alpha: float, dump: pathlib.Path):
    """Run one case; returns the transition x/c (upper, lower) or None if not converged."""
    script = (
        f"PLOP\nG F\n\nNACA {naca}\nPPAR\nN 280\n\n\nOPER\nVISC {re:g}\nITER 300\n"
        f"ALFA {alpha:g}\nDUMP {dump}\n\nQUIT\n"
    )
    out = subprocess.run([xfoil], input=script, capture_output=True, text=True, timeout=120).stdout
    if "Convergence failed" in out or not dump.exists():
        return None
    xtr = {}
    for side, x in regex.findall(r"Side (\d)\s+free\s+transition at x/c =\s*([0-9.]+)", out):
        xtr[int(side)] = float(x)
    return xtr.get(1, 1.0), xtr.get(2, 1.0)


def laminar_rows(dump: pathlib.Path, re: float, xtr: tuple[float, float]) -> list[tuple]:
    rows = []
    for line in dump.read_text().splitlines():
        if line.startswith("#"):
            continue
        v = [float(t) for t in line.split()]
        if len(v) >= 12:
            rows.append(v)
    # Airfoil stations (upper TE -> LE -> lower TE), split at the stagnation point
    foil = []
    for r in rows:
        if foil and r[1] > 1.0001 and foil[-1][1] > 0.999:
            break
        foil.append(r)
    stag = next(i for i in range(1, len(foil)) if foil[i][3] * foil[i - 1][3] <= 0)
    out = []
    for side, x_tr in ((foil[:stag][::-1], xtr[0]), (foil[stag:], xtr[1])):
        for k in range(2, len(side) - 2):
            a, b, c = side[k - 1], side[k], side[k + 1]
            # Laminar stations only, with a margin to transition and to the leading edge
            if c[1] > x_tr - 0.01 or b[1] < 0.01:
                continue
            ue = [abs(r[3]) for r in (a, b, c)]
            th, h, hs = b[5], b[7], b[8]
            rt = re * ue[1] * th
            ds = c[0] - a[0]
            if rt < 30 or ds <= 0:
                continue
            g = (math.log(c[8] / a[8]) - (h - 1.0) * math.log(ue[2] / ue[0])) / ds
            cf_half = 0.5 * b[6] / ue[1] ** 2  # dump Cf refers to the free-stream q
            out.append((b[1], h, hs, cf_half * rt, (g * th + cf_half) * rt, rt))
    return out


def main() -> None:
    xfoil = os.environ["XFOIL"]
    print("naca,re,alpha,x,H,Hs,ReCf2,Re2CDHs,Re_theta")
    with tempfile.TemporaryDirectory() as tmp:
        for naca, re, alpha in CASES:
            dump = pathlib.Path(tmp) / f"{naca}_{re:g}_{alpha:g}.dump"
            try:
                xtr = run_case(xfoil, naca, re, alpha, dump)
            except subprocess.TimeoutExpired:
                xtr = None
            if xtr is None:
                continue
            for x, h, hs, cf, d2, rt in laminar_rows(dump, re, xtr):
                print(f"{naca},{re:g},{alpha:g},{x:.4f},{h:.4f},{hs:.5f},{cf:.5f},{d2:.5f},{rt:.1f}")


if __name__ == "__main__":
    main()
