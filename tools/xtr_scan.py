#!/usr/bin/env python3
"""Transition locations of rustfoil (newton mode) and a local XFOIL binary for cases with
laminar separation bubbles (leading-edge and flap-hinge bubbles), plus Cd.

    python3 tools/xtr_scan.py [--xfoil /path/to/xfoil]
    python3 tools/xtr_scan.py --export tests/data/xfoil_bubbles.csv   # reference for
                                                    # tests/bubble_regression.rs

XFOIL results are cached in /tmp/opencode/xtr_scan_cache.json.
"""

import argparse
import csv
import io
import json
import math
import os
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
CACHE = pathlib.Path("/tmp/opencode/xtr_scan_cache.json")

# (label, rustfoil geometry arguments, alphas)
CASES = [
    ("0009 f15", ["--naca", "0009", "--flap-deg", "15", "--hinge-x", "0.75"], [-4, -2, 0, 4, 6, 8]),
    ("0009 f10", ["--naca", "0009", "--flap-deg", "10", "--hinge-x", "0.75"], [-4, -2, 6, 8]),
    ("0009 f5", ["--naca", "0009", "--flap-deg", "5", "--hinge-x", "0.75"], [-4, 6, 8]),
    ("0012", ["--naca", "0012"], [6, 8, 10]),
    ("4412", ["--naca", "4412"], [-4, 4, 8, 10]),
    ("23012", ["--naca", "23012"], [-8, 6, 10]),
    ("gu25", ["--dat", "tests/data/airfoils/gu25-5-11-8.dat"], [0, 2, 4], 2.5e6),
]


def xfoil_polar(xfoil, dat, alphas, re):
    with tempfile.TemporaryDirectory() as d:
        pol = os.path.join(d, "p.txt")
        cmds = f"PLOP\nG F\n\nLOAD {dat}\n\nPPAR\nN 160\n\n\nOPER\nVISC {re}\nITER 300\nPACC\n{pol}\n\n"
        cmds += "".join(f"ALFA {a}\n" for a in alphas) + "\nQUIT\n"
        subprocess.run([xfoil], input=cmds, text=True, capture_output=True, cwd=d, timeout=300)
        out = {}
        for line in open(pol):
            v = line.split()
            try:
                a = round(float(v[0]), 3)
                out[a] = [float(t) for t in v[1:7]]
            except (ValueError, IndexError):
                continue
        return out


def export(args, cache, exe):
    """XFOIL reference values of all cases (from the cache, else computed)."""
    lines = [
        "# XFOIL 6.99 (PPAR N 160, Ncrit 9, ITER 300, alphas of a case run in sequence) on the",
        "# geometry of `rustfoil geometry <args> --panels 240`; written by tools/xtr_scan.py",
        "case,re,alpha,cl,cd,xtr_top,xtr_bot",
    ]
    for label, geo, alphas, *opt in CASES:
        re = opt[0] if opt else args.re
        dat = f"/tmp/opencode/xtr_{label.replace(' ', '_')}.dat"
        key = f"{label} {re}"
        if key not in cache:
            if not os.path.exists(dat):
                subprocess.run([exe, "geometry", *geo, "--panels", "240", "-o", dat],
                               check=True, capture_output=True, cwd=ROOT)
            cache[key] = {str(k): v for k, v in xfoil_polar(args.xfoil, dat, alphas, re).items()}
            CACHE.write_text(json.dumps(cache))
        for a in alphas:
            r = cache[key].get(str(round(float(a), 3)))
            if r is not None:
                lines.append(f"{label},{re:g},{a},{r[0]},{r[1]},{r[4]},{r[5]}")
    pathlib.Path(args.export).write_text("\n".join(lines) + "\n")
    print(f"{len(lines) - 3} points written to {args.export}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xfoil", default="/tmp/opencode/Xfoil/bin/xfoil")
    ap.add_argument("--re", type=float, default=1e6)
    ap.add_argument("--export", help="write the XFOIL reference values as CSV and exit")
    args = ap.parse_args()
    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    exe = ROOT / "target/release/rustfoil"
    if args.export:
        export(args, cache, exe)
        return
    dx, dcd, dcl = [], [], []
    n_fallback = 0
    print("case        alpha | xtr top xf   rf    | xtr bot xf   rf    |  Cd xf    rf"
          "     |  Cl xf   rf")
    for label, geo, alphas, *opt in CASES:
        re = opt[0] if opt else args.re
        dat = f"/tmp/opencode/xtr_{label.replace(' ', '_')}.dat"
        if not os.path.exists(dat):
            subprocess.run([exe, "geometry", *geo, "--panels", "240", "-o", dat], check=True,
                           capture_output=True, cwd=ROOT)
        key = f"{label} {re}"
        if key not in cache:
            cache[key] = {str(k): v for k, v in xfoil_polar(args.xfoil, dat, alphas, re).items()}
            CACHE.write_text(json.dumps(cache))
        ref = cache[key]
        for a in alphas:
            r = ref.get(str(round(float(a), 3)))
            if r is None:
                continue
            proc = subprocess.run([exe, "polar", "--format", "csv", "--dat", dat, "--re",
                                   str(re), "--alpha-start", str(a), "--alpha-end", str(a),
                                   "--alpha-step", "1", "--published-closure"],
                                  capture_output=True, text=True,
                                  env={**os.environ, "RUSTFOIL_NEWTON_FALLBACK": "1"})
            fallback = "not converged" in proc.stderr
            n_fallback += fallback
            rows = list(csv.DictReader(io.StringIO(proc.stdout)))
            if not rows:
                continue
            row = rows[0]
            xt, xb, cd, cl = (float(row[k]) for k in ("Top_Xtr", "Bot_Xtr", "CD", "CL"))
            print(f"{label:10s} {a:6.1f} | {r[4]:.4f} {xt:.4f} | {r[5]:.4f} {xb:.4f} |"
                  f" {r[1]:.5f} {cd:.5f} | {r[0]:6.3f} {cl:6.3f}"
                  f"{'  (fallback)' if fallback else ''}")
            dx += [xt - r[4], xb - r[5]]
            dcd.append((cd - r[1]) / r[1])
            dcl.append(cl - r[0])
    rms = lambda v: math.sqrt(sum(t * t for t in v) / len(v))
    print(f"RMS dxtr {rms(dx):.4f}, dCd {100 * rms(dcd):.1f} %, mean dCd "
          f"{100 * sum(dcd) / len(dcd):+.1f} %, dCl {rms(dcl):.3f}, fallbacks {n_fallback}")


if __name__ == "__main__":
    main()
