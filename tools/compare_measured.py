#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Compare rustfoil (and, if available, a local XFOIL binary) with the wind-tunnel data in
tests/data/measured/ (`tools/fetch_measurements.py`).

    python3 tools/compare_measured.py [--xfoil /path/to/xfoil] [--case e387] [-v]

Both codes compute a polar in 0.5 deg steps on the same geometry (`rustfoil geometry ...
--panels 240`, read back with 160 panels); Cl is interpolated at the measured incidence,
Cd at the measured lift on the polar below Cl_max (drag polar: not affected by incidence
offsets between tunnel and computation). Compared is the attached range: from 2 deg above the incidence of the lowest to
2 deg below that of the highest measured lift of each run.
"""

import argparse
import csv
import io
import math
import os
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "tests" / "data" / "measured"
EXE = ROOT / "target" / "release" / "rustfoil"
STEP = 0.5


def read_case(path):
    meta, rows = {}, []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            k, v = line[1:].split(":", 1)
            meta[k.strip()] = v.strip()
        elif line.startswith("re,"):
            continue
        elif line.strip():
            f = [None if t == "" else float(t) for t in line.split(",")]
            rows.append(dict(zip(("re", "alpha", "cl", "cd"), f)))
    return meta, rows


def geometry_dat(meta, path):
    geo = meta["geometry"].split()
    args = ["--naca", geo[1]] if geo[0] == "naca" else ["--dat", str(ROOT / geo[0])]
    flap = meta.get("flap", "none")
    if flap != "none":
        deg, hx, hy = flap.split()
        args += ["--flap-deg", deg, "--hinge-x", hx, "--hinge-y", hy]
    subprocess.run([EXE, "geometry", *args, "--panels", "240", "-o", path], check=True,
                   capture_output=True)


FALLBACKS = []
EXTRA = []  # further options of `rustfoil polar`


def rustfoil_polar(dat, meta, re, a0, a1):
    """Polar of rustfoil; points where Newton fell back to the displacement-body solver
    are collected in FALLBACKS (and kept in the polar)."""
    xt, xb = meta.get("xtr", "1 1").split()
    proc = subprocess.run(
        [EXE, "polar", "--dat", dat, "--re", str(re), "--mach", meta.get("mach", "0"),
         "--ncrit", meta.get("ncrit", "9"), "--xtr-top", xt, "--xtr-bot", xb,
         "--alpha-start", str(a0), "--alpha-end", str(a1), "--alpha-step", str(STEP),
         "--format", "csv", *EXTRA], capture_output=True, text=True, check=True,
        env={**os.environ, "RUSTFOIL_NEWTON_FALLBACK": "1"})
    FALLBACKS.extend((re, line.split()[2]) for line in proc.stderr.splitlines()
                     if "not converged" in line)
    return [(float(r["alpha"]), float(r["CL"]), float(r["CD"]))
            for r in csv.DictReader(io.StringIO(proc.stdout))
            if r["CL"] != "NaN"]  # points without a solution are kept as rows


def xfoil_polar(xfoil, dat, meta, re, a0, a1):
    xt, xb = meta.get("xtr", "1 1").split()
    pts = {}
    with tempfile.TemporaryDirectory() as d:
        # Two sequences from the incidence closest to zero, as rustfoil's sweeps
        start = min(max(0.0, a0), a1)
        for k, (lo, hi, st) in enumerate([(start, a1, STEP), (start, a0, -STEP)]):
            pol = os.path.join(d, f"p{k}.txt")
            cmds = (f"PLOP\nG F\n\nLOAD {dat}\n\nPPAR\nN 160\n\n\nOPER\nVISC {re}\n"
                    f"MACH {meta.get('mach', '0')}\nVPAR\nN {meta.get('ncrit', '9')}\n"
                    f"XTR {xt} {xb}\n\nITER 200\nPACC\n{pol}\n\nASEQ {lo} {hi} {st}\n\nQUIT\n")
            subprocess.run([xfoil], input=cmds, text=True, capture_output=True, cwd=d,
                           timeout=600)
            if os.path.exists(pol):
                for line in open(pol):
                    v = line.split()
                    try:
                        pts[round(float(v[0]), 3)] = (float(v[0]), float(v[1]), float(v[2]))
                    except (ValueError, IndexError):
                        pass
    return [pts[k] for k in sorted(pts)]


def interp(xs, ys, x):
    for i in range(1, len(xs)):
        if xs[i - 1] <= x <= xs[i]:
            f = (x - xs[i - 1]) / (xs[i] - xs[i - 1]) if xs[i] > xs[i - 1] else 0.0
            return ys[i - 1] + f * (ys[i] - ys[i - 1])
    return None


def predict(polar, row):
    """Cl of a polar at the measured incidence (if given) and Cd at the measured lift (drag
    polar; insensitive to incidence offsets of the tunnel)."""
    if len(polar) < 2:
        return None, None
    a = [p[0] for p in polar]
    cl = None
    if row["alpha"] is not None and a[0] - 0.01 <= row["alpha"] <= a[-1] + 0.01:
        cl = interp(a, [p[1] for p in polar], min(max(row["alpha"], a[0]), a[-1]))
    # Drag at the measured lift on the branch below Cl_max (and above Cl_min)
    imax = max(range(len(polar)), key=lambda i: polar[i][1])
    imin = min(range(imax + 1), key=lambda i: polar[i][1])
    br = polar[imin:imax + 1]
    cd = interp([p[1] for p in br], [p[2] for p in br], row["cl"]) if row["cl"] is not None \
        else None
    return cl, cd


def attached(rows):
    """Rows within the attached range of their run (see module docstring)."""
    out = []
    for re in sorted({r["re"] for r in rows}):
        run = [r for r in rows if r["re"] == re]
        with_a = [r for r in run if r["alpha"] is not None and r["cl"] is not None]
        if with_a:
            a_hi = max(with_a, key=lambda r: r["cl"])["alpha"] - 2.0
            a_lo = min(with_a, key=lambda r: r["cl"])["alpha"] + 2.0
            out += [r for r in with_a if a_lo <= r["alpha"] <= a_hi]
        out += [r for r in run if r["alpha"] is None]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--xfoil", default="/tmp/opencode/Xfoil/bin/xfoil")
    ap.add_argument("--case", help="only files whose name contains this")
    ap.add_argument("-v", "--verbose", action="store_true", help="print every point")
    ap.add_argument("--published-closure", action="store_true",
                    help="published constants of the turbulent closure, not the default")
    args = ap.parse_args()
    if args.published_closure:
        EXTRA.append("--published-closure")
    have_xfoil = os.path.exists(args.xfoil)
    codes = ["rustfoil"] + (["xfoil"] if have_xfoil else [])
    total = {c: ([], []) for c in codes}
    print(f"{'case':22s} {'n':>3s} | " + " | ".join(f"{c:>8s} dCl  dCd %" for c in codes))
    with tempfile.TemporaryDirectory() as tmp:
        for path in sorted(DATA.glob("*.csv")):
            if args.case and args.case not in path.stem:
                continue
            meta, rows = read_case(path)
            dat = os.path.join(tmp, path.stem + ".dat")
            geometry_dat(meta, dat)
            rows = attached(rows)
            stats = {c: ([], []) for c in codes}
            for re in sorted({r["re"] for r in rows}):
                run = [r for r in rows if r["re"] == re]
                al = [r["alpha"] for r in run if r["alpha"] is not None]
                a0 = math.floor(min(al + [-2.0]) / STEP) * STEP - STEP
                a1 = math.ceil(max(al + [8.0]) / STEP) * STEP + STEP
                polars = {"rustfoil": rustfoil_polar(dat, meta, re, a0, a1)}
                if have_xfoil:
                    polars["xfoil"] = xfoil_polar(args.xfoil, dat, meta, re, a0, a1)
                for r in run:
                    line = f"  Re {re:9.0f} a {r['alpha'] if r['alpha'] is not None else '':>6} "
                    line += f"meas {r['cl'] if r['cl'] is not None else '':>7} {r['cd'] or '':>8}"
                    for c in codes:
                        cl, cd = predict(polars[c], r)
                        if r["alpha"] is not None and cl is not None and r["cl"] is not None:
                            stats[c][0].append(cl - r["cl"])
                        if cd is not None and r["cd"]:
                            stats[c][1].append(cd / r["cd"] - 1.0)
                        fmt = lambda v, f: "-".rjust(len(format(0.0, f))) if v is None \
                            else format(v, f)
                        line += f" | {c} {fmt(cl, '7.3f')} {fmt(cd, '8.5f')}"
                    if args.verbose:
                        print(line)
            rms = lambda v: math.sqrt(sum(t * t for t in v) / len(v)) if v else float("nan")
            fb = {}
            for re, _ in FALLBACKS:
                fb[re] = fb.get(re, 0) + 1
            FALLBACKS.clear()
            print(f"{path.stem:22s} {len(rows):3d} | " + " | ".join(
                f"{c:>8s} {rms(stats[c][0]):.3f} {100 * rms(stats[c][1]):4.1f}" for c in codes)
                + ("  fallbacks " + ", ".join(f"Re {re:.0f}: {n}" for re, n in fb.items())
                   if fb else ""))
            for c in codes:
                total[c][0].extend(stats[c][0])
                total[c][1].extend(stats[c][1])
    rms = lambda v: math.sqrt(sum(t * t for t in v) / len(v)) if v else float("nan")
    print(f"{'all':22s}     | " + " | ".join(
        f"{c:>8s} {rms(total[c][0]):.3f} {100 * rms(total[c][1]):4.1f}" for c in codes))


if __name__ == "__main__":
    main()
