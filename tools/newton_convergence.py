#!/usr/bin/env python3
"""Convergence matrix of the Newton coupling: which operating points fall back to the
displacement-body result (single points, no continuation).

    python3 tools/newton_convergence.py
"""

import os
import pathlib
import subprocess
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent.parent
EXE = ROOT / "target" / "release" / "rustfoil"

CASES = [(f"0009 flap {fd}", ["--naca", "0009", "--flap-deg", str(fd), "--hinge-x", "0.75"],
          range(-4, 9, 2)) for fd in (5, 10, 15)]
CASES += [(f"{naca}", ["--naca", naca], range(-8, 17, 2)) for naca in ("0012", "2412", "4412", "23012")]


def converged(args, alpha) -> bool:
    env = dict(os.environ, RUSTFOIL_NEWTON_FALLBACK="1")
    out = subprocess.run([str(EXE), "point", *args, "-a", str(alpha), "--mode", "newton"],
                         capture_output=True, text=True, env=env)
    return "not converged" not in out.stderr


def main() -> None:
    jobs = [(name, args, a) for name, args, alphas in CASES for a in alphas]
    with ThreadPoolExecutor(max_workers=os.cpu_count()) as pool:
        ok = list(pool.map(lambda j: converged(j[1], j[2]), jobs))
    total = failed = 0
    for name, _, alphas in CASES:
        res = [(a, c) for (n, _, a), c in zip(jobs, ok) if n == name]
        bad = [a for a, c in res if not c]
        total += len(res)
        failed += len(bad)
        print(f"{name:16s} not converged: {' '.join(map(str, bad)) or '-'}")
    print(f"{failed} of {total} points not converged")


if __name__ == "__main__":
    main()
