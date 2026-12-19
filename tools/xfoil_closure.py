#!/usr/bin/env python3
"""Laminar closure quantities read off an XFOIL DUMP file (laminar stations ahead of
transition) next to rustfoil's closure, as functions of H.

    python3 tools/xfoil_closure.py dump --re 1e6 --xmax 0.6
"""

import argparse

from falkner_skan import rustfoil_closure


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("dump")
    parser.add_argument("--re", type=float, default=1e6)
    parser.add_argument("--xmax", type=float, default=0.6, help="last laminar x/c")
    args = parser.parse_args()
    print("   x    |   H    | H* xf   rf   | Re Cf/2 xf   rf  | Re 2CD/H* xf  rf")
    upper = True
    prev_x = 2.0
    for line in open(args.dump):
        if line.startswith("#"):
            continue
        v = [float(t) for t in line.split()]
        if len(v) < 12:
            continue
        x, ue, theta, cf, h, hs = v[1], abs(v[3]), v[5], v[6], v[7], v[8]
        di = v[13] if len(v) > 13 else float("nan")
        if x > prev_x:
            upper = False
        prev_x = x
        if not upper or x > args.xmax or x < 0.02:
            continue
        rt = args.re * ue * theta
        hs_r, cf_r, d2_r = rustfoil_closure(h)
        # Cf in the dump refers to the free-stream dynamic pressure
        print(
            f" {x:.3f} | {h:.3f} | {hs:.4f} {hs_r:.4f} | {0.5 * cf * rt / ue**2:.4f} {cf_r:.4f} |"
            f" {2.0 * di * rt / hs:.4f} {d2_r:.4f}"
        )


if __name__ == "__main__":
    main()
