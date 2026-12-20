#!/usr/bin/env python3
"""Compare boundary-layer distributions of rustfoil (point --output JSON) with an XFOIL
DUMP file of the same case, on the upper or lower surface.

    python3 tools/compare_bl.py rustfoil.json xfoil.dump --side upper
"""

import argparse
import json


def xfoil_side(path: str, upper: bool) -> list[dict]:
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        v = line.split()
        if len(v) < 8:
            continue
        rows.append({"s": float(v[0]), "x": float(v[1]), "y": float(v[2]), "ue": float(v[3]), "dstar": float(v[4]),
                     "theta": float(v[5]), "cf": float(v[6]), "h": float(v[7])})
    # Airfoil points in XFOIL order: upper TE -> LE -> lower TE, then the wake (its arc
    # length restarts at the trailing edge)
    foil = []
    for r in rows:
        if foil and r["s"] <= foil[-1]["s"] + 1e-9:
            break
        foil.append(r)
    le = min(range(len(foil)), key=lambda i: foil[i]["x"])
    side = foil[: le + 1] if upper else foil[le:]
    return sorted(side, key=lambda r: r["x"])


def interp(rows: list[dict], x: float, key: str) -> float:
    for a, b in zip(rows, rows[1:]):
        if a["x"] <= x <= b["x"]:
            f = (x - a["x"]) / max(b["x"] - a["x"], 1e-12)
            return a[key] + f * (b[key] - a[key])
    return float("nan")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("rustfoil")
    parser.add_argument("xfoil")
    parser.add_argument("--side", choices=["upper", "lower"], default="upper")
    args = parser.parse_args()
    upper = args.side == "upper"
    res = json.load(open(args.rustfoil))["result"]
    st = sorted(res["upper_bl" if upper else "lower_bl"]["stations"], key=lambda s: s["x"])
    xf = xfoil_side(args.xfoil, upper)
    print("    x  |  ue xf    rf  | theta*1e4 xf   rf |   H xf    rf  |  Cf*1e3 xf   rf  | n rf")
    for s in st[:: max(1, len(st) // 30)]:
        x = s["x"]
        print(
            f" {x:.3f} | {abs(interp(xf, x, 'ue')):.4f} {s['ue']:.4f} |"
            f" {1e4 * interp(xf, x, 'theta'):7.3f} {1e4 * s['theta']:7.3f} |"
            f" {interp(xf, x, 'h'):.3f} {s['h']:.3f} |"
            f" {1e3 * interp(xf, x, 'cf'):7.3f} {1e3 * s['cf']:7.3f} | {s['n_amp']:.2f}"
        )


if __name__ == "__main__":
    main()
