#!/usr/bin/env python3
"""Compare rustfoil polars with XFOIL reference polars (tests/data/, see
fetch_xfoil_reference.py) and print a table plus RMS deviations.

    python3 tools/compare_xfoil.py
    python3 tools/compare_xfoil.py --airfoils 0012 4412 --alpha -8 16 --step 2
"""

import argparse
import math

import rustfoil_cli as rf


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--airfoils", nargs="+", default=["0012", "2412", "4412", "23012"])
    parser.add_argument("--re", type=int, default=1_000_000)
    parser.add_argument("--alpha", type=float, nargs=2, default=[-8.0, 16.0])
    parser.add_argument("--step", type=float, default=2.0)
    parser.add_argument("--mode", default="newton", help="rustfoil solver mode (--mode of the CLI)")
    args = parser.parse_args()

    for code in args.airfoils:
        ref = rf.xfoil_reference(code, args.re)
        if ref is None:
            print(f"NACA {code}: no reference, run tools/fetch_xfoil_reference.py first")
            continue
        ref_by_alpha = {round(r["Alpha"], 3): r for r in ref}
        rows = rf.polar(code, args.re, args.alpha[0], args.alpha[1], args.step, "--mode", args.mode,
                        "--published-closure")

        print(f"\nNACA {code}  Re {args.re:.0f}   (ref = XFOIL, Ncrit 9)")
        print("  alpha |  Cl ref     Cl |  Cd ref      Cd |  Cm ref      Cm | Xtr top ref/rf | conv")
        dev = {"cl": [], "cd": [], "cm": []}
        dev_high = []
        for r in rows:
            x = ref_by_alpha.get(round(r["alpha"], 3))
            if x is None:
                continue
            print(
                f" {r['alpha']:6.1f} | {x['Cl']:7.3f} {r['CL']:6.3f} | {x['Cd']:.5f} {r['CD']:.5f} |"
                f" {x['Cm']:+.3f}  {r['CM']:+.3f} |   {x['Top_Xtr']:.3f}/{r['Top_Xtr']:.3f} | {r['Converged']}"
            )
            # RMS over the attached range only (|alpha| <= 8 deg)
            if abs(r["alpha"]) <= 8.0:
                dev["cl"].append(r["CL"] - x["Cl"])
                dev["cd"].append(r["CD"] / x["Cd"] - 1.0)
                dev["cm"].append(r["CM"] - x["Cm"])
            elif r["alpha"] >= 10.0:
                dev_high.append(r["CL"] - x["Cl"])
        rms = {k: math.sqrt(sum(v * v for v in d) / max(len(d), 1)) for k, d in dev.items()}
        rms_high = math.sqrt(sum(v * v for v in dev_high) / max(len(dev_high), 1))
        print(
            f"  RMS |alpha|<=8: dCl {rms['cl']:.3f}, dCd {100 * rms['cd']:.1f} %, dCm {rms['cm']:.3f};"
            f" alpha>=10: dCl {rms_high:.3f}"
        )


if __name__ == "__main__":
    main()
