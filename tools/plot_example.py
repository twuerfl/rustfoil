#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib"]
# ///
"""Example figure: geometry with flap, Cp distribution and polars (with XFOIL reference).

    uv run tools/plot_example.py                       # -> docs/example.png
    uv run tools/plot_example.py --naca 2412 --flap 15 -o docs/naca2412.png
"""

import argparse
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import rustfoil_cli as rf  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--naca", default="4412")
    parser.add_argument("--re", type=int, default=1_000_000)
    parser.add_argument("--alpha", type=float, default=4.0, help="alpha of the Cp plot")
    parser.add_argument("--flap", type=float, default=10.0, help="flap deflection [deg]")
    parser.add_argument("--hinge-x", type=float, default=0.75)
    parser.add_argument("-o", "--output", default=str(rf.ROOT / "docs" / "example.png"))
    args = parser.parse_args()

    flap = ["--flap-deg", str(args.flap), "--hinge-x", str(args.hinge_x)]
    label_flap = f"Klappe {args.flap:+.0f}° @ x/c={args.hinge_x:.2f}"

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    fig.suptitle(f"rustfoil – NACA {args.naca}, Re = {args.re:.2g}, M = 0, Ncrit = 9", fontsize=14)

    # Geometry
    a = ax[0, 0]
    x, y = rf.geometry(args.naca)
    xf, yf = rf.geometry(args.naca, *flap)
    a.plot(x, y, "k-", lw=1.5, label="ohne Klappe")
    a.plot(xf, yf, "C3-", lw=1.2, label=label_flap)
    a.set_aspect("equal")
    a.set_xlabel("x/c")
    a.set_ylabel("y/c")
    a.set_title("Geometrie")
    a.legend(loc="lower center", ncol=2, fontsize=9)
    a.set_ylim(-0.12, 0.16)
    a.grid(alpha=0.3)

    # Cp distribution
    a = ax[0, 1]
    for extra, style, label in [((), "k-", "ohne Klappe"), (flap, "C3-", label_flap)]:
        p = rf.point(args.naca, args.re, args.alpha, *extra)
        r = p["result"]
        a.plot(p["x"], r["cp"], style, lw=1.2,
               label=f"{label}: Cl={r['cl']:.3f}, Cd={r['cd']:.4f}")
    a.invert_yaxis()
    a.set_xlabel("x/c")
    a.set_ylabel("Cp")
    a.set_title(f"Druckverteilung (viskos gekoppelt), α = {args.alpha:g}°")
    a.legend(loc="lower right", fontsize=9)
    a.grid(alpha=0.3)

    # Polars
    clean = rf.polar(args.naca, args.re, -8, 18, 1)
    flapped = rf.polar(args.naca, args.re, -8, 18, 1, *flap)
    ref = rf.xfoil_reference(args.naca, args.re)

    a = ax[1, 0]
    a.plot([r["alpha"] for r in clean], [r["CL"] for r in clean], "k.-", label="rustfoil")
    a.plot([r["alpha"] for r in flapped], [r["CL"] for r in flapped], "C3.-",
           label=f"rustfoil, {label_flap}")
    if ref:
        a.plot([r["Alpha"] for r in ref], [r["Cl"] for r in ref], "C0--", lw=1,
               label="XFOIL (airfoiltools.com)")
    a.set_xlabel("α [°]")
    a.set_ylabel("Cl")
    a.set_title("Auftriebspolare")
    a.legend(fontsize=9)
    a.grid(alpha=0.3)

    a = ax[1, 1]
    a.plot([r["CD"] for r in clean], [r["CL"] for r in clean], "k.-", label="rustfoil")
    a.plot([r["CD"] for r in flapped], [r["CL"] for r in flapped], "C3.-",
           label=f"rustfoil, {label_flap}")
    if ref:
        a.plot([r["Cd"] for r in ref], [r["Cl"] for r in ref], "C0--", lw=1, label="XFOIL")
    a.set_xlim(0, 0.05)
    a.set_xlabel("Cd")
    a.set_ylabel("Cl")
    a.set_title("Widerstandspolare")
    a.legend(fontsize=9)
    a.grid(alpha=0.3)

    fig.tight_layout()
    out = pathlib.Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=120)
    print(f"saved {out}")


if __name__ == "__main__":
    main()
