#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib"]
# ///
"""Example figure: rustfoil (and, if available, a local XFOIL) against wind-tunnel data
from the literature: Eppler 387 in the NASA Langley LTPT (NASA TM-4062) at four Reynolds
numbers and NACA 0012 with trip at Re = 6e6 (Ladson, NASA TM-4074).

    uv run tools/plot_example.py [--xfoil /path/to/xfoil]     # -> docs/example.png

Same geometry and settings as `tools/compare_measured.py` (needs a release build).
"""

import argparse
import os
import pathlib
import sys
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import compare_measured as cm  # noqa: E402

CASES = [
    ("e387_ltpt.csv", "Eppler 387, NASA Langley LTPT (McGhee et al., NASA TM-4062)", (-3, 12)),
    ("naca0012_ladson.csv", "NACA 0012, Stolperband 5 % (Ladson, NASA TM-4074)", (-5, 17)),
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--xfoil", default="/tmp/opencode/Xfoil/bin/xfoil",
                        help="local XFOIL binary (omitted from the plot if missing)")
    parser.add_argument("-o", "--output", default=str(cm.ROOT / "docs" / "example.png"))
    args = parser.parse_args()
    have_xfoil = os.path.exists(args.xfoil)

    fig, ax = plt.subplots(2, 2, figsize=(13, 10))
    fig.suptitle("rustfoil gegen Windkanalmessungen" + (" und XFOIL 6.99" if have_xfoil else ""),
                 fontsize=14)
    for row, (fname, title, (a0, a1)) in enumerate(CASES):
        meta, rows = cm.read_case(cm.DATA / fname)
        res = sorted({r["re"] for r in rows})
        with tempfile.TemporaryDirectory() as d:
            dat = os.path.join(d, "geo.dat")
            cm.geometry_dat(meta, dat)
            for k, re in enumerate(res):
                color = f"C{k}"
                meas = [r for r in rows if r["re"] == re]
                rf = cm.rustfoil_polar(dat, meta, re, a0, a1)
                xf = cm.xfoil_polar(args.xfoil, dat, meta, re, a0, a1) if have_xfoil else []
                label = f"Re = {re:.3g}"
                ax[row, 0].plot([p[0] for p in rf], [p[1] for p in rf], "-", color=color,
                                lw=1.4, label=f"{label}: rustfoil")
                ax[row, 1].plot([p[2] for p in rf], [p[1] for p in rf], "-", color=color, lw=1.4)
                if xf:
                    ax[row, 0].plot([p[0] for p in xf], [p[1] for p in xf], ":", color=color,
                                    lw=1.4, label=f"{label}: XFOIL")
                    ax[row, 1].plot([p[2] for p in xf], [p[1] for p in xf], ":", color=color,
                                    lw=1.4)
                ax[row, 0].plot([m["alpha"] for m in meas], [m["cl"] for m in meas], "o",
                                color=color, mfc="none", ms=5, label=f"{label}: Messung")
                ax[row, 1].plot([m["cd"] for m in meas if m["cd"] is not None],
                                [m["cl"] for m in meas if m["cd"] is not None], "o",
                                color=color, mfc="none", ms=5)
        a = ax[row, 0]
        a.set_title(title, fontsize=11)
        a.set_xlabel("α [°]")
        a.set_ylabel("CL")
        a.legend(fontsize=7.5, ncol=1 if len(res) == 1 else 2, loc="upper left")
        a.grid(alpha=0.3)
        a = ax[row, 1]
        a.set_title("Widerstandspolare", fontsize=11)
        a.set_xlabel("CD")
        a.set_ylabel("CL")
        a.set_xlim(0, 0.03 if row == 0 else 0.02)
        a.grid(alpha=0.3)
    fig.text(0.5, 0.005, "Linien: rustfoil (Newton-Kopplung, freier bzw. erzwungener Umschlag, "
             "Ncrit = 9)" + (", gepunktet: XFOIL" if have_xfoil else "") + "; Kreise: Messung",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(args.output, dpi=110)
    print(f"written {args.output}")


if __name__ == "__main__":
    main()
