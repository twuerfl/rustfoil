#!/usr/bin/env python3
"""Download public XFOIL reference polars from airfoiltools.com.

The polars (XFOIL, Ncrit = 9, Mach 0) are stored as CSV files in tests/data/ and are used
by tests/xfoil_comparison.rs, compare_xfoil.py and plot_example.py. Only the Python standard
library is needed.

    python3 tools/fetch_xfoil_reference.py
    python3 tools/fetch_xfoil_reference.py --re 200000 500000 1000000
"""

import argparse
import pathlib
import urllib.request

# rustfoil airfoil code -> airfoiltools.com airfoil key
AIRFOILS = {
    "0012": "n0012-il",
    "2412": "naca2412-il",
    "4412": "naca4412-il",
    "23012": "naca23012-il",
}

REFERENCE_DIR = pathlib.Path(__file__).resolve().parent.parent / "tests" / "data"


def fetch(key: str, re: int) -> str:
    url = f"http://airfoiltools.com/polar/csv?polar=xf-{key}-{re}"
    with urllib.request.urlopen(url, timeout=60) as resp:
        return resp.read().decode("utf-8", errors="replace")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--re", type=int, nargs="+", default=[1_000_000])
    parser.add_argument("--airfoils", nargs="+", default=list(AIRFOILS))
    args = parser.parse_args()

    REFERENCE_DIR.mkdir(exist_ok=True)
    for code in args.airfoils:
        for re in args.re:
            text = fetch(AIRFOILS[code], re)
            if "Alpha,Cl,Cd" not in text:
                print(f"NACA {code} Re {re}: no polar available")
                continue
            path = REFERENCE_DIR / f"xfoil_{code}_re{re}.csv"
            path.write_text(text)
            print(f"NACA {code} Re {re}: {path.relative_to(REFERENCE_DIR.parent.parent)}")


if __name__ == "__main__":
    main()
