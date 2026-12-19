#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Download airfoil coordinates from the UIUC Airfoil Coordinates Database into
tests/data/airfoils/ (used by the mesh-independence and lift-loss tests)."""

import pathlib
import urllib.request

BASE = "https://m-selig.ae.illinois.edu/ads/coord/"
# File name in the database -> local file name
AIRFOILS = {
    "ls417.dat": "gaw1.dat",  # NASA LS(1)-0417 = GA(W)-1
    "gu255118.dat": "gu25-5-11-8.dat",  # Glasgow GU25-5(11)8
    "nlf0215f.dat": "nlf1-0215f.dat",  # NASA NLF(1)-0215F
}


def main() -> None:
    out_dir = pathlib.Path(__file__).resolve().parent.parent / "tests" / "data" / "airfoils"
    out_dir.mkdir(parents=True, exist_ok=True)
    for remote, local in AIRFOILS.items():
        with urllib.request.urlopen(BASE + remote, timeout=30) as resp:
            text = resp.read().decode("latin-1").replace("\r\n", "\n")
        (out_dir / local).write_text(text)
        print(f"saved {local}")


if __name__ == "__main__":
    main()
