#!/usr/bin/env python3
# SPDX-License-Identifier: MIT OR Apache-2.0
"""Download wind-tunnel measurements and write them as CSV to tests/data/measured/ (used by
tests/measured_regression.rs and tools/compare_measured.py).

    python3 tools/fetch_measurements.py

Sources:
- NASA Turbulence Modeling Resource (public domain): NACA 0012 at Re = 6e6, Abbott & von
  Doenhoff (free transition, digitized) and Ladson, NASA TM 4074 (80-grit trip).
- UIUC Low-Speed Airfoil Tests, Summary of Low-Speed Airfoil Data Vols. 1-3 (Selig et
  al.): E387, SD7037 (B) and S7012 (B) with 0/5/10 deg flap, NACA 2414/2415 and the laminar
  airfoils SD7003, FX 63-137, RG15, SD6060, NACA 64A010, MH32, SD7062 and SG6043 (the last
  two also with zigzag trips). Distributed under the UIUC
  conditions (GPL): GPL.TXT, MANIFEST.TXT and the copyright notice are copied alongside.

Not written by this script: e387_ltpt.csv (NASA TM-4062, table B1, Langley LTPT; public
domain), transcribed by hand from the scanned report and checked against the page images.

Every CSV starts with `# key: value` lines (name, source, geometry, flap, xtr, mach, ncrit)
followed by the columns `re,alpha,cl,cd` (empty field: not measured).
"""

import io
import pathlib
import urllib.request
import zipfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "tests" / "data" / "measured"
AIRFOILS = ROOT / "tests" / "data" / "airfoils"
TMR = "https://tmbwg.github.io/turbmodels/NACA0012_validation/"
UIUC = "https://m-selig.ae.illinois.edu/pd/pub/lsat/"
COORD = "https://m-selig.ae.illinois.edu/ads/coord/"

# UIUC flapped models: 21 % chord flap, tape hinge on the lower surface; the gap seal from
# 73 % chord on the upper surface acts much like a trip (Vol. 2, ch. 2.2 and 4)
UIUC_FLAP = "0.79 0.0"
UIUC_SEAL_XTR = "0.73 1.0"

# (output name, volume, airfoil, comment, header lines)
UIUC_CASES = [
    ("e387_uiuc", "03", "E387 (C)", "clean (used for validating UIUC data against LTPT data)",
     {"geometry": "tests/data/airfoils/e387.dat", "note": "60k run omitted (bubble-dominated)"}),
    ("sd7037_flap0_uiuc", "02", "SD7037 (B)", "clean",
     {"geometry": "tests/data/airfoils/sd7037.dat", "flap": f"0 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("sd7037_flap5_uiuc", "02", "SD7037 (B)", "clean: flap = 5 degs",
     {"geometry": "tests/data/airfoils/sd7037.dat", "flap": f"5 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("sd7037_flap10_uiuc", "02", "SD7037 (B)", "clean: flap = 10 degs",
     {"geometry": "tests/data/airfoils/sd7037.dat", "flap": f"10 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("s7012_flap0_uiuc", "02", "S7012 (B)", "clean",
     {"geometry": "tests/data/airfoils/s7012.dat", "flap": f"0 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("s7012_flap5_uiuc", "02", "S7012 (B)", "clean: flap = 5 degs",
     {"geometry": "tests/data/airfoils/s7012.dat", "flap": f"5 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("s7012_flap10_uiuc", "02", "S7012 (B)", "clean: flap = 10 degs",
     {"geometry": "tests/data/airfoils/s7012.dat", "flap": f"10 {UIUC_FLAP}",
      "xtr": UIUC_SEAL_XTR}),
    ("naca2414_uiuc", "02", "NACA 2414", "clean", {"geometry": "naca 2414"}),
    ("naca2415_uiuc", "02", "NACA 2415", "clean", {"geometry": "naca 2415"}),
    # Laminar sailplane and model airfoils (free transition unless noted)
    ("sd7003_uiuc", "01", "SD7003", "clean", {"geometry": "tests/data/airfoils/sd7003.dat"}),
    ("fx63137_uiuc", "01", "FX 63-137 (B)", "clean",
     {"geometry": "tests/data/airfoils/fx63137.dat"}),
    ("rg15_uiuc", "01", "RG15 (B)", "clean", {"geometry": "tests/data/airfoils/rg15.dat"}),
    ("sd6060_uiuc", "01", "SD6060", "clean", {"geometry": "tests/data/airfoils/sd6060.dat"}),
    ("naca64a010_uiuc", "01", "NACA 64A010", "clean",
     {"geometry": "tests/data/airfoils/naca64a010.dat"}),
    ("mh32_uiuc", "02", "MH32", "clean", {"geometry": "tests/data/airfoils/mh32.dat"}),
    ("sd7062_uiuc", "03", "SD7062 (B)", "clean", {"geometry": "tests/data/airfoils/sd7062.dat"}),
    ("sd7062_trip_uiuc", "03", "SD7062 (B)",
     'Zig-Zag trip type "C" @ u.s. x/c=2% & l.s. x/c=5% (h = 0.023")',
     {"geometry": "tests/data/airfoils/sd7062.dat", "xtr": "0.02 0.05",
      "note": "zigzag trip; its roughness drag is not part of the computation"}),
    ("sg6043_uiuc", "03", "SG6043", "clean", {"geometry": "tests/data/airfoils/sg6043.dat"}),
    ("sg6043_trip_uiuc", "03", "SG6043",
     'Zigzag trip Type C (h = 0.023") @ 2% u.s. & 5% l.s. (Cm @ 500,000 is incorrect)',
     {"geometry": "tests/data/airfoils/sg6043.dat", "xtr": "0.02 0.05",
      "note": "zigzag trip; its roughness drag is not part of the computation"}),
]
# Lowest Reynolds number kept (below, the bubbles dominate and the data scatter strongly)
UIUC_RE_MIN = 90_000
# Runs with fewer points are repeats of single incidences
UIUC_RUN_MIN = 5
COORDS = {n: n for n in ("e387.dat", "sd7037.dat", "s7012.dat", "sd7003.dat", "fx63137.dat",
                         "rg15.dat", "sd6060.dat", "naca64a010.dat", "mh32.dat", "sd7062.dat",
                         "sg6043.dat")}


def get(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=60) as resp:
        return resp.read()


def uiuc_blocks(text: str):
    """Yield (airfoil, comment, [(re, [(alpha, cl, cd)])]) from a UIUC DRAG file."""
    lines = text.replace("\r\n", "\n").split("\n")
    i = 0
    while i < len(lines):
        if not lines[i].startswith("Airfoil:"):
            i += 1
            continue
        airfoil = lines[i].split(":", 1)[1].strip()
        comment = lines[i + 2].split(":", 1)[1].strip()
        runs = []
        i += 3
        while i < len(lines) and not lines[i].startswith("Airfoil:"):
            if lines[i].startswith("Average Reynolds"):
                re = float(lines[i + 1])
                n = int(lines[i + 3])
                rows = [tuple(float(t) for t in lines[i + 5 + k].split()[:3]) for k in range(n)]
                runs.append((re, rows))
                i += 5 + n
            else:
                i += 1
        yield airfoil, comment, runs


def write_case(name: str, header: dict, rows):
    text = "".join(f"# {k}: {v}\n" for k, v in header.items())
    text += "re,alpha,cl,cd\n"
    for re, a, cl, cd in rows:
        f = lambda v: "" if v is None else f"{v:g}"
        text += f"{re:g},{f(a)},{f(cl)},{f(cd)}\n"
    (OUT / f"{name}.csv").write_text(text)
    print(f"{name}: {len(rows)} points")


def nasa_0012():
    def table(name):
        rows, zone = [], None
        for line in get(TMR + name).decode().splitlines():
            s = line.strip()
            if s.lower().startswith("zone"):
                zone = s.split("=", 1)[1].strip().strip('"')
                continue
            try:
                rows.append((zone, [float(t) for t in s.split()]))
            except ValueError:
                pass
        return rows

    base = {"geometry": "naca 0012", "xtr": "1.0 1.0", "mach": "0.0", "ncrit": "9"}
    # Abbott & von Doenhoff: lift curve and drag polar digitized separately; |alpha| <= 12
    cl = [(6e6, a, c, None) for _, (a, c) in table("0012.abbottdata.cl.dat") if abs(a) <= 12]
    cd = [(6e6, None, c, d) for _, (c, d) in table("0012.abbottdata.cd.dat") if abs(c) <= 1.2]
    write_case("naca0012_abbott", {
        "name": "NACA 0012, Abbott & von Doenhoff (NACA TR 824), free transition",
        "source": "NASA TMR, " + TMR + "0012.abbottdata.cl.dat / .cd.dat (approximate digitizing)",
        **base}, cl + cd)
    lad = [(6e6, a, c, d) for z, (a, c, d) in table("CLCD_Ladson_expdata.dat") if z == "80 grit"]
    write_case("naca0012_ladson", {
        "name": "NACA 0012, Ladson NASA TM 4074, 80-grit trip at 5 % chord",
        "source": "NASA TMR, " + TMR + "CLCD_Ladson_expdata.dat",
        **base, "xtr": "0.05 0.05", "mach": "0.15"}, lad)


def uiuc():
    vols = {}
    for vol in sorted({c[1] for c in UIUC_CASES}):
        vols[vol] = zipfile.ZipFile(io.BytesIO(get(f"{UIUC}volume{vol}.zip")))
    for name, vol, airfoil, comment, extra in UIUC_CASES:
        z = vols[vol]
        drag = z.read(f"volume{vol}/DRAG{vol}.TXT").decode("latin-1")
        runs = next(r for a, c, r in uiuc_blocks(drag) if a == airfoil and c == comment)
        rows = [(re, a, cl, cd) for re, pts in runs
                if re >= UIUC_RE_MIN and len(pts) >= UIUC_RUN_MIN for a, cl, cd in pts]
        header = {
            "name": f"{airfoil}, {comment}",
            "source": f"UIUC LSATs, Summary of Low-Speed Airfoil Data Vol. {int(vol)}, "
                      f"DRAG{vol}.TXT (see UIUC_NOTICE.TXT)",
            "flap": "none", "xtr": "1.0 1.0", "mach": "0.0", "ncrit": "9", **extra,
        }
        write_case(name, header, rows)
    z = vols["03"]
    (OUT / "GPL.TXT").write_bytes(z.read("volume03/GPL.TXT"))
    (OUT / "MANIFEST.TXT").write_bytes(z.read("volume03/MANIFEST.TXT"))
    readme = z.read("volume03/README03.TXT").decode("latin-1").replace("\r\n", "\n")
    (OUT / "UIUC_README03.TXT").write_text(readme)
    notes = readme[readme.index("The airfoil performance data is copyrighted"):].strip()
    if "\n\n" in notes:
        notes = notes[: notes.index("\n\n")]
    (OUT / "UIUC_NOTICE.TXT").write_text(
        "The files *_uiuc.csv contain data of the UIUC Low-Speed Airfoil Tests program\n"
        "(Selig, M.S. et al., Summary of Low-Speed Airfoil Data, Vols. 1-3, SoarTech\n"
        "Publications, Virginia Beach, VA; https://m-selig.ae.illinois.edu/uiuc_lsat.html),\n"
        "reformatted by tools/fetch_measurements.py. Copyright notice of the original data:\n\n"
        + notes + "\n")


def coordinates():
    for remote, local in COORDS.items():
        text = get(COORD + remote).decode("latin-1").replace("\r\n", "\n")
        (AIRFOILS / local).write_text(text)
        print(f"saved {local}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    coordinates()
    nasa_0012()
    uiuc()


if __name__ == "__main__":
    main()
