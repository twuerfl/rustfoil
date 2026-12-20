#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib"]
# ///
"""Multi-element figure: Williams two-element test cases (ARC R&M 3717), rustfoil against
the exact conformal-mapping solution (geometry, Cp per element, lift per element).

    uv run tools/plot_multi.py                         # -> docs/multi_element.png
"""

import argparse
import pathlib
import tempfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import rustfoil_cli as rf  # noqa: E402

DATA = rf.ROOT / "tests" / "data" / "multi"
CASES = {"a": "A: Klappe 30°", "b": "B: Klappe 10°"}
# Exact lift per element (main, flap) from Tables 2 and 3 of the report
EXACT_CL = {
    "a": {0.0: (2.9065, 0.8302), 10.0: (4.3758, 0.7622)},
    "b": {0.0: (1.6915, 0.3366), 10.0: (3.1617, 0.3814)},
}
ELEMENT = ["Hauptflügel", "Klappe"]


def read_elements(path: pathlib.Path, ncol: int) -> list[list[tuple[float, ...]]]:
    """Element blocks of a coordinate / Cp file (separator 999, '#' comments, name line)."""
    blocks: list[list[tuple[float, ...]]] = [[]]
    for line in path.read_text().splitlines():
        tok = line.split()
        if not tok or line.startswith("#"):
            continue
        try:
            v = tuple(float(t) for t in tok[:ncol])
        except ValueError:
            continue
        if v[0] == 999.0:
            blocks.append([])
        else:
            blocks[-1].append(v)
    return [b for b in blocks if b]


def rustfoil_multi(case: str, alphas: list[float]) -> tuple[list[list[float]], dict]:
    """Lift table (alpha, CL, CM, CL per element) and Cp of the last alpha."""
    with tempfile.TemporaryDirectory() as tmp:
        cp_path = pathlib.Path(tmp) / "cp.txt"
        out = rf.run(
            "multi", "--dat", str(DATA / f"williams_{case}.dat"), "--chord", "1",
            "--panels", "480", "-a", ",".join(str(a) for a in alphas), "--cp", str(cp_path),
        )
        cp: dict[int, list[tuple[float, float, float]]] = {}
        for line in cp_path.read_text().splitlines():
            if line.startswith("#"):
                continue
            k, x, y, c = line.split()
            cp.setdefault(int(k), []).append((float(x), float(y), float(c)))
    rows = []
    for line in out.splitlines():
        tok = line.split()
        try:
            rows.append([float(t) for t in tok])
        except ValueError:
            continue
    return rows, cp


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("-o", "--output", default=str(rf.ROOT / "docs" / "multi_element.png"))
    args = parser.parse_args()

    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    fig.suptitle("rustfoil – Mehrelement-Profile (reibungsfrei) gegen die exakte Lösung von "
                 "Williams (ARC R&M 3717)", fontsize=13)

    # Geometry of both configurations
    a = ax[0, 0]
    for (case, label), dy, color in zip(CASES.items(), (0.0, -0.45), ("C0", "C3")):
        for k, el in enumerate(read_elements(DATA / f"williams_{case}.dat", 2)):
            x = [p[0] for p in el] + [el[0][0]]
            y = [p[1] + dy for p in el] + [el[0][1] + dy]
            a.fill(x, y, color=color, alpha=0.25 if k else 0.15)
            a.plot(x, y, color=color, lw=1.2, label=label if k == 0 else None)
    a.set_aspect("equal")
    a.set_xlabel("x/c")
    a.set_title("Geometrie (B um 0,45 c nach unten versetzt)")
    a.legend(loc="upper right", fontsize=9)
    a.grid(alpha=0.3)

    # Cp at alpha = 0 for both configurations, and the lift curves
    lift = {}
    for (case, label), a in zip(CASES.items(), (ax[0, 1], ax[1, 0])):
        alphas = [-4.0, -2.0, 0.0, 2.0, 4.0, 6.0, 8.0, 10.0]
        rows, _ = rustfoil_multi(case, alphas)
        lift[case] = rows
        _, cp = rustfoil_multi(case, [0.0])
        exact = read_elements(DATA / f"williams_{case}_cp.txt", 3)
        for k, color in ((0, "k"), (1, "C3")):
            pts = cp[k] + [cp[k][0]]
            a.plot([p[0] for p in pts], [p[2] for p in pts], "-", color=color, lw=1.1,
                   label=f"rustfoil, {ELEMENT[k]}")
            a.plot([p[0] for p in exact[k]], [p[2] for p in exact[k]], "o", color=color,
                   mfc="none", ms=4, label=f"exakt, {ELEMENT[k]}")
        a.invert_yaxis()
        a.set_xlabel("x/c")
        a.set_ylabel("Cp")
        a.set_title(f"Druckverteilung, Konfiguration {label}, α = 0°")
        a.legend(fontsize=8, loc="upper right")
        a.grid(alpha=0.3)

    # Lift per element against alpha
    a = ax[1, 1]
    for (case, label), marker, ls in zip(CASES.items(), ("o", "s"), ("-", "-.")):
        rows = lift[case]
        al = [r[0] for r in rows]
        ex = EXACT_CL[case]
        for k, color in ((0, "k"), (1, "C3")):
            a.plot(al, [r[3 + k] for r in rows], ls, color=color, lw=1.1,
                   label=f"{label[:1]}, {ELEMENT[k]}")
            a.plot(list(ex), [v[k] for v in ex.values()], marker, color=color, mfc="none", ms=7)
        a.plot(al, [r[1] for r in rows], ls, color="C0", lw=1.6, label=f"{label[:1]}, gesamt")
        a.plot(list(ex), [sum(v) for v in ex.values()], marker, color="C0", mfc="none", ms=7)
    a.plot([], [], "ko", mfc="none", label="exakt A (Tab. 2, 3)")
    a.plot([], [], "ks", mfc="none", label="exakt B")
    a.set_xlabel("α [°]")
    a.set_ylabel("CL (Bezugstiefe Hauptflügel)")
    a.set_title("Auftrieb je Element")
    a.legend(fontsize=8, ncol=2)
    a.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(args.output, dpi=110)
    print(f"written {args.output}")


if __name__ == "__main__":
    main()
