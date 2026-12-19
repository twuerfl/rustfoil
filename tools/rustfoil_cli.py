"""Small helpers shared by the tools scripts: run the rustfoil CLI and read its output."""

import csv
import io
import json
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
REFERENCE_DIR = ROOT / "tests" / "data"


def run(*args: str) -> str:
    """Run `cargo run --release -- <args>` in the repository and return stdout."""
    cmd = ["cargo", "run", "--quiet", "--release", "--", *args]
    return subprocess.run(cmd, cwd=ROOT, check=True, capture_output=True, text=True).stdout


def polar(naca: str, re: float, a0: float, a1: float, step: float, *extra: str) -> list[dict]:
    out = run(
        "polar", "--naca", naca, "--re", str(re),
        "--alpha-start", str(a0), "--alpha-end", str(a1), "--alpha-step", str(step),
        "--format", "csv", *extra,
    )
    rows = list(csv.DictReader(io.StringIO(out)))
    return [{k: _num(v) for k, v in r.items()} for r in rows]


def point(naca: str, re: float, alpha: float, *extra: str) -> dict:
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "point.json"
        run("point", "--naca", naca, "--re", str(re), "--alpha", str(alpha), "-o", str(path), *extra)
        return json.loads(path.read_text())


def geometry(naca: str, *extra: str) -> tuple[list[float], list[float]]:
    lines = run("geometry", "--naca", naca, *extra).splitlines()[1:]
    pts = [tuple(map(float, ln.split())) for ln in lines if ln.strip()]
    return [p[0] for p in pts], [p[1] for p in pts]


def xfoil_reference(naca: str, re: int) -> list[dict] | None:
    """XFOIL polar downloaded by fetch_xfoil_reference.py (None if not present)."""
    path = REFERENCE_DIR / f"xfoil_{naca}_re{re}.csv"
    if not path.exists():
        return None
    lines = path.read_text().splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith("Alpha,"))
    rows = csv.DictReader(io.StringIO("\n".join(lines[start:])))
    return [{k: _num(v) for k, v in r.items()} for r in rows]


def _num(v: str):
    try:
        return float(v)
    except ValueError:
        return v
