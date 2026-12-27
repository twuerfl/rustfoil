# /// script
# dependencies = ["numpy"]
# ///
"""Independent inviscid check of multi-element coordinate files.

Panel method after Hess & Smith (Prog. Aero. Sci. 8, 1967): constant source strength per
panel, one vortex strength per element, zero normal velocity at the panel midpoints. It
shares neither formulation (streamfunction, linear vortices) nor paneling with rustfoil:
the panels are the file's own, each divided into `--divide` parts.

    uv run tools/hess_smith.py tests/data/multi/measured/gaw1_29flap_d20.dat --alpha 0 10
    uv run tools/hess_smith.py ... --fair 0 0.70   # element 0: lower surface aft of x = 0.70
                                                   # replaced by a straight line (faired cove)
"""

import argparse

import numpy as np


def load(path):
    elements = [[]]
    lines = [l for l in open(path).read().splitlines() if not l.startswith("#")]
    for line in lines[1:]:  # the first one is the name
        t = line.split()
        if len(t) < 2:
            continue
        if t[0].startswith("999"):
            elements.append([])
        else:
            elements[-1].append((float(t[0]), float(t[1])))
    return [open_base(np.array(e)) for e in elements if e]


def open_base(points):
    """Closed contour that includes a blunt base as its last segment: without the base, so that
    the Kutta condition acts at both of its corners."""
    a, b, c, d = points[-3], points[-2], points[0], points[1]
    if np.hypot(*(points[-1] - c)) > 1e-9:
        return points

    def turn(u, v):
        return np.degrees(abs(np.arctan2(u[0] * v[1] - u[1] * v[0], u @ v)))

    blunt = turn(b - a, c - b) > 45 and 30 < turn(c - b, d - c) < 150
    return points[:-1] if blunt else points


def divide(points, m):
    a, b = points[:-1], points[1:]
    f = np.arange(m)[None, :, None] / m
    return np.vstack([(a[:, None] + (b - a)[:, None] * f).reshape(-1, 2), points[-1:]])


def fair(points, x0):
    le = np.argmin(points[:, 0])
    keep = np.array([p for i, p in enumerate(points) if i <= le or p[0] <= x0])
    line = keep[-1] + (points[-1] - keep[-1]) * (np.arange(1, 16) / 15)[:, None]
    return np.vstack([keep, line])


def lift(elements, alpha):
    """Lift per element from the pressures (reference chord 1)."""
    p1 = np.vstack([e[:-1] for e in elements])
    p2 = np.vstack([e[1:] for e in elements])
    own = np.concatenate([np.full(len(e) - 1, k) for k, e in enumerate(elements)])
    n, k_el = len(p1), len(elements)
    length = np.hypot(*(p2 - p1).T)
    t = (p2 - p1) / length[:, None]
    nor = np.c_[t[:, 1], -t[:, 0]]  # outward for counter-clockwise contours
    r = 0.5 * (p1 + p2)[:, None] - p1[None]
    x, y = (r * t[None]).sum(2), (r * nor[None]).sum(2)
    log = np.log(np.hypot(x, y) / np.hypot(x - length, y)) / (2 * np.pi)
    ang = np.arctan2(y * length, y * y + x * (x - length)) / (2 * np.pi)
    ang[np.arange(n), np.arange(n)] = 0.5
    source = log[..., None] * t[None] + ang[..., None] * nor[None]
    vortex = ang[..., None] * t[None] - log[..., None] * nor[None]
    # One vortex strength per element
    vortex = np.stack([vortex[:, own == k].sum(1) for k in range(k_el)], 1)
    v = np.concatenate([source, vortex], 1)
    u = np.array([np.cos(alpha), np.sin(alpha)])
    a = np.einsum("ijk,ik->ij", v, nor)
    tangential = np.einsum("ijk,ik->ij", v, t)
    kutta, rhs = [], []
    for k in range(k_el):
        i = np.where(own == k)[0][[0, -1]]
        kutta.append(tangential[i].sum(0))
        rhs.append(-(t[i] @ u).sum())
    strengths = np.linalg.solve(np.vstack([a, kutta]), np.concatenate([-nor @ u, rhs]))
    cp = 1 - (tangential @ strengths + t @ u) ** 2
    force = -(cp * length)[:, None] * nor @ np.array([-np.sin(alpha), np.cos(alpha)])
    return np.array([force[own == k].sum() for k in range(k_el)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--alpha", type=float, nargs="+", default=[0.0])
    ap.add_argument("--divide", type=int, default=6)
    ap.add_argument("--fair", nargs=2, metavar=("ELEMENT", "X"))
    args = ap.parse_args()
    for path in args.files:
        elements = load(path)
        if args.fair:
            k = int(args.fair[0])
            elements[k] = fair(elements[k], float(args.fair[1]))
        elements = [divide(e, args.divide) for e in elements]
        for alpha in args.alpha:
            cl = lift(elements, np.radians(alpha))
            per = " ".join(f"{c:.3f}" for c in cl)
            print(f"{path.split('/')[-1]} alpha {alpha:5.2f} CL {cl.sum():.3f} ({per})")


if __name__ == "__main__":
    main()
