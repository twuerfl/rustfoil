#!/usr/bin/env python3
"""Exact Falkner-Skan similarity solutions and the laminar closure quantities derived from
them (H*, Re_theta Cf/2, Re_theta 2CD/H* as functions of H), compared with the laminar
closure used by rustfoil (Drela & Giles 1987).

    python3 tools/falkner_skan.py
"""

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import brentq

ETA_MAX = 12.0


def shoot(fpp0: float, beta: float):
    """Integrate f''' + f f'' + beta (1 - f'^2) = 0 from the wall with f''(0) = fpp0."""

    def rhs(_, y):
        f, fp, fpp = y
        return [fp, fpp, -f * fpp - beta * (1.0 - fp * fp)]

    def diverged(_, y):
        return abs(y[1] - 0.5) - 1.0

    diverged.terminal = True
    eta = np.linspace(0.0, ETA_MAX, 2401)
    return solve_ivp(
        rhs, (0.0, ETA_MAX), [0.0, 0.0, fpp0], t_eval=eta, events=diverged, rtol=1e-10, atol=1e-12
    )


def solution(beta: float):
    """Attached-branch solution: bisection on the wall shear between profiles that fall back
    (f' < -0.5) and profiles that overshoot (f' > 1.5)."""

    def overshoots(fpp0):
        sol = shoot(fpp0, beta)
        return sol.y[1][-1] > 1.0

    lo, hi = 1e-8, 2.0
    if overshoots(lo) or not overshoots(hi):
        return None
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if overshoots(mid):
            hi = mid
        else:
            lo = mid
    return shoot(0.5 * (lo + hi), beta)


def closure_quantities(sol):
    eta, fp, fpp = sol.t, sol.y[1], sol.y[2]
    dstar = trapezoid(1.0 - fp, eta)
    theta = trapezoid(fp * (1.0 - fp), eta)
    thetas = trapezoid(fp * (1.0 - fp * fp), eta)
    diss = trapezoid(fpp * fpp, eta)
    h = dstar / theta
    hs = thetas / theta
    cf_half = fpp[0] * theta  # Re_theta Cf / 2
    d2 = 2.0 * diss * theta / hs  # Re_theta 2 CD / H*
    return h, hs, cf_half, d2


def rustfoil_closure(h):
    hs = 1.515 + (0.076 if h < 4 else 0.040) * (4.0 - h) ** 2 / h
    cf_half = -0.067 + 0.01977 * (7.4 - h) ** 2 / (h - 1.0)
    d2 = 0.207 + 0.00205 * (4.0 - h) ** 5.5 if h < 4 else 0.207
    return hs, cf_half, d2


def main() -> None:
    print("  beta |    H   |  H* FS   DG   | Re Cf/2 FS   DG  | Re 2CD/H* FS  DG")
    for beta in [1.0, 0.6, 0.3, 0.1, 0.0, -0.05, -0.1, -0.14, -0.17, -0.19, -0.198]:
        sol = solution(beta)
        if sol is None:
            print(f" {beta:5.3f} | no solution")
            continue
        h, hs, cf, d2 = closure_quantities(sol)
        hs_r, cf_r, d2_r = rustfoil_closure(h)
        print(f" {beta:6.3f} | {h:6.3f} | {hs:.4f} {hs_r:.4f} | {cf:.4f} {cf_r:.4f} | {d2:.4f} {d2_r:.4f}")


if __name__ == "__main__":
    main()
