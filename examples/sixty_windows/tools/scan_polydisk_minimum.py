"""Floating-point scan of each closed polydisk, without the two-face reduction.

For every chart, radicand and bracket endpoint this script minimises

    g(x) = min over y with y^2 = w(x) of |y - 1|,   w(x) = (b + c - 1 - b x^2) / c,

over the whole closed disk |x - 1| <= r, on a polar grid followed by local
refinement. The radicand R = (1 - b - c) + b x^2 + c y^2 has a zero in the
closed polydisk exactly when the minimum of g is at most r.

This is a numerical corroboration in binary64 arithmetic. It proves nothing.
Its purpose is to test the one assumption shared by the exact checkers: it
uses neither the reduction to the two faces nor the polynomial criterion on a
face. Requires numpy.
"""
import argparse
import csv
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path

import numpy as np

MU = (1, 2, 3, 5, 7, 11)
GRID = 65536
# Two charts have a zero exactly on the boundary at r = 1/2, where the margin
# is zero up to rounding. Safe endpoints sit above this tolerance by a wide factor.
TOLERANCE = 1e-12
WEIGHTS = [Fraction(1, prod(a - b for b in MU if b != a)) for a in MU]


def coefficients(solved, gauge, i):
    """Lagrange coefficients of the two free squared coordinates in radicand i."""
    free = [j for j in range(6) if j not in solved and j != gauge]
    return [-WEIGHTS[j] / WEIGHTS[i]
            * prod(Fraction(MU[j] - MU[k], MU[i] - MU[k]) for k in solved if k != i)
            for j in free]


def minimum_distance(b, c, r, radial=260, angular=1440, rounds=6):
    rho = np.linspace(0.0, r, radial)[:, None]
    theta = np.linspace(0.0, 2.0 * np.pi, angular, endpoint=False)[None, :]
    best = np.inf
    for _ in range(rounds):
        x = 1.0 + rho * np.exp(1j * theta)
        y = np.sqrt(((b + c - 1.0) - b * x * x) / c)
        g = np.minimum(abs(y - 1.0), abs(y + 1.0))
        k = np.unravel_index(np.argmin(g), g.shape)
        best = min(best, float(g[k]))
        rho0, theta0 = rho[k[0], 0], theta[0, k[1]]
        drho = 2.0 * (rho[1, 0] - rho[0, 0])
        dtheta = 2.0 * (theta[0, 1] - theta[0, 0])
        rho = np.clip(np.linspace(rho0 - drho, rho0 + drho, 201), 0.0, r)[:, None]
        theta = np.linspace(theta0 - dtheta, theta0 + dtheta, 401)[None, :]
    return best


def scan(path):
    if any(sum(Fraction(m) ** k * w for m, w in zip(MU, WEIGHTS)) for k in range(3)):
        raise ValueError("Base point fails the moment equations")
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    expected = [(s, g) for s in combinations(range(6), 3) for g in range(6) if g not in s]
    if len(rows) != len(expected):
        raise ValueError("Expected 60 charts")
    safe_margin, zero_margin = np.inf, -np.inf
    for (solved, gauge), row in zip(expected, rows):
        if row["S"] != "-".join(map(str, solved)) or int(row["g"]) != gauge:
            raise ValueError(f"Unexpected chart order at {solved}, {gauge}")
        lo, hi = int(row["last_safe_m"]), int(row["first_zero_disk_m"])
        hits = []
        for i in solved:
            exact = coefficients(solved, gauge, i)
            if 1 - sum(exact) == 0:
                raise ValueError("Zero gauge coefficient")
            b, c = map(float, exact)
            margin = minimum_distance(b, c, lo / GRID) - lo / GRID
            if margin <= TOLERANCE:
                raise ValueError(f"Scan finds a zero at the safe endpoint of {solved}, {gauge}, {i}")
            safe_margin = min(safe_margin, margin)
            margin = minimum_distance(b, c, hi / GRID) - hi / GRID
            if margin <= TOLERANCE:
                hits.append((i, margin))
        if "-".join(str(i) for i, _ in hits) != row["roots_at_first"]:
            raise ValueError(f"Scan disagrees with the table at {solved}, {gauge}")
        zero_margin = max(zero_margin, max(m for _, m in hits))
    print(f"Scan agrees with the table on 60 charts (numerical corroboration only). "
          f"Smallest margin at a safe endpoint {safe_margin:.3e}, "
          f"largest at a failing endpoint {zero_margin:.3e}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("table", type=Path)
    scan(parser.parse_args().table)
