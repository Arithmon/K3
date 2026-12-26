"""Reconstruct the radicands by linear algebra and check a table using SymPy only."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
from itertools import combinations
from math import prod
from pathlib import Path

from sympy import Matrix, Poly, Rational, symbols

T = symbols("t")
MU = (1, 2, 3, 5, 7, 11)
INDICES = range(6)
GRID = 65536
HEADER = "S,g,denominator,last_safe_m,first_zero_disk_m,roots_at_first".split(",")


def positive(p):
    # A polynomial positive at both ends can still vanish at a double root.
    return p.eval(-1) > 0 and p.eval(1) > 0 and p.count_roots(-1, 1) == 0


def face_clear(b, c, r):
    # x = 1 + r exp(i theta), t = cos(theta), y^2 = w.
    x = Poly(1 + r*T, T, domain="QQ")
    z = Poly(r*r*(1-T*T), T, domain="QQ")
    u = (x*x - z)*(-b/c) + (b+c-1)/c
    h = u*u + x*x*z*(4*b*b/(c*c))
    n = h - u*2 + (1-r*r)**2
    return ((r <= 1 or positive(h - (r*r-1)**2))
            and positive(n) and positive(n*n - h*(4*r**4)))


def check(raw):
    rows = csv.reader(StringIO(raw.decode("utf-8")), strict=True)
    if next(rows, []) != HEADER:
        raise ValueError("Invalid column names")
    keys = [(s, g) for s in combinations(INDICES, 3) for g in INDICES if g not in s]
    weights = [Rational(1, prod(a-b for b in MU if b != a)) for a in MU]
    matrix = Matrix(3, 6, lambda i, j: weights[j]*MU[j]**i)
    if matrix * Matrix.ones(6, 1) != Matrix.zeros(3, 1):
        raise ValueError("Base point fails the moment equations")
    for (s, g), row in zip(keys, rows, strict=True):
        if len(row) != 6 or row[:3] != ["-".join(map(str, s)), str(g), str(GRID)]:
            raise ValueError(f"Incorrect chart or denominator at {s}, {g}")
        lo, hi = map(int, row[3:5])
        if not (0 <= lo < hi <= 2*GRID and hi == lo+1):
            raise ValueError("Expected consecutive brackets within the study range")
        free = [j for j in INDICES if j not in s and j != g]
        coefficients = -matrix[:, list(s)].inv()*matrix[:, free+[g]]
        hits = []
        for i, (b, c, a) in zip(s, coefficients.tolist(), strict=True):
            if a*b*c == 0 or a+b+c != 1:
                raise ValueError("Degenerate normalized radicand")
            for m in (lo, hi):
                r = Rational(m, GRID)
                clear = (face_clear(b, c, r), face_clear(c, b, r))
                if not all(clear):
                    if m == lo:
                        raise ValueError(f"Unsafe lower endpoint at {s}, {g}, {i}")
                    hits.append(i)
        if not hits or row[5] != "-".join(map(str, hits)):
            raise ValueError(f"Incorrect upper endpoint or solved indices at {s}, {g}")
    print(f"Verified 60 brackets, 180 radicands and 720 face tests. CSV SHA-256 {sha256(raw).hexdigest()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    check(parser.parse_args().table.read_bytes())
