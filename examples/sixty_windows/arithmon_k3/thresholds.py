"""Real-part bounds and exact polydisk brackets by Sturm chains and Bernstein subdivision."""
from __future__ import annotations

import csv
from fractions import Fraction as F
from functools import lru_cache
import io
from itertools import combinations
import math

from .experiments import GRID_DENOMINATOR, MU, require, weights

THRESHOLDS_VERSION = "real_part_bounds"
POLYDISK_VERSION = "polydisk_radii"
REAL_PART_JSON_SHA256 = "29a7cc7742bd2be4208e3486d014a13861407c24e5f92be0da2fe4baf00e2766"
REAL_PART_CSV_SHA256 = "f525ec27b1c197e5adad705b8994f740bd7f730f439fe2b0b689a3aa1ba440c4"
EXPECTED_POLYDISK_CSV_SHA256 = "84d022336a525faf45187144d9f5d5cb59d73dec657da3ea51bc6d010b37fa6b"


def _coeff_lagrange(S: tuple[int, int, int], i: int, j: int, w: list[F]) -> F:
    """Normalized radicand coefficient b_ij via Lagrange interpolation."""
    return -(w[j] / w[i]) * math.prod(F(MU[j] - MU[k], MU[i] - MU[k]) for k in S if k != i)


def _coeff_reduced(S: tuple[int, int, int], g: int, i: int, j: int, other_free: int) -> F:
    """Independent reduced formula obtained by cancelling P'(mu) factors against Lagrange products."""
    return F((MU[i] - MU[g]) * (MU[i] - MU[other_free]), (MU[j] - MU[g]) * (MU[j] - MU[other_free]))


def _last_passing(test, cap: int) -> int:
    lo, hi = 0, cap + 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if test(F(mid, GRID_DENOMINATOR)):
            lo = mid
        else:
            hi = mid
    return lo


# ---------------------------------------------------------------------------
# real_part_bounds (Real-part historical — preserved unchanged)
# ---------------------------------------------------------------------------

def compute_real_part_bounds() -> dict:
    """Compute and independently cross-check all 60 Real-part branch thresholds up to r = 1/2."""
    w = weights()
    D = GRID_DENOMINATOR
    rows: list[dict] = []
    exact_boundary_hits = 0

    for S in combinations(range(6), 3):
        others = [j for j in range(6) if j not in S]
        for g in others:
            free = [j for j in others if j != g]
            a, b_idx = free
            B: dict[int, tuple[F, F]] = {}
            bounds_int: list[tuple[int, int, int]] = []
            for i in S:
                b_a = _coeff_lagrange(S, i, a, w)
                b_b = _coeff_lagrange(S, i, b_idx, w)
                b_g = _coeff_lagrange(S, i, g, w)
                require(b_a + b_b + b_g == 1, f"Vandermonde reconstruction failed for {S}, g={g}, i={i}")

                u_red = _coeff_reduced(S, g, i, a, b_idx)
                v_red = _coeff_reduced(S, g, i, b_idx, a)
                require(b_a == u_red and b_b == v_red, f"Reduced coefficient mismatch for {S}, g={g}, i={i}")
                require(b_a != 0 and b_b != 0, f"Unexpected zero coefficient for {S}, g={g}, i={i}")
                B[i] = (b_a, b_b)

                q = math.lcm(u_red.denominator, v_red.denominator)
                bounds_int.append((q * D * D, 2 * D * int((abs(u_red) + abs(v_red)) * q), int((u_red + v_red) * q)))

            C = max(abs(u) + abs(v) for u, v in B.values())
            tri_m = _last_passing(lambda r: C * r * (2 + r) < 1, D)

            def tri_int(m: int) -> int:
                return min(2 * D * ww - cc * m * (2 * D + m) for ww, cc, _ in bounds_int)

            require(tri_int(tri_m) > 0 >= tri_int(tri_m + 1), f"Independent triangle endpoint check failed for {S}, g={g}")

            def val_i(i: int, r: F) -> F:
                u, v = B[i]
                return 1 - 2 * r * (abs(u) + abs(v)) + r * r * (u + v)

            def min_re(r: F) -> F:
                return min(val_i(i, r) for i in S)

            new_m = _last_passing(lambda r: min_re(r) > 0, D // 2)
            exact = new_m < D // 2

            if exact:
                first_zero = new_m + 1
                r_fail = F(first_zero, D)
                root_i = min(S, key=lambda i: val_i(i, r_fail))
                u_r, v_r = B[root_i]
                d_witness = (-r_fail if u_r > 0 else r_fail, -r_fail if v_r > 0 else r_fail)
                end_val = 1 + u_r * (2 * d_witness[0] + d_witness[0] ** 2) + v_r * (2 * d_witness[1] + d_witness[1] ** 2)
                require(
                    min_re(F(new_m, D)) > 0 and end_val == min_re(r_fail) <= 0 and tri_m <= new_m,
                    f"Real witness check failed for {S}, g={g}",
                )
                require(
                    all(ww - cc * new_m + tt * new_m * new_m > 0 for ww, cc, tt in bounds_int),
                    f"Integer positivity check failed at m={new_m} for {S}, g={g}",
                )
                ww_r, cc_r, tt_r = bounds_int[S.index(root_i)]
                require(
                    ww_r - cc_r * first_zero + tt_r * first_zero * first_zero <= 0,
                    f"Integer failure witness check failed at m={first_zero} for {S}, g={g}",
                )
                if end_val == 0:
                    exact_boundary_hits += 1
                certified_m = new_m
                status = "exact_grid"
                first_disk_with_zero_m: int | None = first_zero
                witness_root: int | None = root_i
            else:
                require(
                    all(ww - cc * (D // 2) + tt * (D // 2) * (D // 2) > 0 for ww, cc, tt in bounds_int),
                    f"Integer lower_bound check at r=1/2 failed for {S}, g={g}",
                )
                certified_m = max(D // 2, tri_m)
                status = "lower_bound"
                first_disk_with_zero_m = None
                witness_root = None

            gain_steps = certified_m - tri_m
            require(gain_steps >= 0, f"Negative gain steps for {S}, g={g}")
            rows.append({
                "S": list(S),
                "S_key": "-".join(map(str, S)),
                "g": g,
                "free": free,
                "denominator": D,
                "triangle_m": tri_m,
                "certified_m": certified_m,
                "gain_steps": gain_steps,
                "status": status,
                "first_disk_with_zero_m": first_disk_with_zero_m,
                "root": witness_root,
                "coefficients": {str(i): [str(B[i][0]), str(B[i][1])] for i in S},
                "C_per_root": {str(i): str(abs(B[i][0]) + abs(B[i][1])) for i in S},
                "T_per_root": {str(i): str(B[i][0] + B[i][1]) for i in S},
            })

    require(len(rows) == 60, "Expected 60 threshold rows")
    exact_count = sum(1 for r in rows if r["status"] == "exact_grid")
    lb_count = sum(1 for r in rows if r["status"] == "lower_bound")
    improved_count = sum(1 for r in rows if r["gain_steps"] > 0)
    require(exact_count == 54 and lb_count == 6 and improved_count == 58, "Unexpected threshold summary counts")

    return {
        "version": THRESHOLDS_VERSION,
        "grid_denominator": D,
        "chart_count": len(rows),
        "exact_grid_count": exact_count,
        "lower_bound_count": lb_count,
        "improved_count": improved_count,
        "exact_boundary_zero_count_at_half": exact_boundary_hits,
        "scope_note": (
            "Local branch-continuation thresholds at one exact squared point w_j=1/P'(mu_j) in relative "
            "chart coordinates up to r=1/2. Does not alter the published atlas coverage certificate or estimate geodesic distances."
        ),
        "rows": rows,
    }


def real_part_bounds_csv(rows: list[dict]) -> str:
    """Emit the exact canonical Real-part CSV format matching thresholds.csv byte-for-byte."""
    buf = io.StringIO()
    fieldnames = [
        "S",
        "g",
        "denominator",
        "triangle_m",
        "certified_m",
        "gain_steps",
        "status",
        "first_disk_with_zero_m",
        "root",
    ]
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({
            "S": r["S_key"],
            "g": r["g"],
            "denominator": r["denominator"],
            "triangle_m": r["triangle_m"],
            "certified_m": r["certified_m"],
            "gain_steps": r["gain_steps"],
            "status": r["status"],
            "first_disk_with_zero_m": "" if r["first_disk_with_zero_m"] is None else r["first_disk_with_zero_m"],
            "root": "" if r["root"] is None else r["root"],
        })
    return buf.getvalue()


def inspect_chart_thresholds(S: tuple[int, int, int] | list[int], g: int, data: dict | None = None) -> dict:
    """Return the exact Real-part threshold record for a user-selected chart (S, g)."""
    S_sorted = sorted(int(x) for x in S)
    g_int = int(g)
    payload = data if data is not None else compute_real_part_bounds()
    for row in payload["rows"]:
        if row["S"] == S_sorted and row["g"] == g_int:
            return row
    raise ValueError(f"Chart S={S_sorted}, g={g_int} not found")


# ---------------------------------------------------------------------------
# polydisk_radii (Polydisk exact 60 charts via Sturm + Bernstein cross-check)
# ---------------------------------------------------------------------------

def _poly_trim(p: list[F]) -> list[F]:
    while p and not p[-1]:
        p.pop()
    return p


def _poly_add(*terms: list[F]) -> list[F]:
    n = max((len(t) for t in terms), default=0)
    out = [F(0)] * n
    for p in terms:
        for i, v in enumerate(p):
            out[i] += v
    return _poly_trim(out)


def _poly_mul(p: list[F], q: list[F]) -> list[F]:
    if not p or not q:
        return []
    out = [F(0)] * (len(p) + len(q))
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return _poly_trim(out)


def _poly_scale(s: F, p: list[F]) -> list[F]:
    return _poly_trim([s * x for x in p])


def _poly_eval(p: list[F], t: F) -> F:
    return sum((x * (t ** i) for i, x in enumerate(p)), F(0))


def root_closed_sturm(p: list[F]) -> bool:
    """Return True iff rational polynomial p (ascending powers) has a real root in [-1, 1]."""
    poly = _poly_trim([F(x) for x in p])
    if not _poly_eval(poly, F(-1)) or not _poly_eval(poly, F(1)):
        return True
    chain = [poly]
    q = [F(i) * poly[i] for i in range(1, len(poly))]
    while q:
        chain.append(q)
        rem = poly[:]
        while len(rem) >= len(q):
            fac = rem[-1] / q[-1]
            k = len(rem) - len(q)
            for i, y in enumerate(q):
                rem[i + k] -= fac * y
            _poly_trim(rem)
        poly, q = q, _poly_scale(F(-1), rem)

    def changes(t: F) -> int:
        signs = [v > 0 for h in chain if (v := _poly_eval(h, t))]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return changes(F(-1)) > changes(F(1))


def edge_hits_sturm(b: F, c: F, r: F) -> bool:
    """Return True iff R = 1 + b(x^2-1) + c(y^2-1) has a zero on face |x-1|=r with |y-1|<=r (Sturm)."""
    require(b != 0 and c != 0 and r > 0, "b, c must be nonzero and r > 0")
    A = (b + c - 1) / c
    B = -b / c
    u = [F(1) - r * r, F(2) * r, F(2) * r * r]
    v = [F(1) + r * r, F(2) * r]
    re = _poly_add([A], _poly_scale(B, u))
    H = _poly_add([A * A], _poly_scale(F(2) * A * B, u), _poly_scale(B * B, _poly_mul(v, v)))
    N = _poly_add(H, [(F(1) - r * r) ** 2], _poly_scale(F(-2), re))
    if r > 1:
        L = _poly_add(H, [-((r * r - F(1)) ** 2)])
        if _poly_eval(L, F(-1)) <= 0 or root_closed_sturm(L):
            return True
    P = _poly_add(_poly_mul(N, N), _poly_scale(F(-4) * (r ** 4), H))
    return any(_poly_eval(poly, F(-1)) <= 0 or root_closed_sturm(poly) for poly in (N, P))


def positive_bernstein(values: list[F]) -> bool:
    """Independent degree-<=4 positivity test on [-1, 1] via 5-point interpolation and Bernstein subdivision."""
    a = list(values)
    dif: list[F] = []
    while a:
        dif.append(a[0])
        a = [y - x for x, y in zip(a, a[1:])]
    p = [F(0)] * 5
    basis = [F(1)]
    for j, d in enumerate(dif):
        for i, bv in enumerate(basis):
            p[i] += bv * d
        basis = [(F(4) * x - F(j) * y) / F(j + 1) for x, y in zip([F(0)] + basis, basis + [F(0)])]
    coeff = [sum((p[j] * F(math.comb(k, j), math.comb(4, j)) for j in range(k + 1)), F(0)) for k in range(5)]

    def test(b_vec: list[F], depth: int) -> bool:
        if min(b_vec) > 0:
            return True
        if b_vec[0] <= 0 or b_vec[-1] <= 0:
            return False
        if depth == 0:
            raise ArithmeticError("Inconclusive Bernstein subdivision")
        left: list[F] = []
        right: list[F] = []
        cur = b_vec
        while cur:
            left.append(cur[0])
            right.append(cur[-1])
            cur = [(u_v + v_v) / F(2) for u_v, v_v in zip(cur, cur[1:])]
        return test(left, depth - 1) and test(right[::-1], depth - 1)

    return test(coeff, 64)


def edge_clear_bernstein(b: F, c: F, r: F) -> bool:
    """Return True iff face |x-1|=r with |y-1|<=r has NO zero of R=1+b(x^2-1)+c(y^2-1) (Bernstein)."""
    require(b != 0 and c != 0 and r > 0, "b, c must be nonzero and r > 0")
    samples = []
    for j in range(-2, 3):
        t = F(j, 2)
        u = F(1) + r * t
        v2 = r * r * (F(1) - t * t)
        real = F(1) - (F(1) + b * (u * u - v2 - F(1))) / c
        imag2 = F(4) * b * b * u * u * v2 / (c * c)
        h = real * real + imag2
        n = h + (F(1) - r * r) ** 2 - F(2) * real
        row = [n, n * n - F(4) * (r ** 4) * h]
        if r > 1:
            row.append(h - (r * r - F(1)) ** 2)
        samples.append(row)
    return all(positive_bernstein(list(vals)) for vals in zip(*samples))


@lru_cache(maxsize=None)
def polydisk_has_zero_sturm(b: F, c: F, m: int) -> bool:
    """Polydisk zero existence at r = m/65536 (union of both faces; monotone in m)."""
    r = F(m, GRID_DENOMINATOR)
    return edge_hits_sturm(b, c, r) or edge_hits_sturm(c, b, r)


def polydisk_has_zero_bernstein(b: F, c: F, m: int) -> bool:
    """Independent Bernstein check of polydisk zero existence at r = m/65536."""
    r = F(m, GRID_DENOMINATOR)
    return not (edge_clear_bernstein(b, c, r) and edge_clear_bernstein(c, b, r))


def compute_polydisk_radii(*, real_part_data: dict | None = None) -> dict:
    """Solve all 60 charts on grid 1/65536 (extended past r=1 if needed), cross-checked by Sturm and Bernstein."""
    v1 = real_part_data if real_part_data is not None else compute_real_part_bounds()
    real_part_by_key = {(tuple(r["S"]), r["g"]): r for r in v1["rows"]}
    w = weights()
    D = GRID_DENOMINATOR
    rows: list[dict] = []
    gauge_checked = 0
    real_part_exact_matched = 0
    improved_vs_tri = 0

    for S in combinations(range(6), 3):
        others = [j for j in range(6) if j not in S]
        for g in others:
            free = [j for j in others if j != g]
            a, b_idx = free
            B_red: dict[int, tuple[F, F]] = {}
            B_lag: dict[int, tuple[F, F]] = {}
            for i in S:
                br = (_coeff_reduced(S, g, i, a, b_idx), _coeff_reduced(S, g, i, b_idx, a))
                bl = (_coeff_lagrange(S, i, a, w), _coeff_lagrange(S, i, b_idx, w))
                require(br == bl, f"Polydisk coefficient mismatch on {S}, g={g}, i={i}")
                gauge_coeff = F(1) - br[0] - br[1]
                require(gauge_coeff != 0, f"Zero gauge coefficient on {S}, g={g}, i={i}")
                gauge_checked += 1
                B_red[i] = br
                B_lag[i] = bl

            def hits_sturm(m: int) -> list[int]:
                return [i for i in S if polydisk_has_zero_sturm(B_red[i][0], B_red[i][1], m)]

            lo, hi = 0, D
            while not hits_sturm(hi):
                hi *= 2
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if hits_sturm(mid):
                    hi = mid
                else:
                    lo = mid

            roots_sturm = hits_sturm(hi)
            require(not hits_sturm(lo) and bool(roots_sturm), f"Sturm bracket check failed on {S}, g={g}")

            # Independent Bernstein verification of BOTH endpoints (lo safe, hi hits with identical roots)
            roots_bern_lo = [i for i in S if polydisk_has_zero_bernstein(B_lag[i][0], B_lag[i][1], lo)]
            roots_bern_hi = [i for i in S if polydisk_has_zero_bernstein(B_lag[i][0], B_lag[i][1], hi)]
            require(
                not roots_bern_lo and roots_bern_hi == roots_sturm,
                f"Sturm/Bernstein disagreement on {S}, g={g}: sturm={roots_sturm}, bern_lo={roots_bern_lo}, bern_hi={roots_bern_hi}",
            )

            real_part_row = real_part_by_key[(S, g)]
            tri_m = int(real_part_row["triangle_m"])
            if real_part_row["status"] == "exact_grid":
                require(
                    lo == int(real_part_row["certified_m"]) and hi == int(real_part_row["first_disk_with_zero_m"]),
                    f"Polydisk disagrees with Real-part exact_grid on {S}, g={g}",
                )
                real_part_exact_matched += 1
            if lo > tri_m:
                improved_vs_tri += 1

            capped_safe_m = min(lo, D)
            beyond_unit = lo >= D
            capped_status = "no zero through r=1" if beyond_unit else "zero within r<=1"
            capped_first_zero_m = None if beyond_unit else hi

            rows.append({
                "S": list(S),
                "S_key": "-".join(map(str, S)),
                "g": g,
                "free": free,
                "denominator": D,
                "triangle_m": tri_m,
                "real_part_certified_m": int(real_part_row["certified_m"]),
                "real_part_status": real_part_row["status"],
                "last_safe_m": lo,
                "first_zero_disk_m": hi,
                "roots_at_first": roots_sturm,
                "roots_at_first_key": "-".join(map(str, roots_sturm)),
                "gain_over_triangle_steps": lo - tri_m,
                "gain_over_real_part_steps": lo - int(real_part_row["certified_m"]),
                "capped_safe_m": capped_safe_m,
                "capped_status": capped_status,
                "capped_first_zero_m": capped_first_zero_m,
                "beyond_unit_disk": beyond_unit,
                "coefficients": {str(i): [str(B_red[i][0]), str(B_red[i][1])] for i in S},
            })

    require(len(rows) == 60 and gauge_checked == 180, "Incomplete polydisk enumeration")
    require(real_part_exact_matched == 54, f"Expected 54 Real-part exact_grid matches, got {real_part_exact_matched}")
    require(improved_vs_tri == 59, f"Expected 59 strict improvements over triangle bound, got {improved_vs_tri}")

    # Verify the beyond-r=1 chart (1,2,4), g=3
    row_124_3 = next(r for r in rows if r["S"] == [1, 2, 4] and r["g"] == 3)
    require(
        row_124_3["last_safe_m"] == 68216
        and row_124_3["first_zero_disk_m"] == 68217
        and row_124_3["roots_at_first"] == [1]
        and row_124_3["capped_safe_m"] == 65536
        and row_124_3["capped_status"] == "no zero through r=1",
        "Unexpected (1,2,4), g=3 polydisk bracket",
    )

    return {
        "version": POLYDISK_VERSION,
        "grid_denominator": D,
        "chart_count": len(rows),
        "gauge_rows_verified_nonzero": gauge_checked,
        "real_part_matches": real_part_exact_matched,
        "six_open_cases_resolved": 6,
        "consecutive_brackets_count": len(rows),
        "improved_over_triangle_count": improved_vs_tri,
        "distinct_last_safe_m_count": len({r["last_safe_m"] for r in rows}),
        "beyond_unit_disk_charts": [f"{r['S_key']},g={r['g']}" for r in rows if r["beyond_unit_disk"]],
        "scope_note": (
            "Consecutive 1/65536 grid brackets (last_safe_m, first_zero_disk_m) across all 60 charts at one exact squared point "
            "w_j=1/P'(mu_j) in relative free-coordinate polydisks, cross-checked by Sturm chains and Bernstein subdivision. "
            "Reports grid brackets (not closed-form continuous radii), does not claim real zeros in the complex regime, "
            "does not estimate geodesic distances, and does not modify the published Atlas coverage certificate."
        ),
        "rows": rows,
    }


def polydisk_radii_csv(rows: list[dict]) -> str:
    """Emit the exact canonical Polydisk CSV format matching exact60.csv byte-for-byte."""
    buf = io.StringIO()
    fieldnames = ["S", "g", "denominator", "last_safe_m", "first_zero_disk_m", "roots_at_first"]
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator="\n")
    writer.writeheader()
    for r in rows:
        writer.writerow({
            "S": r["S_key"],
            "g": r["g"],
            "denominator": r["denominator"],
            "last_safe_m": r["last_safe_m"],
            "first_zero_disk_m": r["first_zero_disk_m"],
            "roots_at_first": r["roots_at_first_key"],
        })
    return buf.getvalue()


def inspect_polydisk_radii(S: tuple[int, int, int] | list[int], g: int, data: dict | None = None) -> dict:
    """Return the exact Polydisk threshold record for a user-selected chart (S, g) keyed by (S, g)."""
    S_sorted = sorted(int(x) for x in S)
    g_int = int(g)
    payload = data if data is not None else compute_polydisk_radii()
    for row in payload["rows"]:
        if row["S"] == S_sorted and row["g"] == g_int:
            return row
    raise ValueError(f"Chart S={S_sorted}, g={g_int} not found")
