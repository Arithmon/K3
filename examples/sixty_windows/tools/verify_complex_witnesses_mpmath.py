#!/usr/bin/env python3
"""Optional 60-digit mpmath numerical corroboration for the 6 charts beyond r = 1/2 (non-certified).

Requires mpmath (kept outside the stdlib-only arithmon_k3 runtime).

NUMERICAL STATUS (IMPORTANT):
  The mathematical certification of all 60 brackets (last_safe_m zero-free, first_zero_disk_m
  containing a zero) rests STRICTLY on the two exact rational checkers in arithmon_k3/thresholds.py
  (rational Sturm chains and exact Bernstein subdivision).
  This script is an optional, NON-CERTIFIED high-precision floating-point corroboration using a
  400-point grid scan in t = cos(theta) followed by 130 ternary-search iterations (no interval
  arithmetic):
    - At last_safe_m / 65536: reports a sampled numerical minimum excess min(|y-1|^2 - r^2) > 0 on
      both faces (a numerical sanity check only; finite sampling cannot certify global positivity).
    - At first_zero_disk_m / 65536: locates an approximate 60-digit complex zero (d_1, d_2) with
      |R_i(d_1, d_2)| < 1e-50 inside |d_1|, |d_2| <= r_first (illustrating which zeros are genuinely
      non-real complex; does not replace the exact rational certification).

Usage:
    python3 tools/verify_complex_witnesses_mpmath.py
"""
from __future__ import annotations

from fractions import Fraction as F
import sys
from pathlib import Path

try:
    import mpmath as mp
except ImportError as exc:
    raise SystemExit("mpmath is required for this optional verification tool (not needed for arithmon_k3 core).") from exc

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from arithmon_k3.experiments import GRID_DENOMINATOR, MU, require
from arithmon_k3.thresholds import compute_real_part_bounds, compute_polydisk_radii


def _min_face_excess(b_val: F, c_val: F, r_val: "mp.mpf") -> tuple["mp.mpf", "mp.mpf", "mp.mpc", "mp.mpc"]:
    """Minimize |y(x) - 1|^2 - r^2 along |x - 1| = r, t = cos(theta) in [-1, 1], in 60-digit precision."""
    bf = mp.mpf(b_val.numerator) / b_val.denominator
    cf = mp.mpf(c_val.numerator) / c_val.denominator
    A = (bf + cf - 1) / cf
    B = -bf / cf

    def eval_t(t: "mp.mpf") -> tuple["mp.mpf", "mp.mpc", "mp.mpc"]:
        x = 1 + r_val * t + 1j * r_val * mp.sqrt(max(mp.mpf(0), 1 - t * t))
        w = A + B * x * x
        y = mp.sqrt(w)
        if y.real < 0:
            y = -y
        return abs(y - 1) ** 2 - r_val ** 2, x, y

    best_ex = mp.inf
    best_t = mp.mpf(0)
    n_scan = 400
    for k in range(n_scan + 1):
        t = mp.mpf(-1) + mp.mpf(2 * k) / n_scan
        ex, _, _ = eval_t(t)
        if ex < best_ex:
            best_ex = ex
            best_t = t

    lo_t = max(mp.mpf(-1), best_t - mp.mpf(2) / n_scan)
    hi_t = min(mp.mpf(1), best_t + mp.mpf(2) / n_scan)
    for _ in range(130):
        m1 = lo_t + (hi_t - lo_t) / 3
        m2 = hi_t - (hi_t - lo_t) / 3
        if eval_t(m1)[0] < eval_t(m2)[0]:
            hi_t = m2
        else:
            lo_t = m1

    t_opt = (lo_t + hi_t) / 2
    ex_opt, x_opt, y_opt = eval_t(t_opt)
    return ex_opt, t_opt, x_opt, y_opt


def verify_six_beyond_half(*, dps: int = 60) -> list[dict]:
    mp.mp.dps = dps
    v1 = compute_real_part_bounds()
    v2 = compute_polydisk_radii(real_part_data=v1)
    target_rows = [r for r in v2["rows"] if r["real_part_status"] == "lower_bound"]
    require(len(target_rows) == 6, f"Expected 6 charts beyond r=1/2, found {len(target_rows)}")

    results = []
    for row in target_rows:
        ri = row["roots_at_first"][0]
        b_str, c_str = row["coefficients"][str(ri)]
        b, c = F(b_str), F(c_str)
        r_safe = mp.mpf(row["last_safe_m"]) / GRID_DENOMINATOR
        r_first = mp.mpf(row["first_zero_disk_m"]) / GRID_DENOMINATOR

        ex_safe_1, _, _, _ = _min_face_excess(b, c, r_safe)
        ex_safe_2, _, _, _ = _min_face_excess(c, b, r_safe)
        require(ex_safe_1 > 0 and ex_safe_2 > 0, f"Unexpected non-positive excess at last_safe_m on {row['S_key']}, g={row['g']}")

        ex_hi_1, _, x1, y1 = _min_face_excess(b, c, r_first)
        ex_hi_2, _, x2, y2 = _min_face_excess(c, b, r_first)
        if ex_hi_1 <= ex_hi_2:
            ex_hi, face, d1, d2 = ex_hi_1, "face_x", x1 - 1, y1 - 1
        else:
            ex_hi, face, d1, d2 = ex_hi_2, "face_y", y2 - 1, x2 - 1

        bf = mp.mpf(b.numerator) / b.denominator
        cf = mp.mpf(c.numerator) / c.denominator
        R_val = 1 + bf * (2 * d1 + d1 * d1) + cf * (2 * d2 + d2 * d2)
        require(ex_hi <= 0, f"Failed to witness zero inside first_zero_disk_m on {row['S_key']}, g={row['g']}")
        require(abs(d1) <= r_first * (1 + mp.mpf("1e-50")) and abs(d2) <= r_first * (1 + mp.mpf("1e-50")), "Witness outside polydisk")
        require(abs(R_val) < mp.mpf("1e-50"), f"Residual |R|={abs(R_val)} too large")

        non_real = abs(d1.imag) > mp.mpf("1e-6") or abs(d2.imag) > mp.mpf("1e-6")
        results.append({
            "S": row["S_key"],
            "g": row["g"],
            "root": ri,
            "b": (b_str, c_str),
            "last_safe_m": row["last_safe_m"],
            "first_zero_disk_m": row["first_zero_disk_m"],
            "min_excess_safe": mp.nstr(min(ex_safe_1, ex_safe_2), 6),
            "min_excess_first": mp.nstr(ex_hi, 6),
            "face": face,
            "abs_R": mp.nstr(abs(R_val), 3),
            "non_real_complex_zero": non_real,
            "d1": mp.nstr(d1, 10),
            "d2": mp.nstr(d2, 10),
        })
    return results


def main() -> int:
    rows = verify_six_beyond_half(dps=60)
    print(
        f"Numerical corroboration (non-certified 60-digit floating-point scan + ternary search, mpmath {mp.__version__}) "
        f"for all {len(rows)} charts beyond r = 1/2:"
    )
    for r in rows:
        kind = "non-real complex" if r["non_real_complex_zero"] else "real-slice"
        print(
            f"  S={r['S']} g={r['g']} root={r['root']} b={r['b']} | "
            f"[{r['last_safe_m']}, {r['first_zero_disk_m']}] | "
            f"sampled_safe_ex={r['min_excess_safe']} > 0 | first_ex={r['min_excess_first']} <= 0 | "
            f"|R|={r['abs_R']} ({kind})"
        )
    print(
        "PASS (numerical corroboration only; exact certification is carried by rational Sturm + Bernstein): "
        "6/6 approximate 60-digit mpmath checks succeeded."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
