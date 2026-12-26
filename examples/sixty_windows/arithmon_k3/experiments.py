"""Exact offline K3 experiments (stdlib only)."""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt, prod

MU = (1, 2, 3, 5, 7, 11)
GRID_DENOMINATOR = 65536
EXPECTED_DISTINCT_RADII = 45
GAMMA_ORDER = 64


def require(ok: bool, message: str) -> None:
    """Explicit runtime check that cannot be stripped by python -O."""
    if not ok:
        raise ValueError(message)


def weights() -> list[F]:
    """Return squared coordinates w_j = 1 / P'(mu_j) for P(t) = prod(t - mu_j)."""
    return [F(1, prod(x - y for y in MU if y != x)) for x in MU]


def moments(w: list[F], degree: int = 3) -> list[F]:
    """Return diagonal moments sum_j mu_j^k w_j for k = 0, ..., degree - 1."""
    return [sum((F(x) ** k) * y for x, y in zip(MU, w)) for k in range(degree)]


def verify_vandermonde_smoothness() -> dict:
    """Verify the algebraic smoothness mechanism: all C(6,3)=20 3x3 Vandermonde determinants are nonzero."""
    minors = {}
    for triple in combinations(range(6), 3):
        i, j, k = triple
        v_det = (MU[j] - MU[i]) * (MU[k] - MU[i]) * (MU[k] - MU[j])
        require(v_det != 0, f"Degenerate Vandermonde triple: {triple}")
        minors["-".join(map(str, triple))] = v_det
    require(len(minors) == 20, "Expected 20 triples")
    return {
        "triples_checked": len(minors),
        "all_vandermonde_minors_nonzero": True,
        "min_abs_vandermonde_minor": min(abs(v) for v in minors.values()),
        "max_abs_vandermonde_minor": max(abs(v) for v in minors.values()),
        "min_support_size_on_X": 4,
        "jacobian_rank_everywhere_on_X": 3,
        "complex_dimension": 2,
    }


def verify_surface_point() -> dict:
    """Section 01: exact point in squared coordinates + 1e-9 negative control."""
    w = weights()
    m = moments(w, degree=3)
    require(m == [0, 0, 0] and all(v != 0 for v in w), "Surface point failed exact moment check")
    perturbed = list(w)
    perturbed[0] += F(1, 10**9)
    perturbed_moments = moments(perturbed, degree=3)
    require(perturbed_moments != [0, 0, 0], "1e-9 perturbation went undetected")
    return {
        "mu": list(MU),
        "squared_coordinates": [str(v) for v in w],
        "moments": [str(v) for v in m],
        "mutation_delta": "1/1000000000",
        "mutation_coordinate": 0,
        "mutation_moments": [str(v) for v in perturbed_moments],
        "mutation_rejected": True,
    }


def lagrange_coeff(S: tuple[int, ...], i: int, j: int) -> F:
    """Lagrange basis polynomial L_{S,i}(mu_j) for i in S."""
    return prod(F(MU[j] - MU[k], MU[i] - MU[k]) for k in S if k != i)


def radius_bisection(C: F, denom: int = GRID_DENOMINATOR) -> F:
    """Largest r = m / denom in [0, 1] satisfying strict inequality C * r * (2 + r) < 1."""
    require(C > 0, "C must be positive")
    if C * F(1) * F(3) < 1:
        return F(1)
    lo, hi = 0, denom
    while hi - lo > 1:
        mid = (lo + hi) // 2
        r = F(mid, denom)
        if C * r * (2 + r) < 1:
            lo = mid
        else:
            hi = mid
    return F(lo, denom)


def radius_isqrt(C: F, denom: int = GRID_DENOMINATOR) -> F:
    """Exact integer square root solution for largest m <= denom with C * (m/denom) * (2 + m/denom) < 1."""
    require(C > 0, "C must be positive")
    p, q = C.numerator, C.denominator
    m = min(denom, isqrt(((p + q) * denom * denom - 1) // p) - denom)
    return F(m, denom)


def compute_chart(S: tuple[int, int, int], g: int, w: list[F] | None = None) -> dict:
    """Compute exact chart data, verifying bisection == isqrt and first rejected grid step."""
    S_tuple = tuple(sorted(S))
    require(len(S_tuple) == 3 and all(0 <= idx < 6 for idx in S_tuple), "Invalid S")
    require(0 <= g < 6 and g not in S_tuple, "Invalid gauge g")
    if w is None:
        w = weights()
    free = sorted(set(range(6)) - set(S_tuple) - {g})
    y = [v / w[g] for v in w]
    A = {i: {j: -lagrange_coeff(S_tuple, i, j) for j in [g] + free} for i in S_tuple}

    for i in S_tuple:
        require(sum(c * y[j] for j, c in A[i].items()) == y[i], "Chart interpolation failed at center")
    for j in [g] + free:
        require(
            all(F(MU[j]) ** k + sum((F(MU[i]) ** k) * A[i][j] for i in S_tuple) == 0 for k in range(3)),
            "Chart Lagrange Vandermonde identity failed",
        )

    per_root_C = {
        i: sum(abs(A[i][j] * y[j]) for j in free) / abs(y[i])
        for i in S_tuple
    }
    C = max(per_root_C.values())
    limiting_roots = [i for i in S_tuple if per_root_C[i] == C]

    r_bis = radius_bisection(C, GRID_DENOMINATOR)
    r_int = radius_isqrt(C, GRID_DENOMINATOR)
    require(r_bis == r_int, f"Bisection ({r_bis}) and isqrt ({r_int}) disagree")
    r = r_int

    bound = C * r * (2 + r)
    require(r > 0 and bound < 1, "Strict radius inequality failed")
    if r < 1:
        r_next = r + F(1, GRID_DENOMINATOR)
        bound_next = C * r_next * (2 + r_next)
        require(bound_next >= 1, "Next grid step was not rejected")
    else:
        r_next = None
        bound_next = None

    return {
        "S": list(S_tuple),
        "g": g,
        "free": free,
        "C": str(C),
        "radius": str(r),
        "bound": str(bound),
        "branch_margin": str(1 - bound),
        "limiting_roots": limiting_roots,
        "per_root_C": {str(i): str(per_root_C[i]) for i in S_tuple},
        "radicands": {str(i): str(y[i]) for i in S_tuple},
        "per_root_margin": {str(i): str(1 - per_root_C[i] * r * (2 + r)) for i in S_tuple},
        "first_rejected_radius": str(r_next) if r_next is not None else None,
        "first_rejected_bound": str(bound_next) if bound_next is not None else None,
    }


def windows_detailed() -> dict:
    """Compute all 60 charts with full inspection details, bisection==isqrt, and extreme checks."""
    pt = verify_surface_point()
    w = weights()
    charts = [
        compute_chart(S, g, w=w)
        for S in combinations(range(6), 3)
        for g in sorted(set(range(6)) - set(S))
    ]
    require(len(charts) == 60, "Incomplete chart enumeration")
    charts.sort(key=lambda row: (F(row["radius"]), row["S"], row["g"]))
    require(charts[0]["radius"] == "261/65536", f"Unexpected minimum radius: {charts[0]['radius']}")
    require(charts[-1]["radius"] == "35553/65536", f"Unexpected maximum radius: {charts[-1]['radius']}")
    distinct_radii = len({F(row["radius"]) for row in charts})
    require(
        distinct_radii == EXPECTED_DISTINCT_RADII,
        f"Expected {EXPECTED_DISTINCT_RADII} distinct radii, got {distinct_radii}",
    )
    return {
        "surface_point": pt,
        "grid_denominator": GRID_DENOMINATOR,
        "chart_count": len(charts),
        "distinct_radii_count": distinct_radii,
        "smallest": charts[0],
        "largest": charts[-1],
        "ratio_largest_to_smallest": str(F(charts[-1]["radius"]) / F(charts[0]["radius"])),
        "charts": charts,
    }


def windows() -> dict:
    """Reconstruct the local evidence schema (60 charts)."""
    detail = windows_detailed()
    compact_charts = [
        {k: row[k] for k in ("S", "g", "free", "C", "radius", "bound")}
        for row in detail["charts"]
    ]
    return {
        "mu": list(MU),
        "squared_coordinates": detail["surface_point"]["squared_coordinates"],
        "charts": compact_charts,
        "mutation_rejected": True,
    }


def inspect_window(S: tuple[int, int, int] | list[int], g: int) -> dict:
    """Inspect a user-selected (S, g) window with radicands, margins, and limiting inequality."""
    return compute_chart(tuple(S), int(g))


def sixty_windows_table_csv(charts: list[dict]) -> str:
    """Return a deterministic, exportable CSV table of all 60 sorted coordinate windows."""
    header = "rank,S,g,free,C,radius_exact,radius_decimal,bound_exact,branch_margin_exact,limiting_roots,first_rejected_radius"
    lines = [header]
    for rank, row in enumerate(charts, start=1):
        s_str = ";".join(str(x) for x in row["S"])
        f_str = ";".join(str(x) for x in row["free"])
        lim_str = ";".join(str(x) for x in row["limiting_roots"])
        rad_dec = f"{float(F(row['radius'])):.8f}"
        rej = row["first_rejected_radius"] or ""
        lines.append(
            f"{rank},{s_str},{row['g']},{f_str},{row['C']},{row['radius']},{rad_dec},"
            f"{row['bound']},{row['branch_margin']},{lim_str},{rej}"
        )
    return "\n".join(lines) + "\n"


def _real_squared_orbit_analysis(q_re: list[F]) -> dict:
    """Exact algebraic orbit-stabilizer enumeration on Z_0 != 0 when all q_j = Z_j^2/Z_0^2 are real.

    For each j=1..5:
      - if q_j > 0, z_j is nonzero real: conjugation fixes z_j (factor +1), sign s_j scales by s_j.
      - if q_j < 0, z_j is nonzero purely imaginary: conjugation negates z_j (factor -1), sign s_j scales by s_j.
      - if q_j == 0, z_j = 0: every sign and conjugation fixes 0.
    Two elements gamma = (conj, signs) produce the exact same projective image iff their
    effective sign tuple on nonzero coordinates matches.
    """
    distinct_images: set[tuple[int, ...]] = set()
    stabilizer: list[dict] = []
    for conj in (1, -1):
        for signs in product((-1, 1), repeat=5):
            eff = []
            for j_idx, qj in enumerate(q_re):
                if qj == 0:
                    eff.append(0)
                elif qj > 0:
                    eff.append(signs[j_idx])
                else:
                    eff.append(signs[j_idx] * conj)
            eff_t = tuple(eff)
            distinct_images.add(eff_t)
            if all(e in (0, 1) for e in eff_t):
                stabilizer.append({"conjugated": conj < 0, "signs": list(signs)})
    require(
        len(stabilizer) * len(distinct_images) == GAMMA_ORDER,
        "Orbit-stabilizer identity failed on real-squared wall point",
    )
    return {
        "group_order": GAMMA_ORDER,
        "group_elements_tested": GAMMA_ORDER,
        "stabilizer_order": len(stabilizer),
        "stabilizer_elements": stabilizer,
        "distinct_orbit_size": len(distinct_images),
    }


def classify_orbit_point(
    squared_re: list[F],
    squared_im: list[F],
    *,
    enumerate_wall_orbit: bool = False,
) -> dict:
    """Classify a point in squared coordinates Z_j^2 = squared_re[j] + i * squared_im[j] under Gamma (order 64).

    Rejects the zero vector [0:0:0:0:0:0].
    Points on any wall of D^o return status 'boundary / undecided' and separate:
      - group_order (64),
      - group_elements_tested (0 if halted before enumeration, 64 if explicitly enumerated),
      - distinct_orbit_size (exact integer only when algebraically justified, else None).
    """
    require(len(squared_re) == 6 and len(squared_im) == 6, "Expected 6 coordinates")
    require(
        any(r != 0 or im != 0 for r, im in zip(squared_re, squared_im)),
        "Zero projective vector rejected",
    )
    for k in range(3):
        re_sum = sum((F(MU[j]) ** k) * squared_re[j] for j in range(6))
        im_sum = sum((F(MU[j]) ** k) * squared_im[j] for j in range(6))
        require(re_sum == 0 and im_sum == 0, f"Complex quadric Q_{k} does not vanish")

    denom0 = squared_re[0] ** 2 + squared_im[0] ** 2
    if denom0 == 0:
        return {
            "status": "boundary / undecided",
            "generic": False,
            "group_order": GAMMA_ORDER,
            "group_elements_tested": 0,
            "distinct_orbit_size": None,
            "strict_representatives": 0,
            "wall_reasons": ["Z_0 = 0 (gauge hyperplane)"],
        }

    q_re: list[F] = []
    q_im: list[F] = []
    wall_reasons: list[str] = []
    for j in range(1, 6):
        re_j = (squared_re[j] * squared_re[0] + squared_im[j] * squared_im[0]) / denom0
        im_j = (squared_im[j] * squared_re[0] - squared_re[j] * squared_im[0]) / denom0
        q_re.append(re_j)
        q_im.append(im_j)
        if re_j == 0 and im_j == 0:
            wall_reasons.append(f"Z_{j} = 0")
        elif im_j == 0 and re_j < 0:
            wall_reasons.append(f"Re(Z_{j}/Z_0) = 0 (q_{j} = {re_j} < 0)")
    if q_im[0] == 0:
        if q_re[0] > 0:
            wall_reasons.append(f"Im(Z_1/Z_0) = 0 (q_1 = {q_re[0]} > 0)")
        elif q_re[0] == 0:
            wall_reasons.append("Z_1 = 0")

    if wall_reasons:
        out = {
            "status": "boundary / undecided",
            "generic": False,
            "group_order": GAMMA_ORDER,
            "group_elements_tested": 0,
            "distinct_orbit_size": None,
            "strict_representatives": 0,
            "squared_ratios_re": [str(v) for v in q_re],
            "squared_ratios_im": [str(v) for v in q_im],
            "wall_reasons": wall_reasons,
        }
        if enumerate_wall_orbit and all(v == 0 for v in q_im):
            stab = _real_squared_orbit_analysis(q_re)
            out.update(stab)
        return out

    im1_sign = 1 if q_im[0] > 0 else -1
    decisions = []
    inside_count = 0
    for conj in (1, -1):
        for signs in product((-1, 1), repeat=5):
            re_all_pos = all(s > 0 for s in signs)
            im1_pos = (signs[0] * conj * im1_sign) > 0
            in_strict = re_all_pos and im1_pos
            if in_strict:
                inside_count += 1
            decisions.append({
                "signs": list(signs),
                "conjugated": conj < 0,
                "re_all_positive": re_all_pos,
                "im1_positive": im1_pos,
                "in_strict_domain": in_strict,
            })

    require(len(decisions) == GAMMA_ORDER and inside_count == 1, "Generic orbit must have 64 images and 1 strict representative")
    rep = next(d for d in decisions if d["in_strict_domain"])
    return {
        "status": "generic",
        "generic": True,
        "group_order": GAMMA_ORDER,
        "group_elements_tested": GAMMA_ORDER,
        "distinct_orbit_size": GAMMA_ORDER,
        "stabilizer_order": 1,
        "images": GAMMA_ORDER,
        "projective_sign_flips": 32,
        "conjugation_states": 2,
        "strict_representatives": inside_count,
        "representative": rep,
        "conjugated": rep["conjugated"],
        "squared_ratios_re": [str(v) for v in q_re],
        "squared_ratios_im": [str(v) for v in q_im],
        "imaginary_parts_of_squared_ratios": [str(v) for v in q_im],
        "decisions": decisions,
    }


def symmetry() -> dict:
    """Reference symmetry payload (preserves exact chart_reference SHA-256)."""
    w = weights()
    four_moments = moments(w, degree=4)
    require(four_moments == [0, 0, 0, 0], "Four rational moment identities failed")

    gen_re = list(w)
    gen_im = [F(x) * v for x, v in zip(MU, w)]
    generic_orbit = classify_orbit_point(gen_re, gen_im)
    require(
        generic_orbit["status"] == "generic" and generic_orbit["strict_representatives"] == 1,
        "Generic orbit failed",
    )

    wall_orbit = classify_orbit_point(list(w), [F(0)] * 6, enumerate_wall_orbit=False)
    require(
        wall_orbit["status"] == "boundary / undecided" and wall_orbit["generic"] is False,
        "Wall control was not classified as boundary / undecided",
    )

    return {
        "four_rational_moments": [str(v) for v in four_moments],
        "images": generic_orbit["images"],
        "projective_sign_flips": 32,
        "conjugation_states": 2,
        "strict_representatives": generic_orbit["strict_representatives"],
        "conjugated": generic_orbit["conjugated"],
        "squared_ratios_re": generic_orbit["squared_ratios_re"],
        "squared_ratios_im": generic_orbit["squared_ratios_im"],
        "imaginary_parts_of_squared_ratios": generic_orbit["imaginary_parts_of_squared_ratios"],
        "decisions": generic_orbit["decisions"],
        "wall_control": {
            "point_description": "real-squared point w_j = 1/P'(mu_j)",
            "status": wall_orbit["status"],
            "generic": wall_orbit["generic"],
            "strict_representatives": wall_orbit["strict_representatives"],
            "wall_reasons": wall_orbit["wall_reasons"],
        },
    }


def orbit_analysis() -> dict:
    """Symmetry report separating group_order, group_elements_tested, distinct_orbit_size,
    testing a non-trivial stabilizer, Z_0=0, and zero-vector rejection."""
    w = weights()
    four_moments = moments(w, degree=4)
    require(four_moments == [0, 0, 0, 0], "Four rational moment identities failed")

    # 1. Generic complex-squared point: 64 distinct images, unique strict representative
    gen_re = list(w)
    gen_im = [F(x) * v for x, v in zip(MU, w)]
    generic_orbit = classify_orbit_point(gen_re, gen_im)
    require(
        generic_orbit["status"] == "generic"
        and generic_orbit["group_order"] == 64
        and generic_orbit["group_elements_tested"] == 64
        and generic_orbit["distinct_orbit_size"] == 64
        and generic_orbit["strict_representatives"] == 1,
        "Generic orbit check failed",
    )

    # 2. Early-exit wall negative control (stops before enumerating group elements -> 0 tested, distinct_orbit_size=None)
    wall_halt = classify_orbit_point(list(w), [F(0)] * 6, enumerate_wall_orbit=False)
    require(
        wall_halt["status"] == "boundary / undecided"
        and wall_halt["group_order"] == 64
        and wall_halt["group_elements_tested"] == 0
        and wall_halt["distinct_orbit_size"] is None
        and wall_halt["strict_representatives"] == 0,
        "Wall early-exit control failed",
    )

    # 3. Non-trivial stabilizer test on real-squared point w_j = 1/P'(mu_j)
    #    q_j = w_j/w_0 has signs (-, +, -, +, -), so (conj, (-1, 1, -1, 1, -1)) fixes [Z] -> |Stab|=2, |Orbit|=32
    stab_orbit = classify_orbit_point(list(w), [F(0)] * 6, enumerate_wall_orbit=True)
    require(
        stab_orbit["status"] == "boundary / undecided"
        and stab_orbit["group_order"] == 64
        and stab_orbit["group_elements_tested"] == 64
        and stab_orbit["stabilizer_order"] == 2
        and stab_orbit["distinct_orbit_size"] == 32,
        "Non-trivial stabilizer control failed",
    )

    # 4. Z_0 = 0 exact surface point via Lagrange interpolation on mu[1..5] = (2,3,5,7,11)
    mu5 = MU[1:]
    w_z0 = [F(0)] + [F(1, prod(x - y for y in mu5 if y != x)) for x in mu5]
    z0_orbit = classify_orbit_point(w_z0, [F(0)] * 6, enumerate_wall_orbit=False)
    require(
        z0_orbit["status"] == "boundary / undecided"
        and z0_orbit["group_elements_tested"] == 0
        and z0_orbit["distinct_orbit_size"] is None
        and any("Z_0 = 0" in r for r in z0_orbit["wall_reasons"]),
        "Z_0 = 0 control failed",
    )

    # 5. Zero vector rejection negative control
    zero_rejected = False
    try:
        classify_orbit_point([F(0)] * 6, [F(0)] * 6)
    except ValueError:
        zero_rejected = True
    require(zero_rejected, "Zero projective vector was not rejected")

    return {
        "four_rational_moments": [str(v) for v in four_moments],
        "group_order": GAMMA_ORDER,
        "group_elements_tested": generic_orbit["group_elements_tested"],
        "distinct_orbit_size": generic_orbit["distinct_orbit_size"],
        "stabilizer_order": generic_orbit["stabilizer_order"],
        "projective_sign_flips": 32,
        "conjugation_states": 2,
        "strict_representatives": generic_orbit["strict_representatives"],
        "conjugated": generic_orbit["conjugated"],
        "squared_ratios_re": generic_orbit["squared_ratios_re"],
        "squared_ratios_im": generic_orbit["squared_ratios_im"],
        "imaginary_parts_of_squared_ratios": generic_orbit["imaginary_parts_of_squared_ratios"],
        "decisions": generic_orbit["decisions"],
        "wall_control": {
            "point_description": "real-squared point w_j = 1/P'(mu_j) (early-exit wall test)",
            "status": wall_halt["status"],
            "generic": wall_halt["generic"],
            "group_order": wall_halt["group_order"],
            "group_elements_tested": wall_halt["group_elements_tested"],
            "distinct_orbit_size": wall_halt["distinct_orbit_size"],
            "strict_representatives": wall_halt["strict_representatives"],
            "wall_reasons": wall_halt["wall_reasons"],
        },
        "stabilizer_control": {
            "point_description": "real-squared point w_j = 1/P'(mu_j) (full 64-element stabilizer test)",
            "status": stab_orbit["status"],
            "generic": stab_orbit["generic"],
            "group_order": stab_orbit["group_order"],
            "group_elements_tested": stab_orbit["group_elements_tested"],
            "stabilizer_order": stab_orbit["stabilizer_order"],
            "stabilizer_elements": stab_orbit["stabilizer_elements"],
            "distinct_orbit_size": stab_orbit["distinct_orbit_size"],
            "strict_representatives": stab_orbit["strict_representatives"],
            "wall_reasons": stab_orbit["wall_reasons"],
        },
        "z0_zero_control": {
            "point_description": "exact Z_0=0 surface point [0 : 1/P_5'(mu_j)] on mu=(2,3,5,7,11)",
            "squared_coordinates": [str(x) for x in w_z0],
            "status": z0_orbit["status"],
            "generic": z0_orbit["generic"],
            "group_order": z0_orbit["group_order"],
            "group_elements_tested": z0_orbit["group_elements_tested"],
            "distinct_orbit_size": z0_orbit["distinct_orbit_size"],
            "strict_representatives": z0_orbit["strict_representatives"],
            "wall_reasons": z0_orbit["wall_reasons"],
        },
        "zero_vector_rejected": True,
    }
