"""Deterministic generator for K3_One_Surface_Sixty_Windows.ipynb (1.0.0rc3).

Separates cells cleanly to prevent circular hashes:
  1. User-modifiable config cell (MODE, SELECTED_S, SELECTED_G),
  2. Ordered scientific code cells with stable deterministic IDs (UTF-8, LF),
  3. Separate build-time verification constants cell carrying EXPECTED_*_SHA256 and
     BUILD_CELL_MANIFEST (computed strictly over the scientific code cells).

Also emits an external <notebook>.manifest.json alongside the .ipynb with the
final .ipynb SHA-256 and scientific cell manifest for external auditing.

Usage:
    python3 build_notebook.py
    python3 build_notebook.py --charts-only --out K3_One_Surface_Sixty_Windows_charts.ipynb
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
from pathlib import Path
import pprint

from arithmon_k3.receipts import reference_sha256
from arithmon_k3.verifier import (
    CHART_REFERENCE_SHA256,
    PACKAGE_VERSION,
    PUBLIC_COMMIT,
    SCHEMA_VERSION,
    VERIFIER_SHA256,
    build_local_payload,
    canonical_json_bytes,
    sha256_bytes,
)

ROOT = Path(__file__).resolve().parent
PKG = ROOT / "arithmon_k3"


def _source_lines(text: str) -> list[str]:
    norm = text.replace("\r\n", "\n").replace("\r", "\n")
    lines = norm.splitlines(keepends=True)
    if lines and lines[-1].endswith("\n"):
        lines[-1] = lines[-1][:-1]
    return lines


def _extract_module_body(path: Path) -> str:
    """Return readable module source with leading docstring, __future__, and relative imports stripped."""
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src)
    skip_lines: set[int] = set()
    for idx, node in enumerate(tree.body):
        if (
            idx == 0
            and isinstance(node, ast.Expr)
            and isinstance(node.value, ast.Constant)
            and isinstance(node.value.value, str)
        ):
            skip_lines.update(range(node.lineno, node.end_lineno + 1))
        elif isinstance(node, ast.ImportFrom) and (node.module == "__future__" or node.level > 0):
            skip_lines.update(range(node.lineno, node.end_lineno + 1))
    kept = [
        line
        for lineno, line in enumerate(src.splitlines(), start=1)
        if lineno not in skip_lines
    ]
    return "\n".join(kept).strip()


def _stable_id(slug: str) -> str:
    return f"k3-{slug}"


def _md_cell(slug: str, text: str) -> dict:
    clean = text.strip().replace("\r\n", "\n").replace("\r", "\n")
    return {
        "id": _stable_id(slug),
        "cell_type": "markdown",
        "metadata": {},
        "source": _source_lines(clean),
    }


def _code_cell(slug: str, code: str) -> dict:
    clean = code.strip().replace("\r\n", "\n").replace("\r", "\n")
    return {
        "id": _stable_id(slug),
        "cell_type": "code",
        "metadata": {},
        "source": _source_lines(clean),
        "outputs": [],
        "execution_count": None,
    }


def build_notebook_and_manifest(*, include_branch_radii: bool = True) -> tuple[dict, dict]:
    local_payload = build_local_payload(include_branch_radii=include_branch_radii)
    local_sha = sha256_bytes(canonical_json_bytes(local_payload))
    bt1_sha = local_payload["real_part_bounds_sha256"]
    bt1_csv_sha = local_payload["real_part_bounds_csv_sha256"]
    bt2_sha = local_payload["polydisk_radii_sha256"]
    bt2_csv_sha = local_payload["polydisk_radii_csv_sha256"]
    expected_results = {
        mode: reference_sha256(mode=mode, include_branch_radii=include_branch_radii)
        for mode in ("offline", "quick", "atlas")
    }

    exp_code = _extract_module_body(PKG / "experiments.py")
    thr_code = _extract_module_body(PKG / "thresholds.py")
    fig_code = _extract_module_body(PKG / "figures.py")
    ver_code = _extract_module_body(PKG / "verifier.py")

    profile_label = (
        "with Section 03 (`real_part_bounds` + `polydisk_radii`, closing all 60 charts)"
        if include_branch_radii
        else "chart-only profile (`branch-radius comparisons` omitted)"
    )

    # Build scientific code cells first so we can hash them cleanly without circularity
    cell_sec01 = _code_cell(
        "sec01-code",
        exp_code
        + "\n\n"
        + """
smoothness_report = verify_vandermonde_smoothness()
surface_report = verify_surface_point()
print("Vandermonde triples checked:", smoothness_report["triples_checked"],
      "| all nonzero:", smoothness_report["all_vandermonde_minors_nonzero"],
      "| Jacobian rank:", smoothness_report["jacobian_rank_everywhere_on_X"],
      "| complex dim:", smoothness_report["complex_dimension"])
print("mu =", surface_report["mu"])
print("Rational squared coordinates w_j = 1/P'(mu_j):", ", ".join(surface_report["squared_coordinates"]))
print("Exact moments (k=0,1,2):", surface_report["moments"])
print("Negative control (+1e-9 on w_0) moments:", surface_report["mutation_moments"])
print("Perturbed point rejected:", surface_report["mutation_rejected"])
""",
    )

    cell_sec02 = _code_cell(
        "sec02-code",
        fig_code
        + "\n\n"
        + """
windows_report = windows_detailed()
print(f"Verified {windows_report['chart_count']} charts ({windows_report['distinct_radii_count']} distinct radii, bisection == isqrt).")
print("Smallest window:", windows_report["smallest"]["S"], "g =", windows_report["smallest"]["g"],
      "r =", windows_report["smallest"]["radius"], "C =", windows_report["smallest"]["C"])
print("Largest  window:", windows_report["largest"]["S"], "g =", windows_report["largest"]["g"],
      "r =", windows_report["largest"]["radius"], "C =", windows_report["largest"]["C"])

selected_chart = inspect_window(SELECTED_S, SELECTED_G)
print("\\n--- Selected window inspection (triangle bound) ---")
print(f"S = {selected_chart['S']}, g = {selected_chart['g']}, free = {selected_chart['free']}")
print("Radicands y_i = w_i / w_g:", selected_chart["radicands"])
print("Per-root constants c_i:", selected_chart["per_root_C"])
print("Limiting root(s):", selected_chart["limiting_roots"], "with C =", selected_chart["C"])
print("Triangle radius r =", selected_chart["radius"], f"(~{float(F(selected_chart['radius'])):.6f})  [relative coords, NOT geodesic]")
print("Branch margin 1 - C*r*(2+r) =", selected_chart["branch_margin"])
print("First rejected step r + 1/65536 =", selected_chart["first_rejected_radius"],
      "gives bound =", selected_chart["first_rejected_bound"], ">= 1")

svg_windows = svg_sixty_windows(windows_report["charts"], selected=(selected_chart["S"], selected_chart["g"]))
display_svg_if_available(
    svg_windows,
    "SVG figure (sixty windows, XML-validated) generated; rendered automatically in Jupyter/Colab.",
)
""",
    )

    if include_branch_radii:
        cell_sec03 = _code_cell(
            "sec03-code",
            thr_code
            + "\n\n"
            + """
thresholds_real_part_report = compute_real_part_bounds()
thresholds_polydisk_report = compute_polydisk_radii(real_part_data=thresholds_real_part_report)
print(f"Real-part ({thresholds_real_part_report['version']}): {thresholds_real_part_report['exact_grid_count']} exact_grid, "
      f"{thresholds_real_part_report['lower_bound_count']} lower_bound, {thresholds_real_part_report['improved_count']} improvements.")
print(f"Polydisk ({thresholds_polydisk_report['version']}): {thresholds_polydisk_report['consecutive_brackets_count']} consecutive 1/65536 brackets "
      f"(Sturm == Bernstein), {thresholds_polydisk_report['improved_over_triangle_count']}/60 strict improvements over triangle bound.")

sel_polydisk = inspect_polydisk_radii(SELECTED_S, SELECTED_G, data=thresholds_polydisk_report)
print("\\n--- Selected chart: Triangle vs Real-part vs Polydisk ---")
print(f"Chart S={sel_polydisk['S']}, g={sel_polydisk['g']}, free={sel_polydisk['free']}  (relative coordinates only, NOT geodesic)")
print(f"  Triangle bound:      m = {sel_polydisk['triangle_m']}/65536")
print(f"  Real part (r <= 1/2):   m = {sel_polydisk['real_part_certified_m']}/65536  ({sel_polydisk['real_part_status']})")
if sel_polydisk["beyond_unit_disk"]:
    print(f"  Polydisk capped (r<=1):   {sel_polydisk['capped_safe_m']}/65536  ({sel_polydisk['capped_status']}; does NOT fail at 65537)")
    print(f"  Polydisk extended grid:   safe {sel_polydisk['last_safe_m']}/65536, first disk containing a zero {sel_polydisk['first_zero_disk_m']}/65536 (root(s) {sel_polydisk['roots_at_first_key']})")
else:
    print(f"  Polydisk exact bracket:   safe {sel_polydisk['last_safe_m']}/65536, first disk containing a zero {sel_polydisk['first_zero_disk_m']}/65536 (root(s) {sel_polydisk['roots_at_first_key']})")

print("\\n--- Three canonical worked charts ---")
for demo_s, demo_g, label in [
    ((3, 4, 5), 0, "Tightest chart (sharp triangle)"),
    ((3, 4, 5), 2, "1-step separation (281 -> 282 -> 283)"),
    ((1, 2, 4), 3, "Beyond r=1/2 and r=1 (complex zero)"),
]:
    d_row = inspect_polydisk_radii(demo_s, demo_g, data=thresholds_polydisk_report)
    r_key = str(d_row["roots_at_first"][0])
    extra = f" | capped: {d_row['capped_status']}" if d_row["beyond_unit_disk"] else ""
    print(f"  [{label}] S={d_row['S']}, g={d_row['g']}: tri={d_row['triangle_m']}, Real-part={d_row['real_part_certified_m']} ({d_row['real_part_status']}), "
          f"Polydisk=[{d_row['last_safe_m']}, {d_row['first_zero_disk_m']}] (root {r_key}, b={d_row['coefficients'][r_key]}){extra}")

svg_cmp = svg_radius_comparison(
    windows_report["charts"],
    thresholds_real_part_report["rows"],
    selected=(selected_chart["S"], selected_chart["g"]),
    threshold_polydisk_rows=thresholds_polydisk_report["rows"],
)
display_svg_if_available(
    svg_cmp,
    "SVG comparison figure (Triangle vs Real-part vs Polydisk, XML-validated) generated; rendered automatically in Jupyter/Colab.",
)
svg_disks = svg_two_disks_face_criterion(sel_polydisk)
display_svg_if_available(
    svg_disks,
    "SVG two-disks face-criterion figure (XML-validated) generated; rendered automatically in Jupyter/Colab.",
)
""",
        )
    else:
        cell_sec03 = _code_cell("sec03-thr-defs", thr_code)

    cell_sec04 = _code_cell(
        "sec04-code",
        """
sym_report = orbit_analysis()
print("Four rational moment identities (k=0..3):", sym_report["four_rational_moments"])
print("Generic point: group_order =", sym_report["group_order"],
      "| tested =", sym_report["group_elements_tested"],
      "| distinct_orbit_size =", sym_report["distinct_orbit_size"],
      "| strict_representatives =", sym_report["strict_representatives"],
      "| conjugated =", sym_report["conjugated"])
wc = sym_report["wall_control"]
print("Early-exit wall control:", wc["status"],
      "| group_order =", wc["group_order"],
      "| tested =", wc["group_elements_tested"],
      "| distinct_orbit_size =", wc["distinct_orbit_size"])
sc = sym_report["stabilizer_control"]
print("Non-trivial stabilizer control:", sc["status"],
      "| tested =", sc["group_elements_tested"],
      "| stabilizer_order =", sc["stabilizer_order"],
      "| distinct_orbit_size =", sc["distinct_orbit_size"])
z0c = sym_report["z0_zero_control"]
print("Z_0 = 0 control:", z0c["status"], "| tested =", z0c["group_elements_tested"], "| reasons =", z0c["wall_reasons"])
print("Zero vector rejected:", sym_report["zero_vector_rejected"])

svg_grid = svg_sixty_four_grid(sym_report["decisions"])
display_svg_if_available(
    svg_grid,
    "64-element Gamma SVG grid (XML-validated) generated; rendered automatically in Jupyter/Colab.",
)
""",
    )

    cell_sec06_defs = _code_cell("sec06-verifier-defs", ver_code)

    cell_sec06_pack = _code_cell(
        "sec06-pack",
        """
print(f"Preparing export: MODE={MODE!r}, INCLUDE_BRANCH_RADII={INCLUDE_BRANCH_RADII!r}, SELECTED=({SELECTED_S}, {SELECTED_G})")
archive_path, evidence_summary = pack_evidence(
    mode=MODE,
    include_branch_radii=INCLUDE_BRANCH_RADII,
    selected=(list(SELECTED_S), int(SELECTED_G)),
    notebook_manifest=BUILD_CELL_MANIFEST,
)
require(
    evidence_summary["chart_reference_sha256"] == EXPECTED_CHART_REFERENCE_SHA256,
    f"Chart reference SHA-256 mismatch: {evidence_summary['chart_reference_sha256']} != {EXPECTED_CHART_REFERENCE_SHA256}",
)
require(
    evidence_summary["local_sha256"] == EXPECTED_LOCAL_SHA256,
    f"Local evidence SHA-256 mismatch: {evidence_summary['local_sha256']} != {EXPECTED_LOCAL_SHA256}",
)
require(
    evidence_summary["real_part_bounds_sha256"] == EXPECTED_REAL_PART_SHA256,
    f"Real-part SHA-256 mismatch: {evidence_summary['real_part_bounds_sha256']} != {EXPECTED_REAL_PART_SHA256}",
)
require(
    evidence_summary["polydisk_radii_sha256"] == EXPECTED_BRANCH_POLYDISK_SHA256,
    f"Polydisk JSON SHA-256 mismatch: {evidence_summary['polydisk_radii_sha256']} != {EXPECTED_BRANCH_POLYDISK_SHA256}",
)
require(
    evidence_summary["polydisk_radii_csv_sha256"] == EXPECTED_BRANCH_POLYDISK_CSV_SHA256,
    f"Polydisk CSV SHA-256 mismatch: {evidence_summary['polydisk_radii_csv_sha256']} != {EXPECTED_BRANCH_POLYDISK_CSV_SHA256}",
)
require(
    evidence_summary["result_sha256"] == EXPECTED_RESULT_SHA256[MODE],
    f"Result SHA-256 mismatch for MODE={MODE}: {evidence_summary['result_sha256']} != {EXPECTED_RESULT_SHA256[MODE]}",
)
print("Canonical SHA-256 check: MATCH")
print("External digest file:   ", f"{archive_path.name}.sha256")
print("Note: notebook code manifest is build-declared only; audit against .ipynb externally with:")
print(f"  python3 -m arithmon_k3 audit {archive_path.name} --notebook K3_One_Surface_Sixty_Windows.ipynb")
""",
    )

    scientific_cells = [cell_sec01, cell_sec02, cell_sec03, cell_sec04, cell_sec06_defs, cell_sec06_pack]
    manifest_entries = [
        {
            "id": cell["id"],
            "sha256": sha256_bytes("".join(cell["source"]).encode("utf-8")),
        }
        for cell in scientific_cells
    ]
    build_cell_manifest = {
        "manifest_version": "arithmon.k3.notebook/1",
        "package_version": PACKAGE_VERSION,
        "schema_version": SCHEMA_VERSION,
        "include_branch_radii": include_branch_radii,
        "encoding": "utf-8",
        "line_ending": "LF",
        "config_cell_id": _stable_id("config"),
        "verification_constants_cell_id": _stable_id("verification-constants"),
        "scientific_cells": manifest_entries,
        "scientific_cells_aggregate_sha256": sha256_bytes(canonical_json_bytes(manifest_entries)),
    }

    # Separate user-modifiable config cell (excluded from scientific_cells manifest!)
    cell_config = _code_cell(
        "config",
        """
# User-modifiable configuration (changing these values does NOT invalidate the scientific cell manifest).
# No network access happens in 'offline' mode.
MODE = 'offline'  # 'offline' | 'quick' | 'atlas'

# Interactive chart selector for Sections 02 and 03 (no ipywidgets required).
# Try: (3, 4, 5), g=0 (tightest, 261/262) | (3, 4, 5), g=2 (281 -> 282 -> 283) | (1, 2, 4), g=3 (beyond r=1: 68216/68217).
SELECTED_S = (1, 2, 4)
SELECTED_G = 3
""",
    )

    # Separate non-circular build verification constants cell
    cell_constants = _code_cell(
        "verification-constants",
        f"""
# Build-time verification constants (separate from user config and scientific code to avoid hash cycles).
INCLUDE_BRANCH_RADII = {include_branch_radii!r}
EXPECTED_CHART_REFERENCE_SHA256 = {CHART_REFERENCE_SHA256!r}
EXPECTED_LOCAL_SHA256 = {local_sha!r}
EXPECTED_REAL_PART_SHA256 = {bt1_sha!r}
EXPECTED_REAL_PART_CSV_SHA256 = {bt1_csv_sha!r}
EXPECTED_BRANCH_POLYDISK_SHA256 = {bt2_sha!r}
EXPECTED_BRANCH_POLYDISK_CSV_SHA256 = {bt2_csv_sha!r}
EXPECTED_RESULT_SHA256 = {pprint.pformat(expected_results, sort_dicts=True, width=100)}
BUILD_CELL_MANIFEST = {pprint.pformat(build_cell_manifest, sort_dicts=True, width=100)}
""",
    )

    cells: list[dict] = [
        _md_cell(
            "intro",
            f"""
# ARITHMON / K3 — Coordinate geometry
## One Surface, Sixty Windows

**Standalone public reproducibility edition · `{PACKAGE_VERSION}` ({profile_label})**

Explore sixty coordinate descriptions of one exact point on a smooth K3 surface in $\\mathbb{{P}}^5$, compare three radius guarantees (triangle bound, real-part bound, and exact polydisk brackets), inspect the 64-element symmetry group $\\Gamma$, and check which parts of the published atlas you can reproduce on your own machine.

- **Pinned public atlas reference**: [Arithmon/K3 @ `{PUBLIC_COMMIT[:12]}`](https://github.com/Arithmon/K3/tree/{PUBLIC_COMMIT}) (`{PUBLIC_COMMIT}`)
- **Archival v2 deposit (concept DOI)**: [10.5281/zenodo.22047469](https://doi.org/10.5281/zenodo.22047469) *(applies to the existing deposited v2 atlas only; this notebook has no separate DOI)*
- **Results index**: [docs/RESULTS_INDEX.md](https://github.com/Arithmon/K3/blob/{PUBLIC_COMMIT}/docs/RESULTS_INDEX.md)

**What changes when the chart changes?** The surface and the squared point stay fixed. The free coordinates change, so the first branch obstruction can occur at a different radius. Try `SELECTED_S = [3, 4, 5]` with `SELECTED_G = 0`, then change the gauge to `2`. Look for the first grid step at which the triangle estimate becomes conservative.

**Offline by default.** Execute in a fresh Python 3.11+ kernel (or plain Python): `MODE = 'offline'` uses the Python standard library only — **no network access, no Google account, no Drive mount, no package installation, and no private data**.

| `MODE` | What is verified | Requirements & indicative cost |
|---|---|---|
| `offline` *(default)* | K3 smoothness (20 Vandermonde minors), exact point + $10^{{-9}}$ mutation, 60 charts (`bisection == isqrt`, 45 distinct radii), real-part and polydisk criteria (60 consecutive `1/65536` brackets, Sturm ≡ Bernstein), 64 $\\Gamma$-elements + wall/stabilizer/$Z_0=0$ controls, XML-validated SVGs + CSVs + receipt ZIP | Python 3.11+ stdlib only (runtime varies) |
| `quick` | Above + pinned `verification/verify.py --quick` (`0` replayed, `0` recomputed, `3` hashed only, `18` upstream pins with `5` declared stale) | Network, Git, NumPy, SymPy, **`mpmath==1.3.0`** (~5 s) |
| `atlas` | Above + full `verification/verify.py` (`5` replayed [`39` checks, `17` negative controls], `1` recomputed [`71,807,792` boxes, `10` identical fields], `3` hashed only) | Same; observed past Colab runs: ~4 min 20 s and ~8 min 27 s *(observations only)* |

The three expensive certificates (`bridge_atlas_panel`, `bridge_metric_path`, `face_traversal_leaf`) are verified **by SHA-256 hash only** and are never presented as recomputations. `metric.status = "NOT_INCLUDED"` and `g2_in_verdict = false`.

*Deterministic rebuild:* `python3 build_notebook.py` (or CLI: `python3 -m arithmon_k3 run --mode offline --out out`).
""",
        ),
        cell_config,
        cell_constants,
        _md_cell(
            "sec01-why-k3",
            """
### 01 / Why is this a K3?

Fix the six pairwise distinct parameters $\\mu = (1, 2, 3, 5, 7, 11)$ and consider the projective variety $X \\subset \\mathbb{P}^5(\\mathbb{C})$ cut out by the three diagonal quadrics
$$Q_k(Z) = \\sum_{j=0}^{5} \\mu_j^k Z_j^2 = 0, \\qquad k = 0, 1, 2.$$

1. **Smoothness everywhere (rank 3 Jacobian).** The complex Jacobian of $(Q_0, Q_1, Q_2)$ is the $3 \\times 6$ matrix $M(Z) = [2 \\mu_j^k Z_j]$. For any triple $S = \\{i, j, k\\}$, its $3 \\times 3$ minor factors as
   $$\\det M_S(Z) = 8 Z_i Z_j Z_k \\, (\\mu_j - \\mu_i)(\\mu_k - \\mu_i)(\\mu_k - \\mu_j).$$
   A support of size at most three would force the zero vector by Vandermonde nonsingularity; hence every point of $X$ has at least four nonzero coordinates, giving $\\operatorname{rank} M(Z) = 3$ everywhere and complex dimension $5 - 3 = 2$.
2. **Trivial canonical bundle (adjunction).** $K_X \\cong \\mathcal{O}_X(2 + 2 + 2 - 6) = \\mathcal{O}_X$.
3. **Vanishing irregularity $H^1(X, \\mathcal{O}_X) = 0$.** Follows from the Lefschetz hyperplane theorem for smooth complete intersections (or the Koszul resolution in $\\mathbb{P}^5$). Hence $X$ is a smooth K3 surface *(references: Hartshorne, Algebraic Geometry, II.8 & III Ex. 5.5; Griffiths & Harris, Ch. 1/4; Huybrechts, Lectures on K3 Surfaces, Ch. 1; `paper/certified_k3_atlas.md`, Sec. 2.2)*.
4. **One exact rational-squared point.** Set $P(t) = \\prod_{j=0}^{5}(t - \\mu_j)$ and $w_j = 1 / P'(\\mu_j) \\in \\mathbb{Q} \\setminus \\{0\\}$. The **squares** $w_j = Z_j^2$ are rational while the projective point $[Z] \\in X \\subset \\mathbb{P}^5(\\mathbb{C})$ has complex coordinates. Perturbing $w_0$ by $+10^{-9}$ must immediately break the moment equations and be rejected.
""",
        ),
        cell_sec01,
        _md_cell(
            "sec02-sixty-choices",
            """
### 02 / One point, sixty choices

Choose three solved indices $S \\subset \\{0,\\dots,5\\}$ and a gauge index $g \\notin S$ ($Z_g = 1$); the remaining two indices $J$ are free coordinates ($\\binom{6}{3} \\cdot 3 = 60$ charts). Setting $y_j = w_j / w_g$ and solving the $3 \\times 3$ Vandermonde system by Lagrange interpolation yields
$$z_i^2 = \\sum_{j \\notin S} A_{ij} z_j^2, \\qquad A_{ij} = -\\prod_{k \\in S \\setminus \\{i\\}} \\frac{\\mu_j - \\mu_k}{\\mu_i - \\mu_k}.$$

Under complex relative perturbations $z_j \\mapsto z_j(1 + d_j)$ with $|d_j| \\le r$ on the two free coordinates, each normalized radicand changes by at most $c_i r(2+r)$, with $C = \\max_{i \\in S} c_i$.

**Sufficient triangle inequality (checked before any square root):**
$$C \\, r \\, (2 + r) < 1 \\quad \\Longrightarrow \\quad \\forall i \\in S,\\ |R_i(d) - 1| < 1 \\text{ on } \\{|d_j| \\le r\\}.$$

We preserve all **60 historical dyadic grid values** ($r = m / 65536$), verifying `radius_bisection == radius_isqrt`, the first rejected step, extremes `261/65536` and `35553/65536`, **45 distinct radii**, and exact historical `chart_reference` SHA-256 `d0fd3a69…`.

> **Relative coordinates vs. geodesic distance.** These radii measure relative coordinate perturbations $|d_j| \\le r$ at a single point $w$ (varying by a factor $35553/261 \\approx 136.2$ across charts at the *same* point). They are **not** intrinsic geodesic distances and do **not** certify global coverage.
""",
        ),
        cell_sec02,
    ]

    if include_branch_radii:
        cells.append(
            _md_cell(
                "sec03-branch-thresholds",
                """
### 03 / When the certificate stops before the geometry does *(real-part and polydisk criteria, closing all 60 charts)*

> The real-part test gives a sufficient bound up to radius 1/2. The face test locates the first disk containing a zero on the full dyadic grid.

Write $x = 1 + d_1$, $y = 1 + d_2$ ($|d_1|, |d_2| \\le r$), so each normalized radicand takes the exact form
$$R_i(x, y) = 1 + b(x^2 - 1) + c(y^2 - 1) = (1 - b - c) + b x^2 + c y^2$$
with nonzero real rationals $b, c$ and nonzero gauge term $1 - b - c = b_{i,g}$ (verified across all 180 rows; hence $\\nabla R_i = (2bx, 2cy) \\neq 0$ at every zero, so every zero obstructs a holomorphic square root on a neighborhood).

1. **real-part criterion (`real_part_bounds`, $r \\le 1/2$):** Minimizing $\\operatorname{Re} R_i$ on $|d_j| \\le r \\le 1/2$ gives $1 - 2C_i r + T_i r^2$, closing `54` charts exactly and leaving `6` `lower_bound` charts open beyond $r = 1/2$.
2. **Polydisk face-reduction criterion (`polydisk_radii`, all 60 charts):** Any zero of $R_i$ inside the closed polydisk $\\{|x-1| \\le r,\\ |y-1| \\le r\\}$ continues along a straight segment in $x$ (choosing a continuous square root $y$ of $w = (b+c-1-bx^2)/c$, joining through its $\\le 2$ zeros) until it exits through at least one of the two faces $|x-1|=r$ or $|y-1|=r$. On $|x-1|=r$ with $t = \\cos\\theta \\in [-1, 1]$, $U = \\operatorname{Re} w$, $H = |w|^2$, avoiding a zero is algebraically equivalent to
   $$N = H + (1 - r^2)^2 - 2U > 0, \\qquad P = N^2 - 4 r^4 H > 0, \\qquad \\text{and for } r > 1:\\ L = H - (r^2 - 1)^2 > 0,$$
   all polynomials of degree $\\le 4$ in $t$. Testing **both** orientations ($b \\leftrightarrow c$) yields a monotone polydisk criterion (even though a single face need not be monotone) checked independently by **rational Sturm chains** and **exact Bernstein subdivision**.
3. **All 60 charts closed on grid $1/65536$:** `60` consecutive grid brackets `(last_safe_m, first_zero_disk_m)` (not closed-form continuous radii), reproducing all `54/54` Real-part `exact_grid` charts and achieving **`59/60` strict improvements** over the triangle bound. Notice that beyond $r = 1/2$, the first zero can be genuinely **non-real complex**, so we always write *“first disk containing a zero”* (never *“real zero”*).

**Three canonical worked examples (linked by `(S, g)`):**
- **`S = (3,4,5), g = 0, i = 5`:** $b = (-80, 45)$ — triangle bound **`261`**, Real-part **`261`**, Polydisk **`[261, 262]`** (only chart where triangle is already grid-sharp).
- **`S = (3,4,5), g = 2, i = 5`:** $b = (36, -80)$ — triangle bound **`281`**, Real-part **`282`**, Polydisk **`[282, 283]`** (1-step separation).
- **`S = (1,2,4), g = 3, i = 1` (beyond $r = 1/2$ and $r = 1$):** $b = (27/40, -1/20)$ — triangle **`35553`**, Real-part **`35553`** (`lower_bound`), Polydisk capped view ($m \\le 65536$): **`no zero through r=1`** (does **not** fail at `65537`), Polydisk extended grid: **`last_safe_m = 68216`**, **`first_zero_disk_m = 68217`** (genuine non-real complex zero!).
""",
            )
        )
    cells.append(cell_sec03)

    cells.extend(
        [
            _md_cell(
                "sec04-gamma-group",
                """
### 04 / Sixty-four group elements

The finite symmetry group $\\Gamma$ acting on $X \\subset \\mathbb{P}^5(\\mathbb{C})$ has order $64 = 32 \\times 2$ (32 projective sign changes on $(Z_1,\\dots,Z_5)/Z_0$ times complex conjugation). For the complex-squared generic point $Z_j^2 = (1 + i\\mu_j) / P'(\\mu_j)$, four rational moment identities hold ($k=0..3$), all **64 images are distinct**, and **exactly 1** enters the strict fundamental domain $D^\\circ$.

On walls we strictly separate `group_order` (`64`), `group_elements_tested` (`0` when halted early before enumeration), and `distinct_orbit_size` (`null` unless justified; `32` with `stabilizer_order = 2` on the real-squared point $w_j = 1/P'(\\mu_j)$ after enumerating all 64 group elements). We also test an exact $Z_0 = 0$ surface point and reject the zero vector.
""",
            ),
            cell_sec04,
            _md_cell(
                "sec05-domain-to-surface",
                """
### 05 / From the strict domain to the whole surface

Define the open subset $U = \\bigcup_{\\gamma \\in \\Gamma} \\gamma(D^\\circ) \\subset X \\setminus \\{Z_0 = 0\\}$ — the **dense open union of translates of the strict domain**.

- Each holomorphic ratio $f_j = Z_j / Z_0$ is non-constant on the connected irreducible smooth K3 surface $X \\setminus \\{Z_0 = 0\\}$ (if $f_j$ were constant, the sign symmetry $Z_j \\mapsto -Z_j$ on $X$ would force $Z_j \\equiv 0$, contradicting the exact point $w_j \\neq 0$ from Section 01).
- By the open mapping theorem for non-constant holomorphic functions, each real wall $\\{\\operatorname{Re}(f_j) = 0\\}$ or $\\{\\operatorname{Im}(f_1) = 0\\}$ has empty interior; likewise $\\{Z_0 = 0\\} \\cap X$ is nowhere dense. Hence $U$ is dense and open in $X$.
- Off the walls, the 5 signs of $\\operatorname{Re}(Z_j/Z_0)$ and the sign of $\\operatorname{Im}(Z_1/Z_0)$ uniquely fix an element of $\\Gamma$ mapping the point into $D^\\circ$.
- **Topological implication (strictly separate from Section 04's single-orbit check):** if a finite family of closed (compact) sets covers $D^\\circ$, the union of their 64 $\\Gamma$-translates is closed and contains the dense open union $U$, hence equals all of $X$.
""",
            ),
            _md_cell(
                "sec06-verify-export",
                f"""
### 06 / Verify and export

- **`MODE = 'offline'`** *(default)*: zero network calls; writes a 1.0.0rc3 receipt ZIP (`result.json`, `receipt.json`, `environment.json`, `sixty_windows_table.csv`, optional `real_part_bounds.csv` + `polydisk_radii.csv`, XML-validated SVGs, `README_RECEIPT.txt`, `SHA256SUMS`) plus external `<archive>.sha256`.
- **`MODE = 'quick'` / `'atlas'`**: fetches pinned commit `{PUBLIC_COMMIT}` (`verification/verify.py` SHA `{VERIFIER_SHA256}`), requires `mpmath==1.3.0`, `numpy`, `sympy`, and fails explicitly on any error (never falling back silently to `offline`). Historical Colab Atlas observations: ~4 min 20 s (`259.8 s`) and ~8 min 27 s (`507.2 s`).
- **Provenance honesty**: the running notebook records the **build-declared** scientific cell manifest (`runtime_self_verification = False`). Verify against the actual `.ipynb` file externally via `python3 -m arithmon_k3 audit <archive.zip> --notebook K3_One_Surface_Sixty_Windows.ipynb`.
""",
            ),
            cell_sec06_defs,
            cell_sec06_pack,
            _code_cell(
                "sec06-colab-download",
                """
# Explicit Colab download (disabled by default; no Google Drive mount).
DOWNLOAD = False
if DOWNLOAD:
    from google.colab import files  # type: ignore
    files.download(str(archive_path))
""",
            ),
        ]
    )

    nb = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": {
                "name": "python3",
                "display_name": "Python 3",
                "language": "python",
            },
            "language_info": {
                "name": "python",
                "version": "3.11",
            },
        },
        "cells": cells,
    }
    return nb, build_cell_manifest


def build_notebook_dict(*, include_branch_radii: bool = True) -> dict:
    nb, _ = build_notebook_and_manifest(include_branch_radii=include_branch_radii)
    return nb


def write_notebook(output_path: Path, *, include_branch_radii: bool = True, write_manifest: bool = True) -> str:
    nb, cell_manifest = build_notebook_and_manifest(include_branch_radii=include_branch_radii)
    payload = (json.dumps(nb, indent=1, ensure_ascii=False) + "\n").encode("utf-8")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_bytes(payload)
    nb_sha = hashlib.sha256(payload).hexdigest()
    if write_manifest:
        ext_manifest = {
            "notebook_filename": output_path.name,
            "notebook_sha256": nb_sha,
            "notebook_outputs_clean": True,
            "build_declared_manifest": cell_manifest,
        }
        manifest_path = output_path.with_name(f"{output_path.stem}.manifest.json")
        manifest_path.write_text(json.dumps(ext_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return nb_sha


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministically generate K3_One_Surface_Sixty_Windows.ipynb (1.0.0rc3)")
    parser.add_argument(
        "--charts-only",
        action="store_true",
        help="Build chart-only edition without branch-radius comparisons",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "K3_One_Surface_Sixty_Windows.ipynb",
        help="Destination .ipynb path",
    )
    args = parser.parse_args(argv)
    digest = write_notebook(args.out, include_branch_radii=not args.charts_only, write_manifest=True)
    print(f"{digest}  {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
