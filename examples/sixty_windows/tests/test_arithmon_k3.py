"""Comprehensive unit, mathematical edge-case, XML, manifest, adversarial (post-rehash), and standalone notebook tests (stdlib only)."""
from __future__ import annotations

from fractions import Fraction as F
from itertools import combinations
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from arithmon_k3 import (
    EXPECTED_DECLARED_STALE_PINS,
    EXPECTED_DISTINCT_RADII,
    EXPECTED_POLYDISK_CSV_SHA256,
    GRID_DENOMINATOR,
    CHART_REFERENCE_SHA256,
    REAL_PART_CSV_SHA256,
    REAL_PART_JSON_SHA256,
    MU,
    audit,
    real_part_bounds_csv,
    polydisk_radii_csv,
    build_chart_reference,
    classify_orbit_point,
    compute_real_part_bounds,
    compute_polydisk_radii,
    edge_clear_bernstein,
    edge_hits_sturm,
    inspect_chart_thresholds,
    inspect_polydisk_radii,
    inspect_window,
    pack_evidence,
    parse_atlas_log,
    polydisk_has_zero_bernstein,
    polydisk_has_zero_sturm,
    radius_bisection,
    radius_isqrt,
    root_closed_sturm,
    svg_radius_comparison,
    svg_sixty_four_grid,
    svg_sixty_windows,
    svg_two_disks_face_criterion,
    orbit_analysis,
    validate_svg_xml,
    verify_notebook_against_manifest,
    verify_surface_point,
    verify_vandermonde_smoothness,
    windows_detailed,
)
from arithmon_k3.verifier import HASH_ONLY_PREFIXES, canonical_json_bytes, sha256_bytes

ROOT = Path(__file__).resolve().parents[1]


def _make_zip(
    path: Path,
    members: dict[str, bytes],
    *,
    auto_sums: bool = True,
    extra_entries: list[tuple[str, bytes]] | None = None,
) -> Path:
    data = dict(members)
    if auto_sums:
        sums = "".join(f"{sha256_bytes(b)}  {k}\n" for k, b in sorted(data.items())).encode("utf-8")
        data["SHA256SUMS"] = sums
    with ZipFile(path, "w", ZIP_DEFLATED) as zf:
        for name, content in data.items():
            zf.writestr(name, content)
        for name, content in (extra_entries or []):
            zf.writestr(name, content)
    return path


def _rehash_and_pack(zip_path: Path, out_path: Path, mutate_fn) -> Path:
    """Copy a valid receipt ZIP, apply mutate_fn(members, result, receipt), regenerate ALL internal SHAs, and repack."""
    with ZipFile(zip_path) as zf:
        members = {n: zf.read(n) for n in zf.namelist() if n != "SHA256SUMS"}
    result = json.loads(members["result.json"].decode("utf-8"))
    receipt = json.loads(members["receipt.json"].decode("utf-8"))
    mutate_fn(members, result, receipt)
    if "result.json" in members:
        res_bytes = canonical_json_bytes(result)
        members["result.json"] = res_bytes
        receipt["result_sha256"] = sha256_bytes(res_bytes)
        if isinstance(result.get("local"), dict):
            receipt["local_sha256"] = sha256_bytes(canonical_json_bytes(result["local"]))
            bt1 = result["local"].get("real_part_bounds")
            if isinstance(bt1, dict) and bt1.get("status") != "NOT_INCLUDED":
                receipt["real_part_bounds_sha256"] = sha256_bytes(canonical_json_bytes(bt1))
            bt2 = result["local"].get("polydisk_radii")
            if isinstance(bt2, dict) and bt2.get("status") != "NOT_INCLUDED":
                receipt["polydisk_radii_sha256"] = sha256_bytes(canonical_json_bytes(bt2))
    if "real_part_bounds.csv" in members:
        receipt["real_part_bounds_csv_sha256"] = sha256_bytes(members["real_part_bounds.csv"])
    if "polydisk_radii.csv" in members:
        receipt["polydisk_radii_csv_sha256"] = sha256_bytes(members["polydisk_radii.csv"])
    if "receipt.json" in members:
        members["receipt.json"] = canonical_json_bytes(receipt)
    return _make_zip(out_path, members, auto_sums=True)


def _sample_atlas_log(mode: str) -> str:
    lines = ["Certified K3 atlas — verification"]
    if mode == "quick":
        lines.append("  (replay skipped: --quick)")
    else:
        lines.extend([
            "  PASS     open_chart_theorem  [replay] checks 8/8 · negative controls 6/6",
            "  PASS     quantitative_atlas  [replay] checks 8/8 · negative controls 2/2",
            "  PASS     glue_obligations  [replay] checks 8/8 · negative controls 3/3",
            "  PASS     smoothness_and_transitions  [replay] checks 9/9 · negative controls 3/3",
            "  PASS     sigma_floor_correction  [replay] checks 6/6 · negative controls 3/3",
            "  PASS     atlas_coverage  [recompute] 10 fields identical, 71807792 boxes recomputed",
        ])
    for cert, pref in HASH_ONLY_PREFIXES.items():
        lines.append(f"  PASS     {cert}  [hash] {pref}…")
    for pid, p, s in EXPECTED_DECLARED_STALE_PINS:
        lines.append(f"  declared {pid}: pinned {p}…, shipped {s}… — note")
    lines.extend([
        "  PASS     upstream pins  [18 pins checked against the shipped bytes, 5 declared stale]",
        "  PASS     results index  [every row agrees with what this command does]",
        "  PASS     paper hash table  [9 rows read across 3 files, all matching]",
        "",
        "VERDICT: PASS — 0 replayed, 0 recomputed, 3 hashed"
        if mode == "quick"
        else "VERDICT: PASS — 5 replayed, 1 recomputed, 3 hashed",
    ])
    return "\n".join(lines) + "\n"


def _execute_notebook_standalone(
    nb_path: Path,
    cwd: Path,
    *,
    mode_override: str | None = None,
    selected_override: tuple[tuple[int, int, int], int] | None = None,
) -> tuple[str, list[Path]]:
    """Run every code cell of an .ipynb in a fresh isolated Python process outside any repository."""
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    blocks = []
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        code = "".join(cell["source"])
        if cell.get("id") == "k3-config":
            if mode_override is not None:
                code = code.replace("MODE = 'offline'", f"MODE = {mode_override!r}")
            if selected_override is not None:
                code = code.replace("SELECTED_S = (1, 2, 4)", f"SELECTED_S = {selected_override[0]!r}")
                code = code.replace("SELECTED_G = 3", f"SELECTED_G = {selected_override[1]!r}")
        blocks.append(code)
    script = "\n\n# --- CELL ---\n\n".join(blocks)
    env = {
        "PATH": os.environ.get("PATH", ""),
        "HOME": str(cwd),
        "PYTHONHASHSEED": "0",
        "PYTHONNOUSERSITE": "1",
    }
    proc = subprocess.run(
        [sys.executable, "-I", "-c", script],
        cwd=str(cwd),
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if proc.returncode != 0:
        raise AssertionError(f"Notebook execution failed (rc={proc.returncode}):\n{proc.stdout}")
    return proc.stdout, sorted(cwd.glob("*.zip"))


class TestExactMathematicsAndPolydiskProof(unittest.TestCase):
    def test_k3_smoothness_and_surface_point(self):
        sm = verify_vandermonde_smoothness()
        self.assertEqual(sm["triples_checked"], 20)
        self.assertTrue(sm["all_vandermonde_minors_nonzero"])
        self.assertEqual(sm["jacobian_rank_everywhere_on_X"], 3)
        self.assertEqual(sm["complex_dimension"], 2)

        res = verify_surface_point()
        self.assertEqual(res["mu"], list(MU))
        self.assertEqual(res["moments"], ["0", "0", "0"])
        self.assertTrue(res["mutation_rejected"])

    def test_historical_chart_reference_and_real_part_shas_preserved(self):
        v04 = build_chart_reference()
        self.assertEqual(sha256_bytes(canonical_json_bytes(v04)), CHART_REFERENCE_SHA256)

        v1 = compute_real_part_bounds()
        self.assertEqual(sha256_bytes(canonical_json_bytes(v1)), REAL_PART_JSON_SHA256)
        self.assertEqual(sha256_bytes(real_part_bounds_csv(v1["rows"]).encode("utf-8")), REAL_PART_CSV_SHA256)

    def test_sixty_windows_bisection_isqrt_extremes_and_45_distinct(self):
        detail = windows_detailed()
        self.assertEqual(detail["chart_count"], 60)
        self.assertEqual(detail["distinct_radii_count"], EXPECTED_DISTINCT_RADII)
        self.assertEqual(detail["smallest"]["radius"], "261/65536")
        self.assertEqual(detail["largest"]["radius"], "35553/65536")
        for row in detail["charts"]:
            C = F(row["C"])
            r = F(row["radius"])
            self.assertEqual(radius_bisection(C), r)
            self.assertEqual(radius_isqrt(C), r)
            self.assertLess(C * r * (2 + r), 1)
            if r < 1:
                r_next = r + F(1, GRID_DENOMINATOR)
                self.assertGreaterEqual(C * r_next * (2 + r_next), 1)

    def test_sturm_edge_cases_and_face_reduction_negative_controls(self):
        # 1. Sturm edge cases: zero poly, constants, repeated roots, boundary roots, p'(+-1)=0
        self.assertTrue(root_closed_sturm([]))
        self.assertFalse(root_closed_sturm([F(5)]))
        self.assertFalse(root_closed_sturm([F(-5)]))
        self.assertTrue(root_closed_sturm([F(1, 4), F(-1), F(1)]))  # (t - 1/2)^2
        self.assertTrue(root_closed_sturm([F(-1, 8), F(3, 4), F(-3, 2), F(1)]))  # (t - 1/2)^3
        self.assertFalse(root_closed_sturm([F(2), F(2), F(1)]))  # (t+1)^2 + 1
        self.assertFalse(root_closed_sturm([F(4), F(-4), F(1)]))  # (t-2)^2

        # 2. Orientation asymmetry: face 1 hits while face 2 is clear (proves both faces needed)
        self.assertTrue(edge_hits_sturm(F(1, 100), F(100), F(1, 10)))
        self.assertFalse(edge_hits_sturm(F(100), F(1, 100), F(1, 10)))
        self.assertFalse(edge_clear_bernstein(F(1, 100), F(100), F(1, 10)))
        self.assertTrue(edge_clear_bernstein(F(100), F(1, 100), F(1, 10)))

        # 3. Single-face non-monotonicity vs polydisk monotonicity
        self.assertTrue(edge_hits_sturm(F(100), F(1, 2), F(2)))
        self.assertFalse(edge_hits_sturm(F(100), F(1, 2), F(21, 10)))
        self.assertTrue(edge_hits_sturm(F(1, 2), F(100), F(21, 10)))

        # 4. Sign condition L > 0 for r > 1 when w = 0 (N > 0 and P > 0 alone would miss this!)
        self.assertTrue(edge_hits_sturm(F(1), F(9), F(2)))
        self.assertFalse(edge_clear_bernstein(F(1), F(9), F(2)))

        # 5. Exact r = 1 with w = 0 on face (caught by N = 0)
        self.assertTrue(edge_hits_sturm(F(1), F(4), F(1)))
        self.assertFalse(edge_clear_bernstein(F(1), F(4), F(1)))

    def test_polydisk_radii_all_60_charts_and_worked_examples(self):
        v1 = compute_real_part_bounds()
        v2 = compute_polydisk_radii(real_part_data=v1)
        self.assertEqual(v2["chart_count"], 60)
        self.assertEqual(v2["gauge_rows_verified_nonzero"], 180)
        self.assertEqual(v2["real_part_matches"], 54)
        self.assertEqual(v2["consecutive_brackets_count"], 60)
        self.assertEqual(v2["improved_over_triangle_count"], 59)
        self.assertEqual(
            sha256_bytes(polydisk_radii_csv(v2["rows"]).encode("utf-8")),
            EXPECTED_POLYDISK_CSV_SHA256,
        )

        # Worked example 1: (3,4,5), g=0, i=5 -> b=(-80, 45), 261 -> 262
        r0 = inspect_polydisk_radii((3, 4, 5), 0, data=v2)
        self.assertEqual(r0["coefficients"]["5"], ["-80", "45"])
        self.assertEqual((r0["triangle_m"], r0["last_safe_m"], r0["first_zero_disk_m"]), (261, 261, 262))

        # Worked example 2: (3,4,5), g=2, i=5 -> 281 -> 282 -> 283
        r2 = inspect_polydisk_radii((3, 4, 5), 2, data=v2)
        self.assertEqual((r2["triangle_m"], r2["last_safe_m"], r2["first_zero_disk_m"]), (281, 282, 283))

        # Worked example 3: (1,2,4), g=3, i=1 -> beyond r=1: [68216, 68217], capped "no zero through r=1"
        r_big = inspect_polydisk_radii((1, 2, 4), 3, data=v2)
        self.assertEqual((r_big["last_safe_m"], r_big["first_zero_disk_m"], r_big["roots_at_first"]), (68216, 68217, [1]))
        self.assertEqual(r_big["capped_safe_m"], 65536)
        self.assertEqual(r_big["capped_status"], "no zero through r=1")
        self.assertIsNone(r_big["capped_first_zero_m"])

        # Test EVERY SINGLE ONE of the 60 (S, g) chart selections cleanly by (S, g) key!
        for S in combinations(range(6), 3):
            for g in range(6):
                if g in S:
                    continue
                w_sel = inspect_window(S, g)
                real_part_sel = inspect_chart_thresholds(S, g, data=v1)
                polydisk_sel = inspect_polydisk_radii(S, g, data=v2)
                self.assertEqual(w_sel["S"], list(S))
                self.assertEqual(real_part_sel["S"], list(S))
                self.assertEqual(polydisk_sel["S"], list(S))
                self.assertEqual(polydisk_sel["triangle_m"], real_part_sel["triangle_m"])

    def test_gamma_group_wall_stabilizer_z0_and_zero_vector(self):
        sym = orbit_analysis()
        self.assertEqual(sym["group_order"], 64)
        self.assertEqual(sym["group_elements_tested"], 64)
        self.assertEqual(sym["distinct_orbit_size"], 64)
        self.assertEqual(sym["strict_representatives"], 1)
        self.assertEqual(sym["wall_control"]["group_elements_tested"], 0)
        self.assertIsNone(sym["wall_control"]["distinct_orbit_size"])
        self.assertEqual(sym["stabilizer_control"]["stabilizer_order"], 2)
        self.assertEqual(sym["stabilizer_control"]["distinct_orbit_size"], 32)
        self.assertEqual(sym["z0_zero_control"]["group_elements_tested"], 0)
        with self.assertRaisesRegex(ValueError, "Zero projective vector"):
            classify_orbit_point([F(0)] * 6, [F(0)] * 6)

    def test_all_svgs_parse_strictly_with_elementtree_and_raw_chevron_rejected(self):
        charts = windows_detailed()["charts"]
        v1 = compute_real_part_bounds()
        v2 = compute_polydisk_radii(real_part_data=v1)
        svg1 = svg_sixty_windows(charts, selected=([1, 2, 4], 3))
        svg_cmp = svg_radius_comparison(charts, v1["rows"], selected=([1, 2, 4], 3), threshold_polydisk_rows=v2["rows"])
        svg_disks = svg_two_disks_face_criterion(inspect_polydisk_radii((1, 2, 4), 3, data=v2))
        svg_grid = svg_sixty_four_grid(orbit_analysis()["decisions"])
        for name, svg in (
            ("sixty_windows", svg1),
            ("sixty_windows_comparison", svg_cmp),
            ("two_disks_face_criterion", svg_disks),
            ("sixty_four_images", svg_grid),
        ):
            validate_svg_xml(svg, name)
            self.assertIn('role="img"', svg)
        self.assertIn("Im(Z_1/Z_0)&lt;0", svg_grid)

        # Raw unescaped chevron must be rejected by XML validator
        broken_svg = svg_grid.replace("Im(Z_1/Z_0)&lt;0", "Im(Z_1/Z_0)<0", 1)
        with self.assertRaisesRegex(ValueError, "Malformed SVG XML"):
            validate_svg_xml(broken_svg, "broken.svg")


class TestAdversarialReceiptAuditingPolydisk(unittest.TestCase):
    """Post-rehash adverse mutations (including 1-step v2, raw XML chevron, and notebook manifest checks)."""

    @classmethod
    def setUpClass(cls):
        cls._base_tmp = tempfile.TemporaryDirectory()
        cls._base_dir = Path(cls._base_tmp.name)
        cls.valid_zip, cls.valid_summary = pack_evidence("offline", include_branch_radii=True, output_dir=cls._base_dir)

    @classmethod
    def tearDownClass(cls):
        cls._base_tmp.cleanup()

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)

    def _make_synthetic_network_receipt(self, mode: str) -> Path:
        log_bytes = _sample_atlas_log(mode).encode("utf-8")
        parsed = parse_atlas_log(log_bytes.decode("utf-8"), mode=mode, include_replay_totals=True)

        def _convert(members, result, receipt):
            result["public_atlas"] = parsed
            receipt["mode"] = mode
            receipt["requested_mode"] = mode
            receipt["executed_mode"] = mode
            receipt["effective_parameters"]["mode"] = mode
            receipt["scope_summary"]["atlas_mode"] = mode
            members["atlas.log"] = log_bytes

        return _rehash_and_pack(self.valid_zip, self.dir / f"valid_{mode}.zip", _convert)

    def test_rehashed_display_and_configuration(self):
        def wrong_chart(members, result, receipt):
            receipt["effective_parameters"]["selected_g"] = 999

        def wrong_label(members, result, receipt):
            name = "sixty_windows.svg"
            members[name] = members[name].replace(b"35553", b"99999")
            self.assertIn(b"99999", members[name])

        def wrong_scope(members, result, receipt):
            receipt["scope_summary"]["metric_included"] = True

        for edit, reason in [(wrong_scope, "Inconsistent receipt scope"),
                             (wrong_chart, "Invalid selected chart"),
                             (wrong_label, "Figure mismatch")]:
            altered = _rehash_and_pack(self.valid_zip, self.dir / (edit.__name__ + ".zip"), edit)
            with self.assertRaisesRegex(ValueError, reason):
                audit(altered)

    def test_valid_offline_and_timestamp_and_selection_invariance(self):
        v1 = audit(self.valid_zip)
        self.assertEqual(v1["schema_version"], "arithmon.k3.receipt/1")
        self.assertEqual(v1["integrity_status"], "PASS")
        self.assertEqual(v1["svg_xml_validation"], "PASS")
        self.assertEqual(v1["polydisk_consecutive_brackets"], 60)
        self.assertEqual(v1["polydisk_improved_over_triangle"], 59)

        # Changing selected chart and timestamp keeps result_sha256 strictly invariant!
        zp2, sum2 = pack_evidence("offline", include_branch_radii=True, output_dir=self.dir / "run2", selected=([3, 4, 5], 0))
        self.assertEqual(sum2["result_sha256"], self.valid_summary["result_sha256"])
        self.assertEqual(audit(zp2)["sha256"], v1["sha256"])

    def test_valid_synthetic_quick_and_atlas_offline_audit(self):
        vq = audit(self._make_synthetic_network_receipt("quick"))
        self.assertEqual(vq["mode"], "quick")
        self.assertEqual(vq["declared_stale_pins"], 5)

        va = audit(self._make_synthetic_network_receipt("atlas"))
        self.assertEqual(va["mode"], "atlas")
        self.assertIn("does NOT re-execute 71,807,792", va["atlas_audit_scope_note"])

    def test_provenance_after_rehash(self):
        for key, value in (("execution_context", "unknown"), ("files", {})):
            def mutate(files, result, receipt):
                receipt["program_provenance"][key] = value
            path = _rehash_and_pack(self.valid_zip, self.dir / (key + ".zip"), mutate)
            with self.assertRaisesRegex(ValueError, "execution context|CLI sources"):
                audit(path)

    def test_mutation_polydisk_single_step_post_rehash(self):
        def mut_json(m, r, rec):
            for row in r["local"]["polydisk_radii"]["rows"]:
                if row["S"] == [1, 2, 4] and row["g"] == 3:
                    row["last_safe_m"] = 68217
                    row["first_zero_disk_m"] = 68218
                    break

        bad_json = _rehash_and_pack(self.valid_zip, self.dir / "mut_polydisk_step.zip", mut_json)
        with self.assertRaisesRegex(ValueError, "polydisk_radii"):
            audit(bad_json)

        bad_csv = _rehash_and_pack(
            self.valid_zip,
            self.dir / "mut_polydisk_csv.zip",
            lambda m, r, rec: m.__setitem__(
                "polydisk_radii.csv",
                m["polydisk_radii.csv"].replace(b"68216,68217", b"68217,68218", 1),
            ),
        )
        with self.assertRaisesRegex(ValueError, "polydisk_radii|Polydisk CSV"):
            audit(bad_csv)

    def test_mutation_raw_xml_chevron_in_svg_post_rehash(self):
        bad_svg = _rehash_and_pack(
            self.valid_zip,
            self.dir / "mut_svg_xml.zip",
            lambda m, r, rec: m.__setitem__(
                "sixty_four_images.svg",
                m["sixty_four_images.svg"].replace(b"Im(Z_1/Z_0)&lt;0", b"Im(Z_1/Z_0)<0", 1),
            ),
        )
        with self.assertRaisesRegex(ValueError, "Malformed SVG XML"):
            audit(bad_svg)

    def test_mutation_moment_radius_rejected_limiting_real_part_wall_post_rehash(self):
        # Moment
        bad_m = _rehash_and_pack(
            self.valid_zip,
            self.dir / "mut_m.zip",
            lambda m, r, rec: r["local"]["one_surface"].__setitem__("moments", ["1", "0", "0"]),
        )
        with self.assertRaisesRegex(ValueError, "moment|Surface point"):
            audit(bad_m)

        # Radius
        def mut_rad(m, r, rec):
            r["local"]["sixty_windows"]["smallest"]["radius"] = "262/65536"
            r["local"]["sixty_windows"]["charts"][0]["radius"] = "262/65536"

        with self.assertRaisesRegex(ValueError, "radii|Sixty windows"):
            audit(_rehash_and_pack(self.valid_zip, self.dir / "mut_r.zip", mut_rad))

        # First rejected step
        with self.assertRaisesRegex(ValueError, "Sixty windows"):
            audit(
                _rehash_and_pack(
                    self.valid_zip,
                    self.dir / "mut_rej.zip",
                    lambda m, r, rec: r["local"]["sixty_windows"]["charts"][0].__setitem__("first_rejected_radius", "263/65536"),
                )
            )

        # Limiting root
        with self.assertRaisesRegex(ValueError, "Sixty windows"):
            audit(
                _rehash_and_pack(
                    self.valid_zip,
                    self.dir / "mut_lim.zip",
                    lambda m, r, rec: r["local"]["sixty_windows"]["charts"][0].__setitem__("limiting_roots", [3]),
                )
            )

        # v1 lower_bound -> exact_grid
        def mut_real_part(m, r, rec):
            for row in r["local"]["real_part_bounds"]["rows"]:
                if row["status"] == "lower_bound":
                    row["status"] = "exact_grid"
                    break

        with self.assertRaisesRegex(ValueError, "real_part_bounds"):
            audit(_rehash_and_pack(self.valid_zip, self.dir / "mut_real_part.zip", mut_real_part))

        # Wall representative
        with self.assertRaisesRegex(ValueError, "Sixty-four"):
            audit(
                _rehash_and_pack(
                    self.valid_zip,
                    self.dir / "mut_wall.zip",
                    lambda m, r, rec: r["local"]["sixty_four_images"]["wall_control"].__setitem__("strict_representatives", 1),
                )
            )

    def test_mutation_atlas_counters_quick_scope_fail_before_pass_and_stale_pins(self):
        azip = self._make_synthetic_network_receipt("atlas")
        with self.assertRaisesRegex(ValueError, "public_atlas"):
            audit(
                _rehash_and_pack(
                    azip,
                    self.dir / "mut_rep.zip",
                    lambda m, r, rec: r["public_atlas"].__setitem__("replayed", 4),
                )
            )

        qzip = self._make_synthetic_network_receipt("quick")
        with self.assertRaisesRegex(ValueError, "public_atlas"):
            audit(
                _rehash_and_pack(
                    qzip,
                    self.dir / "mut_qscope.zip",
                    lambda m, r, rec: r["public_atlas"].__setitem__("scope", "atlas"),
                )
            )
        with self.assertRaisesRegex(ValueError, "FAIL"):
            audit(
                _rehash_and_pack(
                    qzip,
                    self.dir / "mut_fail.zip",
                    lambda m, r, rec: m.__setitem__("atlas.log", b"  FAIL     open_chart_theorem\n" + m["atlas.log"]),
                )
            )
        with self.assertRaisesRegex(ValueError, "stale pins"):
            audit(
                _rehash_and_pack(
                    qzip,
                    self.dir / "mut_pin.zip",
                    lambda m, r, rec: m.__setitem__("atlas.log", m["atlas.log"].replace(b"7331ccd075015a66", b"0000000000000000", 1)),
                )
            )
        with self.assertRaisesRegex(ValueError, "Unexpected 1.0.0rc3 file set"):
            audit(_rehash_and_pack(self.valid_zip, self.dir / "mut_miss.zip", lambda m, r, rec: m.pop("two_disks_face_criterion.svg")))

    def test_zip_safety_and_cli_nonzero_under_python_O(self):
        with ZipFile(self.valid_zip) as zf:
            members = {n: zf.read(n) for n in zf.namelist() if n != "SHA256SUMS"}

        with self.assertRaisesRegex(ValueError, "Duplicate filenames"):
            audit(_make_zip(self.dir / "dup.zip", members, extra_entries=[("receipt.json", members["receipt.json"])]))
        with self.assertRaisesRegex(ValueError, "Unsafe path"):
            audit(_make_zip(self.dir / "trav.zip", {**members, "../evil.txt": b"x"}))

        sym_path = self.dir / "sym.zip"
        with ZipFile(sym_path, "w", ZIP_DEFLATED) as zf:
            zi = ZipInfo("link.txt")
            zi.external_attr = 0o120777 << 16
            zf.writestr(zi, b"/etc/passwd")
        with self.assertRaisesRegex(ValueError, "Symlink"):
            audit(sym_path)

        m_dup = dict(members)
        m_dup["receipt.json"] = members["receipt.json"].replace(b'"mode":"offline"', b'"mode":"offline","mode":"offline"')
        with self.assertRaisesRegex(ValueError, "Duplicate JSON key"):
            audit(_make_zip(self.dir / "dupkey.zip", m_dup, auto_sums=True))

        bad = _rehash_and_pack(
            self.valid_zip,
            self.dir / "mut_cli.zip",
            lambda m, r, rec: r["local"]["one_surface"].__setitem__("moments", ["1", "0", "0"]),
        )
        proc = subprocess.run(
            [sys.executable, "-O", "-m", "arithmon_k3", "audit", str(bad)],
            cwd=str(ROOT),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("FAIL", proc.stderr)


class TestNotebookManifestAndStandaloneExecution(unittest.TestCase):
    def test_deterministic_build_external_manifest_code_mutation_and_output_modification(self):
        import build_notebook

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            nb1 = tdir / "nb1.ipynb"
            nb2 = tdir / "nb2.ipynb"
            h1 = build_notebook.write_notebook(nb1, include_branch_radii=True)
            h2 = build_notebook.write_notebook(nb2, include_branch_radii=True)
            self.assertEqual(h1, h2, "Notebook generator is not deterministic")

            # Verify external manifest matches final .ipynb SHA-256
            ext_manifest = json.loads((tdir / "nb1.manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(ext_manifest["notebook_sha256"], h1)
            self.assertTrue(ext_manifest["notebook_outputs_clean"])

            # Standalone isolated execution with a user-changed SELECTED_S / SELECTED_G
            run_dir = tdir / "empty_run"
            run_dir.mkdir()
            stdout, zips = _execute_notebook_standalone(nb1, cwd=run_dir, selected_override=((3, 4, 5), 2))
            self.assertIn("Canonical SHA-256 check: MATCH", stdout)
            self.assertEqual(len(zips), 1)

            # Audit receipt externally WITH the .ipynb -> PASS & outputs_clean=True
            verdict = audit(zips[0], notebook_path=nb1)
            self.assertEqual(verdict["program_execution_context"], "inline_notebook")
            self.assertEqual(verdict["notebook_external_audit"]["notebook_code_status"], "PASS")
            self.assertTrue(verdict["notebook_external_audit"]["notebook_outputs_clean"])

            # 1. Simple output modification (e.g. Jupyter saved output): code PASS, outputs_clean=False!
            nb_out = tdir / "nb_with_output.ipynb"
            nb_data = json.loads(nb1.read_text(encoding="utf-8"))
            for cell in nb_data["cells"]:
                if cell["id"] == "k3-sec01-code":
                    cell["execution_count"] = 1
                    cell["outputs"] = [{"output_type": "stream", "name": "stdout", "text": ["hi\n"]}]
            nb_out.write_text(json.dumps(nb_data, indent=1), encoding="utf-8")
            v_out = audit(zips[0], notebook_path=nb_out)
            self.assertEqual(v_out["notebook_external_audit"]["notebook_code_status"], "PASS")
            self.assertFalse(v_out["notebook_external_audit"]["notebook_outputs_clean"])

            extra = json.loads(nb1.read_text(encoding="utf-8"))
            extra["cells"].append(dict(cell_type="code", id="extra", source=["print(42)"],
                                       outputs=[], execution_count=None, metadata={}))
            extra_path = run_dir / "extra.ipynb"
            extra_path.write_text(json.dumps(extra), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Unexpected notebook code cell layout"):
                audit(zips[0], notebook_path=extra_path)

            # 2. Scientific code mutation: MUST FAIL external manifest audit!
            nb_mut = tdir / "nb_code_mutated.ipynb"
            nb_mut_data = json.loads(nb1.read_text(encoding="utf-8"))
            for cell in nb_mut_data["cells"]:
                if cell["id"] == "k3-sec01-code":
                    cell["source"].append("\n# tampered\n")
            nb_mut.write_text(json.dumps(nb_mut_data, indent=1), encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Scientific code mutation detected"):
                audit(zips[0], notebook_path=nb_mut)

            # 3. Chart-only edition (--charts-only) also executes standalone & audits cleanly
            nb_core = tdir / "nb_core.ipynb"
            build_notebook.write_notebook(nb_core, include_branch_radii=False)
            core_dir = tdir / "core_run"
            core_dir.mkdir()
            stdout_c, zips_c = _execute_notebook_standalone(nb_core, cwd=core_dir)
            self.assertIn("Canonical SHA-256 check: MATCH", stdout_c)
            vc = audit(zips_c[0], notebook_path=nb_core)
            self.assertFalse(vc["include_branch_radii"])
            self.assertEqual(vc["notebook_external_audit"]["notebook_code_status"], "PASS")

    def test_cli_run_and_audit_with_notebook(self):
        import build_notebook

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            out_dir = tdir / "out"
            proc_run = subprocess.run(
                [sys.executable, "-m", "arithmon_k3", "run", "--mode", "offline", "--out", str(out_dir), "--chart", "1-2-4", "--gauge", "3"],
                cwd=str(ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(proc_run.returncode, 0, proc_run.stderr)
            zips = sorted(out_dir.glob("arithmon-k3-1.0.0rc3-*.zip"))
            self.assertEqual(len(zips), 1)
            for fname in (
                "sixty_windows_table.csv",
                "real_part_bounds.csv",
                "polydisk_radii.csv",
                "sixty_windows.svg",
                "sixty_windows_comparison.svg",
                "two_disks_face_criterion.svg",
                "sixty_four_images.svg",
            ):
                self.assertTrue((out_dir / fname).is_file(), f"Missing exported file {fname}")

            proc_aud = subprocess.run(
                [sys.executable, "-m", "arithmon_k3", "audit", str(zips[0])],
                cwd=str(ROOT),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(proc_aud.returncode, 0, proc_aud.stderr)
            self.assertEqual(json.loads(proc_aud.stdout)["status"], "PASS")

            # Passing --notebook on a package_cli receipt must fail with a clear, actionable message
            nb_path = tdir / "dummy.ipynb"
            build_notebook.write_notebook(nb_path, include_branch_radii=True, write_manifest=False)
            with self.assertRaisesRegex(ValueError, "package_cli.*omit --notebook"):
                audit(zips[0], notebook_path=nb_path)


if __name__ == "__main__":
    unittest.main()
