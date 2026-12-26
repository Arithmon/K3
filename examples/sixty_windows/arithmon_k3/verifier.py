"""Pinned public atlas verifier runner and 1.0.0rc3 receipt packer (stdlib only)."""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib.metadata as md
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tempfile
import time
import zipfile

from .experiments import (
    require,
    sixty_windows_table_csv,
    symmetry,
    orbit_analysis,
    verify_vandermonde_smoothness,
    windows_detailed,
)
from .figures import (
    svg_radius_comparison,
    svg_sixty_four_grid,
    svg_sixty_windows,
    svg_two_disks_face_criterion,
    validate_svg_xml,
)
from .thresholds import (
    EXPECTED_POLYDISK_CSV_SHA256,
    REAL_PART_CSV_SHA256,
    REAL_PART_JSON_SHA256,
    POLYDISK_VERSION,
    THRESHOLDS_VERSION,
    real_part_bounds_csv,
    polydisk_radii_csv,
    compute_real_part_bounds,
    compute_polydisk_radii,
    inspect_polydisk_radii,
)

PACKAGE_VERSION = "1.0.0rc3"
SCHEMA_VERSION = "arithmon.k3.receipt/1"
PUBLIC_REPO_URL = "https://github.com/Arithmon/K3.git"
PUBLIC_COMMIT = "5099b353ced04e9d3736ac0be3c874a8af998937"
VERIFIER_SHA256 = "cc1684b488f72c7227e6b31dae4c785b1be22e4c169e04610999a922573ed9c6"
CHART_REFERENCE_SHA256 = "d0fd3a69934066b181ec85c1e9b4c5f275c457bdeb0935aaddddc439df349d98"
HASH_ONLY_CERTIFICATES = ("bridge_atlas_panel", "bridge_metric_path", "face_traversal_leaf")
HASH_ONLY_PREFIXES = {
    "bridge_atlas_panel": "58c06da48412c8b1",
    "bridge_metric_path": "397c19b105819f79",
    "face_traversal_leaf": "9088e59844c7e0dd",
}
EXPECTED_REPLAY_COUNTS = {
    "open_chart_theorem": (8, 6),
    "quantitative_atlas": (8, 2),
    "glue_obligations": (8, 3),
    "smoothness_and_transitions": (9, 3),
    "sigma_floor_correction": (6, 3),
}

EXPECTED_DECLARED_STALE_PINS = (
    ("exact_transitions.amendment_b", "7331ccd075015a66", "e4216bed916d195c"),
    ("exact_transitions.f1prime_u0", "d2b7fd83f8ab5383", "03e52f7824374232"),
    ("uniform_chart_lemma.d3_coverage_legacy", "6970ae709c969ad9", "bbfd61db610fd682"),
    ("uniform_chart_lemma.dyadic_cover", "576fc7c20f111632", "c222a7135a522889"),
    ("uniform_chart_lemma.amendment_b", "7331ccd075015a66", "e4216bed916d195c"),
)

_DECLARED_PIN_RE = re.compile(
    r"^\s*declared\s+([A-Za-z0-9_.-]+):\s+pinned\s+([0-9a-f]{16})[^,]*,\s+shipped\s+([0-9a-f]{16})",
    re.MULTILINE,
)
_VERDICT_RE = re.compile(r"VERDICT:\s+PASS\s+.\s+(\d+)\s+replayed,\s+(\d+)\s+recomputed,\s+(\d+)\s+hashed")
_REPLAY_LINE_RE = re.compile(
    r"^\s*PASS\s+([a-z0-9_]+)\s+\[replay\]\s+checks\s+(\d+)/(\d+)\s+.\s+negative controls\s+(\d+)/(\d+)",
    re.MULTILINE,
)
_HASH_LINE_RE = re.compile(
    r"^\s*PASS\s+([a-z0-9_]+)\s+\[hash\]\s+([0-9a-f]{16})",
    re.MULTILINE,
)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def canonical_json_bytes(obj: object) -> bytes:
    """Compact UTF-8 sorted-keys JSON, rejecting NaN/Inf."""
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def parse_atlas_log(log_text: str, mode: str, *, include_replay_totals: bool = True) -> dict:
    """Parse and strictly validate verify.py output for 'quick' or 'atlas' mode."""
    require(mode in ("quick", "atlas"), f"Unexpected atlas log mode: {mode}")
    require("FAIL" not in log_text, "Atlas verifier log contains FAIL")
    require("MISSING" not in log_text, "Atlas verifier log contains MISSING")

    matches = _VERDICT_RE.findall(log_text)
    require(len(matches) == 1, f"Expected exactly 1 VERDICT: PASS line in atlas log, found {len(matches)}")
    counts = [int(x) for x in matches[0]]
    expected_counts = [0, 0, 3] if mode == "quick" else [5, 1, 3]
    require(counts == expected_counts, f"Unexpected verifier counts {counts}, expected {expected_counts}")

    found_hashes = dict(_HASH_LINE_RE.findall(log_text))
    require(found_hashes == HASH_ONLY_PREFIXES, f"Hash-only certificate lines mismatch: got {found_hashes}")

    require(
        "18 pins checked against the shipped bytes, 5 declared stale" in log_text,
        "Missing upstream pin summary (18 checked, 5 declared stale)",
    )
    found_pins = tuple(_DECLARED_PIN_RE.findall(log_text))
    require(
        len(found_pins) == 5 and sorted(found_pins) == sorted(EXPECTED_DECLARED_STALE_PINS),
        f"Declared stale pins differ from frozen identity list: {found_pins}",
    )
    require(
        "PASS     results index  [every row agrees with what this command does]" in log_text,
        "Missing PASS results index line",
    )
    require(
        "PASS     paper hash table  [9 rows read across 3 files, all matching]" in log_text,
        "Missing PASS paper hash table line",
    )

    replay_lines = _REPLAY_LINE_RE.findall(log_text)
    if mode == "quick":
        require("(replay skipped: --quick)" in log_text, "Quick mode log missing --quick skip marker")
        require(len(replay_lines) == 0, "Quick mode log must not contain replayed certificates")
        require("[recompute]" not in log_text, "Quick mode log must not contain recomputed certificates")
        checks_total = 0
        neg_total = 0
        coverage_verified = False
    else:
        require(len(replay_lines) == 5, f"Expected 5 replayed certificate lines, got {len(replay_lines)}")
        seen_replays: dict[str, tuple[int, int]] = {}
        checks_total = 0
        neg_total = 0
        for cert, cp, ct, np_, nt in replay_lines:
            cpi, cti, npi, nti = int(cp), int(ct), int(np_), int(nt)
            require(cpi == cti and npi == nti, f"Incomplete pass counts on {cert}")
            seen_replays[cert] = (cpi, npi)
            checks_total += cpi
            neg_total += npi
        require(seen_replays == EXPECTED_REPLAY_COUNTS, f"Replayed certificates differ: {seen_replays}")
        require(checks_total == 39 and neg_total == 17, f"Expected 39 checks and 17 negative controls, got {checks_total}/{neg_total}")
        require(
            "10 fields identical, 71807792 boxes recomputed" in log_text,
            "Atlas mode missing coverage recomputation confirmation (71807792 boxes, 10 fields identical)",
        )
        coverage_verified = True

    summary = {
        "status": "PASS",
        "scope": mode,
        "commit": PUBLIC_COMMIT,
        "verifier_sha256": VERIFIER_SHA256,
        "replayed": counts[0],
        "recomputed": counts[1],
        "hashed_only": counts[2],
        "hash_only_certificates": list(HASH_ONLY_CERTIFICATES),
        "upstream_pins_checked": 18,
        "declared_stale_pins": [
            {"id": pid, "pinned_prefix": p_sha, "shipped_prefix": s_sha}
            for pid, p_sha, s_sha in EXPECTED_DECLARED_STALE_PINS
        ],
        "coverage_boxes_recomputed": 71807792 if coverage_verified else 0,
        "coverage_fields_identical": 10 if coverage_verified else 0,
    }
    if include_replay_totals:
        summary["replayed_checks_passed"] = checks_total
        summary["replayed_negative_controls_passed"] = neg_total
    return summary


def read_cpu_quota() -> str:
    """Read Linux cgroup v2 CPU quota if readable, without exposing personal paths."""
    for candidate in ("/sys/fs/cgroup/cpu.max", "/sys/fs/cgroup/cpu/cpu.cfs_quota_us"):
        p = Path(candidate)
        if p.is_file():
            try:
                return p.read_text(encoding="utf-8").strip()
            except OSError:
                continue
    return "UNAVAILABLE"


def collect_environment() -> dict:
    """Collect a safe, minimal environment snapshot (no os.environ dump, no personal paths)."""
    pkgs = {}
    for dist in ("mpmath", "numpy", "sympy", "scipy", "matplotlib"):
        if importlib.util.find_spec(dist) is not None:
            try:
                pkgs[dist] = md.version(dist)
            except md.PackageNotFoundError:
                pass
    return {
        "python_version": platform.python_version(),
        "python_implementation": platform.python_implementation(),
        "system": platform.system(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "cpu_quota": read_cpu_quota(),
        "packages": pkgs,
    }


def run_public_atlas(mode: str, repo_source: str = PUBLIC_REPO_URL) -> tuple[dict, bytes]:
    """Run pinned public atlas verifier in an isolated temporary checkout. No silent fallback."""
    require(mode in ("offline", "quick", "atlas"), f"Unknown MODE: {mode!r}")
    if mode == "offline":
        return {
            "status": "NOT_REQUESTED",
            "scope": "published_atlas",
            "commit": PUBLIC_COMMIT,
            "verifier_sha256": VERIFIER_SHA256,
            "replayed": 0,
            "recomputed": 0,
            "hashed_only": 0,
            "replayed_checks_passed": 0,
            "replayed_negative_controls_passed": 0,
            "note": "Offline default mode: no network fetch and no public atlas verifier executed.",
        }, b""

    for dep in ("mpmath", "numpy", "sympy"):
        try:
            ver = md.version(dep)
        except md.PackageNotFoundError as exc:
            raise RuntimeError(
                f"{dep} is required for {mode!r} verification (mpmath==1.3.0 pinned); no packages are installed automatically."
            ) from exc
        if dep == "mpmath":
            require(ver == "1.3.0", f"Found mpmath {ver}; require exact mpmath==1.3.0")

    import site

    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        PYTHONHASHSEED="0",
        SOURCE_DATE_EPOCH="0",
        GIT_TERMINAL_PROMPT="0",
    )
    spec = importlib.util.find_spec("mpmath")
    user_site = site.getusersitepackages()
    in_user_site = bool(spec and spec.origin and Path(spec.origin).resolve().is_relative_to(Path(user_site).resolve()))
    if not in_user_site:
        env["PYTHONNOUSERSITE"] = "1"

    with tempfile.TemporaryDirectory() as tmpdir:
        def git(*args: str) -> str:
            proc = subprocess.run(
                ["git", *args],
                cwd=tmpdir,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Git command failed for MODE={mode!r} (no fallback to offline): "
                    f"git {' '.join(args)} -> {proc.stdout.strip()}"
                )
            return proc.stdout.strip()

        git("init", "-q")
        git("fetch", "-q", "--no-tags", "--depth=1", repo_source, PUBLIC_COMMIT)
        git("checkout", "-q", "--detach", "FETCH_HEAD")
        require(git("rev-parse", "HEAD") == PUBLIC_COMMIT, "Checked-out commit does not match pinned PUBLIC_COMMIT")

        verifier = Path(tmpdir) / "verification" / "verify.py"
        require(verifier.is_file(), "verification/verify.py missing in pinned checkout")
        require(sha256_bytes(verifier.read_bytes()) == VERIFIER_SHA256, "Verifier SHA-256 mismatch")

        cmd = [sys.executable, "verification/verify.py"] + (["--quick"] if mode == "quick" else [])
        proc = subprocess.run(cmd, cwd=tmpdir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log_text = proc.stdout.decode("utf-8", errors="replace")
        print(log_text)
        require(proc.returncode == 0, f"Public atlas verifier exited with code {proc.returncode}")
        parsed = parse_atlas_log(log_text, mode=mode, include_replay_totals=True)
        return parsed, proc.stdout


def build_chart_reference() -> dict:
    """Build deterministic local mathematical evidence (exact historical chart_reference SHA-256)."""
    w_detail = windows_detailed()
    sym = symmetry()
    payload = {
        "one_surface": w_detail["surface_point"],
        "sixty_windows": {
            "grid_denominator": w_detail["grid_denominator"],
            "chart_count": w_detail["chart_count"],
            "smallest": w_detail["smallest"],
            "largest": w_detail["largest"],
            "ratio_largest_to_smallest": w_detail["ratio_largest_to_smallest"],
            "charts": w_detail["charts"],
        },
        "sixty_four_images": sym,
    }
    return payload


def build_local_payload(*, include_branch_radii: bool = True) -> dict:
    """Build deterministic local evidence for the three radius criteria (all 60 charts)."""
    chart_payload = build_chart_reference()
    chart_sha = sha256_bytes(canonical_json_bytes(chart_payload))
    require(
        chart_sha == CHART_REFERENCE_SHA256,
        f"Chart reference SHA-256 drifted: {chart_sha} != {CHART_REFERENCE_SHA256}",
    )

    w_detail = windows_detailed()
    sym1 = orbit_analysis()
    smooth = verify_vandermonde_smoothness()

    if include_branch_radii:
        bt1 = compute_real_part_bounds()
        bt1_sha = sha256_bytes(canonical_json_bytes(bt1))
        bt1_csv_sha = sha256_bytes(real_part_bounds_csv(bt1["rows"]).encode("utf-8"))
        require(bt1_sha == REAL_PART_JSON_SHA256, "Historical real_part_bounds JSON SHA drifted")
        require(bt1_csv_sha == REAL_PART_CSV_SHA256, "Historical real_part_bounds CSV SHA drifted")

        bt2 = compute_polydisk_radii(real_part_data=bt1)
        bt2_sha = sha256_bytes(canonical_json_bytes(bt2))
        bt2_csv_sha = sha256_bytes(polydisk_radii_csv(bt2["rows"]).encode("utf-8"))
        require(bt2_csv_sha == EXPECTED_POLYDISK_CSV_SHA256, "polydisk_radii CSV SHA mismatch")
    else:
        bt1 = {"version": THRESHOLDS_VERSION, "status": "NOT_INCLUDED"}
        bt1_sha = None
        bt1_csv_sha = None
        bt2 = {"version": POLYDISK_VERSION, "status": "NOT_INCLUDED"}
        bt2_sha = None
        bt2_csv_sha = None

    return {
        "chart_reference_sha256": chart_sha,
        "k3_smoothness": smooth,
        "one_surface": w_detail["surface_point"],
        "sixty_windows": {
            "grid_denominator": w_detail["grid_denominator"],
            "chart_count": w_detail["chart_count"],
            "distinct_radii_count": w_detail["distinct_radii_count"],
            "smallest": w_detail["smallest"],
            "largest": w_detail["largest"],
            "ratio_largest_to_smallest": w_detail["ratio_largest_to_smallest"],
            "charts": w_detail["charts"],
        },
        "sixty_four_images": sym1,
        "real_part_bounds": bt1,
        "real_part_bounds_sha256": bt1_sha,
        "real_part_bounds_csv_sha256": bt1_csv_sha,
        "polydisk_radii": bt2,
        "polydisk_radii_sha256": bt2_sha,
        "polydisk_radii_csv_sha256": bt2_csv_sha,
    }


def _program_fingerprints(notebook_manifest: dict | None = None) -> dict:
    """Record package source SHA-256s in CLI mode, or build-declared cell manifest in notebook mode.

    A running notebook cannot read its own .ipynb file on disk, so it explicitly sets
    runtime_self_verification = False and never claims runtime cell verification.
    """
    try:
        pkg_dir = Path(__file__).resolve().parent
    except NameError:
        pkg_dir = None

    if pkg_dir is not None and (pkg_dir / "experiments.py").is_file() and notebook_manifest is None:
        digests = {}
        for name in ("experiments.py", "thresholds.py", "figures.py", "verifier.py", "receipts.py", "__main__.py"):
            p = pkg_dir / name
            if p.is_file():
                digests[name] = sha256_bytes(p.read_bytes())
        return {
            "execution_context": "package_cli",
            "runtime_self_verification": True,
            "files": digests,
        }

    return {
        "execution_context": "inline_notebook",
        "runtime_self_verification": False,
        "build_declared_manifest": notebook_manifest,
        "note": (
            "Build-declared scientific cell manifest only; the running notebook cannot inspect its own .ipynb file. "
            "Verify against the actual .ipynb externally with: python3 -m arithmon_k3 audit RECEIPT.zip --notebook NOTEBOOK.ipynb"
        ),
    }


def pack_evidence(
    mode: str,
    *,
    include_branch_radii: bool = True,
    output_dir: Path | str | None = None,
    repo_source: str = PUBLIC_REPO_URL,
    selected: tuple[list[int], int] | None = None,
    notebook_manifest: dict | None = None,
) -> tuple[Path, dict]:
    """Run local checks + optional pinned atlas verifier and emit a 1.0.0rc3 receipt ZIP + exports."""
    require(mode in ("offline", "quick", "atlas"), f"Unknown MODE: {mode!r}")

    start_utc = datetime.now(timezone.utc)
    t0 = time.monotonic()

    local_payload = build_local_payload(include_branch_radii=include_branch_radii)
    atlas_status, atlas_log = run_public_atlas(mode, repo_source=repo_source)

    result = {
        "schema_version": SCHEMA_VERSION,
        "package_version": PACKAGE_VERSION,
        "profile": "public",
        "include_branch_radii": include_branch_radii,
        "local": local_payload,
        "public_atlas": atlas_status,
        "metric": {
            "status": "NOT_INCLUDED",
            "note": "No private metric witness, production data, or global Ricci-flat certification is included.",
        },
        "g2_in_verdict": False,
    }
    result_bytes = canonical_json_bytes(result)
    result_sha = sha256_bytes(result_bytes)
    local_sha = sha256_bytes(canonical_json_bytes(local_payload))

    end_utc = datetime.now(timezone.utc)
    elapsed = round(time.monotonic() - t0, 6)
    env_info = collect_environment()
    env_bytes = canonical_json_bytes(env_info)

    sel_s = sorted(int(x) for x in selected[0]) if selected is not None else [1, 2, 4]
    sel_g = int(selected[1]) if selected is not None else 3

    receipt = {
        "schema_version": SCHEMA_VERSION,
        "package_version": PACKAGE_VERSION,
        "reader_version": PACKAGE_VERSION,
        "profile": "public",
        "include_branch_radii": include_branch_radii,
        "requested_mode": mode,
        "executed_mode": mode,
        "mode": mode,
        "effective_parameters": {
            "mode": mode,
            "include_branch_radii": include_branch_radii,
            "selected_S": sel_s,
            "selected_g": sel_g,
        },
        "atlas_target": PUBLIC_COMMIT,
        "verifier_sha256": VERIFIER_SHA256,
        "chart_reference_sha256": local_payload["chart_reference_sha256"],
        "local_sha256": local_sha,
        "real_part_bounds_sha256": local_payload["real_part_bounds_sha256"],
        "real_part_bounds_csv_sha256": local_payload["real_part_bounds_csv_sha256"],
        "polydisk_radii_sha256": local_payload["polydisk_radii_sha256"],
        "polydisk_radii_csv_sha256": local_payload["polydisk_radii_csv_sha256"],
        "result_sha256": result_sha,
        "environment_sha256": sha256_bytes(env_bytes),
        "program_provenance": _program_fingerprints(notebook_manifest=notebook_manifest),
        "start_utc": start_utc.isoformat(),
        "end_utc": end_utc.isoformat(),
        "elapsed_seconds": elapsed,
        "scope_summary": {
            "local_exact": True,
            "real_part_bounds_included": include_branch_radii,
            "polydisk_radii_included": include_branch_radii,
            "atlas_mode": mode,
            "metric_included": False,
            "g2_in_verdict": False,
        },
        "clock_note": "Local wall-clock reading only; a SHA-256 digest provides no trusted timestamp or digital signature.",
    }
    receipt_bytes = canonical_json_bytes(receipt)

    charts = local_payload["sixty_windows"]["charts"]
    table_csv_bytes = sixty_windows_table_csv(charts).encode("utf-8")
    svg_win_str = svg_sixty_windows(charts, selected=(sel_s, sel_g))
    svg_orb_str = svg_sixty_four_grid(local_payload["sixty_four_images"]["decisions"])
    validate_svg_xml(svg_win_str, "sixty_windows.svg")
    validate_svg_xml(svg_orb_str, "sixty_four_images.svg")

    repro_note = (
        f"ARITHMON / K3 — One Surface, Sixty Windows (schema {SCHEMA_VERSION}, package {PACKAGE_VERSION})\n"
        f"Requested/Executed mode: {mode}\n"
        f"Branch radii included: {include_branch_radii}\n"
        f"Effective selection: S={sel_s}, g={sel_g}\n"
        f"Public atlas pin: {PUBLIC_COMMIT}\n"
        f"Verifier SHA-256: {VERIFIER_SHA256}\n"
        f"Chart reference SHA-256:     {local_payload['chart_reference_sha256']}\n"
        f"real_part_bounds JSON SHA:    {local_payload['real_part_bounds_sha256']}\n"
        f"polydisk_radii JSON SHA:    {local_payload['polydisk_radii_sha256']}\n"
        f"polydisk_radii CSV SHA:     {local_payload['polydisk_radii_csv_sha256']}\n"
        f"Result SHA-256:                   {result_sha}\n"
        f"Metric status: NOT_INCLUDED | g2_in_verdict: false\n"
        f"Verify archive integrity: sha256sum -c SHA256SUMS\n"
        f"Audit offline (no code execution): python3 -m arithmon_k3 audit <this-archive.zip> [--notebook NOTEBOOK.ipynb]\n"
        f"Note: offline auditing of an atlas.log validates logged checks and pins; it does NOT re-execute 71,807,792 boxes.\n"
    ).encode("utf-8")

    files: dict[str, bytes] = {
        "result.json": result_bytes,
        "receipt.json": receipt_bytes,
        "environment.json": env_bytes,
        "sixty_windows_table.csv": table_csv_bytes,
        "sixty_windows.svg": svg_win_str.encode("utf-8"),
        "sixty_four_images.svg": svg_orb_str.encode("utf-8"),
        "README_RECEIPT.txt": repro_note,
    }
    if include_branch_radii:
        bt1_rows = local_payload["real_part_bounds"]["rows"]
        bt2_rows = local_payload["polydisk_radii"]["rows"]
        svg_cmp_str = svg_radius_comparison(charts, bt1_rows, selected=(sel_s, sel_g), threshold_polydisk_rows=bt2_rows)
        sel_polydisk_row = inspect_polydisk_radii(sel_s, sel_g, data=local_payload["polydisk_radii"])
        svg_disks_str = svg_two_disks_face_criterion(sel_polydisk_row)
        validate_svg_xml(svg_cmp_str, "sixty_windows_comparison.svg")
        validate_svg_xml(svg_disks_str, "two_disks_face_criterion.svg")

        files["real_part_bounds.csv"] = real_part_bounds_csv(bt1_rows).encode("utf-8")
        files["polydisk_radii.csv"] = polydisk_radii_csv(bt2_rows).encode("utf-8")
        files["sixty_windows_comparison.svg"] = svg_cmp_str.encode("utf-8")
        files["two_disks_face_criterion.svg"] = svg_disks_str.encode("utf-8")
    if mode != "offline":
        files["atlas.log"] = atlas_log

    sums_text = "".join(f"{sha256_bytes(b)}  {name}\n" for name, b in sorted(files.items()))
    files["SHA256SUMS"] = sums_text.encode("utf-8")

    base_dir = Path(output_dir) if output_dir is not None else Path(".")
    base_dir.mkdir(parents=True, exist_ok=True)
    stamp = start_utc.strftime("%Y%m%dT%H%M%S%fZ")
    suffix = "branch-radii" if include_branch_radii else "charts"
    zip_name = f"arithmon-k3-{PACKAGE_VERSION}-{suffix}-{mode}-{stamp}.zip"
    zip_path = base_dir / zip_name

    with zipfile.ZipFile(zip_path, "x", zipfile.ZIP_DEFLATED) as zf:
        for name in sorted(files):
            zf.writestr(name, files[name])

    with zipfile.ZipFile(zip_path, "r") as zf:
        require(all(zf.read(k) == b for k, b in files.items()), "Archive readback verification failed")

    archive_sha = sha256_bytes(zip_path.read_bytes())
    (base_dir / f"{zip_name}.sha256").write_text(f"{archive_sha}  {zip_name}\n", encoding="utf-8")
    (base_dir / "sixty_windows_table.csv").write_bytes(table_csv_bytes)
    (base_dir / "sixty_windows.svg").write_bytes(files["sixty_windows.svg"])
    (base_dir / "sixty_four_images.svg").write_bytes(files["sixty_four_images.svg"])
    if include_branch_radii:
        (base_dir / "real_part_bounds.csv").write_bytes(files["real_part_bounds.csv"])
        (base_dir / "polydisk_radii.csv").write_bytes(files["polydisk_radii.csv"])
        (base_dir / "sixty_windows_comparison.svg").write_bytes(files["sixty_windows_comparison.svg"])
        (base_dir / "two_disks_face_criterion.svg").write_bytes(files["two_disks_face_criterion.svg"])

    summary = {
        "archive_name": zip_name,
        "archive_path": str(zip_path),
        "archive_sha256": archive_sha,
        "result_sha256": result_sha,
        "chart_reference_sha256": local_payload["chart_reference_sha256"],
        "local_sha256": local_sha,
        "real_part_bounds_sha256": local_payload["real_part_bounds_sha256"],
        "real_part_bounds_csv_sha256": local_payload["real_part_bounds_csv_sha256"],
        "polydisk_radii_sha256": local_payload["polydisk_radii_sha256"],
        "polydisk_radii_csv_sha256": local_payload["polydisk_radii_csv_sha256"],
        "mode": mode,
        "include_branch_radii": include_branch_radii,
        "atlas_status": atlas_status["status"],
    }
    print(f"Local checks: PASS | Public atlas ({mode}): {atlas_status['status']} | Metric: NOT_INCLUDED")
    print(f"Chart reference SHA-256:  {local_payload['chart_reference_sha256']}")
    print(f"polydisk_radii JSON SHA: {local_payload['polydisk_radii_sha256']}")
    print(f"polydisk_radii CSV SHA:  {local_payload['polydisk_radii_csv_sha256']}")
    print(f"Result SHA-256:                {result_sha}")
    print(f"Receipt archive:               {zip_name}")
    print(f"Archive SHA-256:               {archive_sha}")
    return zip_path, summary
