"""Strict offline receipt audit without executing archive contents."""
from __future__ import annotations

from datetime import datetime
import json
import math
from pathlib import Path
from zipfile import BadZipFile, ZipFile

from .experiments import require, sixty_windows_table_csv, windows
from .figures import validate_svg_xml
from .thresholds import (
    EXPECTED_POLYDISK_CSV_SHA256,
    REAL_PART_CSV_SHA256,
    REAL_PART_JSON_SHA256,
    real_part_bounds_csv,
    polydisk_radii_csv,
)
from .verifier import (
    EXPECTED_DECLARED_STALE_PINS,
    HASH_ONLY_CERTIFICATES,
    CHART_REFERENCE_SHA256,
    PACKAGE_VERSION,
    PUBLIC_COMMIT,
    SCHEMA_VERSION,
    VERIFIER_SHA256,
    build_chart_reference,
    build_local_payload,
    canonical_json_bytes,
    parse_atlas_log,
    sha256_bytes,
)

SUPPORTED_SCHEMAS = {"arithmon.k3.receipt/1": PACKAGE_VERSION}

MAX_ARCHIVE_BYTES = 2 * 1024 * 1024
MAX_UNCOMPRESSED_BYTES = 4 * 1024 * 1024

def _reject_nan_inf(constant: str) -> None:
    raise ValueError(f"Non-finite JSON constant rejected: {constant}")


def _no_duplicate_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    obj: dict[str, object] = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError(f"Duplicate JSON key rejected: {k!r}")
        obj[k] = v
    return obj


def loads_strict_json(raw: bytes, *, reject_duplicate_keys: bool = True) -> object:
    """Decode UTF-8 JSON rejecting NaN/Inf and duplicate object keys."""
    text = raw.decode("utf-8")
    return json.loads(
        text,
        parse_constant=_reject_nan_inf,
        object_pairs_hook=_no_duplicate_keys if reject_duplicate_keys else None,
    )


def _require_bool(val: object, field: str) -> bool:
    require(isinstance(val, bool), f"Expected bool for {field}, got {type(val).__name__}")
    return val


def _require_int(val: object, field: str) -> int:
    require(isinstance(val, int) and not isinstance(val, bool), f"Expected int (non-bool) for {field}")
    return val


def _require_number(val: object, field: str) -> float:
    require(
        isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)),
        f"Expected finite number (non-bool) for {field}",
    )
    return float(val)


def _require_str(val: object, field: str) -> str:
    require(isinstance(val, str), f"Expected str for {field}")
    return val


def _normalize_cell_source_lf(source: object) -> bytes:
    """Normalize nbformat cell source (list[str] or str) to UTF-8 with LF line endings."""
    if isinstance(source, list):
        text = "".join(source)
    elif isinstance(source, str):
        text = source
    else:
        raise ValueError("Invalid notebook cell source type")
    return text.replace("\r\n", "\n").replace("\r", "\n").encode("utf-8")


def verify_notebook_against_manifest(nb_path: Path | str, manifest: dict) -> dict:
    """Externally verify an actual .ipynb file against a build-declared scientific cell manifest.

    Strictly distinguishes:
      - Scientific code mutation (raises ValueError -> FAIL),
      - Saved outputs / execution_count modifications (passes code check, reports notebook_outputs_clean=False).
    """
    p = Path(nb_path)
    require(p.is_file(), f"Notebook file not found: {p}")
    raw = p.read_bytes()
    nb_sha = sha256_bytes(raw)
    nb = loads_strict_json(raw, reject_duplicate_keys=True)
    require(isinstance(nb, dict) and isinstance(nb.get("cells"), list), "Invalid .ipynb structure")

    expected_cells = manifest.get("scientific_cells")
    require(isinstance(expected_cells, list) and len(expected_cells) > 0, "Invalid build_declared_manifest")

    # The notebook has two code layouts. Only the six scientific cells are hashed.
    branch_radii = _require_bool(manifest.get("include_branch_radii"), "manifest.include_branch_radii")
    layout = ["config", "verification-constants", "sec01-code", "sec02-code",
              "sec03-code" if branch_radii else "sec03-thr-defs", "sec04-code",
              "sec06-verifier-defs", "sec06-pack", "sec06-colab-download"]
    ids = ["k3-" + suffix for suffix in layout]
    require([c.get("id") for c in nb["cells"] if isinstance(c, dict)
             and c.get("cell_type") == "code"] == ids, "Unexpected notebook code cell layout")
    require([v.get("id") for v in expected_cells] == ids[2:-1],
            "Unexpected scientific cell roster")

    # Map code cells by stable id while tracking their relative order
    cells_by_id: dict[str, tuple[int, dict]] = {}
    outputs_clean = True
    for idx, cell in enumerate(nb["cells"]):
        if not isinstance(cell, dict):
            continue
        cid = cell.get("id")
        if isinstance(cid, str):
            require(cid not in cells_by_id, f"Duplicate cell id in notebook: {cid}")
            cells_by_id[cid] = (idx, cell)
        if cell.get("cell_type") == "code":
            if cell.get("outputs") or cell.get("execution_count") is not None:
                outputs_clean = False

    last_pos = -1
    observed_entries = []
    for exp in expected_cells:
        cid = _require_str(exp.get("id"), "manifest.cell.id")
        exp_sha = _require_str(exp.get("sha256"), "manifest.cell.sha256")
        require(cid in cells_by_id, f"Scientific cell missing from notebook: {cid}")
        pos, cell = cells_by_id[cid]
        require(pos > last_pos, f"Scientific cell order changed at {cid}")
        last_pos = pos
        require(cell.get("cell_type") == "code", f"Scientific cell {cid} is not a code cell")
        got_sha = sha256_bytes(_normalize_cell_source_lf(cell.get("source")))
        require(got_sha == exp_sha, f"Scientific code mutation detected in cell {cid}: {got_sha} != {exp_sha}")
        observed_entries.append({"id": cid, "sha256": got_sha})

    agg_sha = sha256_bytes(canonical_json_bytes(observed_entries))
    require(
        agg_sha == manifest.get("scientific_cells_aggregate_sha256"),
        "Aggregate scientific cell manifest SHA-256 mismatch",
    )

    return {
        "notebook_file": p.name,
        "notebook_file_sha256": nb_sha,
        "notebook_code_status": "PASS",
        "scientific_cells_verified": len(observed_entries),
        "scientific_cells_aggregate_sha256": agg_sha,
        "notebook_outputs_clean": outputs_clean,
        "note": (
            "All scientific code cells match the build manifest with zero saved outputs."
            if outputs_clean
            else "All scientific code cells match the build manifest; saved outputs or execution_count are present."
        ),
    }


def _read_safe_zip(path: Path | str) -> dict[str, bytes]:
    p = Path(path)
    require(p.is_file(), f"Archive not found: {p}")
    require(p.stat().st_size <= MAX_ARCHIVE_BYTES, "Archive file size exceeds safety limit")

    try:
        zf = ZipFile(p, "r")
    except BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {exc}") from exc

    with zf:
        infos = zf.infolist()
        names = [info.filename for info in infos]
        require(len(names) == len(set(names)), "Duplicate filenames in ZIP archive")
        require(1 <= len(names) <= 20, f"Unexpected member count in archive: {len(names)}")

        declared_total = 0
        actual_total = 0
        files: dict[str, bytes] = {}
        for info in infos:
            name = info.filename
            require(not info.is_dir(), f"Unexpected directory entry in archive: {name}")
            require(
                bool(name) and "/" not in name and "\\" not in name and ".." not in name and ":" not in name,
                f"Unsafe path in archive: {name}",
            )
            unix_mode = (info.external_attr >> 16) & 0o170000
            require(unix_mode != 0o120000, f"Symlink entry rejected: {name}")
            require(info.file_size >= 0, "Negative file size in ZIP header")
            declared_total += info.file_size
            require(declared_total <= MAX_UNCOMPRESSED_BYTES, "Declared uncompressed size exceeds safety limit")

            with zf.open(info, "r") as handle:
                chunk = handle.read(MAX_UNCOMPRESSED_BYTES - actual_total + 1)
            actual_total += len(chunk)
            require(actual_total <= MAX_UNCOMPRESSED_BYTES, "Actual uncompressed size exceeds safety limit")
            files[name] = chunk

    require("SHA256SUMS" in files, "Missing SHA256SUMS manifest in archive")
    manifest_raw = files.pop("SHA256SUMS")
    manifest_lines = manifest_raw.decode("utf-8").splitlines()
    require(len(manifest_lines) == len(files), "Incomplete or extra lines in SHA256SUMS")

    seen_manifest_names: set[str] = set()
    parsed_manifest: dict[str, str] = {}
    for line in manifest_lines:
        parts = line.split("  ")
        require(len(parts) == 2 and len(parts[0]) == 64, f"Malformed SHA256SUMS line: {line!r}")
        digest_hex, fname = parts
        require(fname not in seen_manifest_names, f"Duplicate entry in SHA256SUMS: {fname}")
        seen_manifest_names.add(fname)
        parsed_manifest[fname] = digest_hex

    require(set(parsed_manifest) == set(files), "SHA256SUMS file list does not match archive members")
    for fname, content in files.items():
        require(sha256_bytes(content) == parsed_manifest[fname], f"SHA-256 mismatch for {fname}")

    return files


def _check_timestamps(receipt: dict) -> float:
    start_s = _require_str(receipt.get("start_utc"), "start_utc")
    end_s = _require_str(receipt.get("end_utc"), "end_utc")
    elapsed = _require_number(receipt.get("elapsed_seconds"), "elapsed_seconds")
    require(elapsed >= 0.0, "Negative elapsed_seconds")
    t_start = datetime.fromisoformat(start_s)
    t_end = datetime.fromisoformat(end_s)
    wall = (t_end - t_start).total_seconds()
    require(wall >= 0.0, "end_utc precedes start_utc")
    require(abs(wall - elapsed) <= max(1.0, 0.05 * wall + 0.2), "Clock delta inconsistent with elapsed_seconds")
    return elapsed


def _expected_public_atlas_block(mode: str, *, include_replay_totals: bool) -> dict:
    if mode == "offline":
        blk = {
            "status": "NOT_REQUESTED",
            "scope": "published_atlas",
            "commit": PUBLIC_COMMIT,
            "verifier_sha256": VERIFIER_SHA256,
            "replayed": 0,
            "recomputed": 0,
            "hashed_only": 0,
            "note": "Offline default mode: no network fetch and no public atlas verifier executed.",
        }
        if include_replay_totals:
            blk["replayed_checks_passed"] = 0
            blk["replayed_negative_controls_passed"] = 0
        return blk

    is_atlas = mode == "atlas"
    blk = {
        "status": "PASS",
        "scope": mode,
        "commit": PUBLIC_COMMIT,
        "verifier_sha256": VERIFIER_SHA256,
        "replayed": 5 if is_atlas else 0,
        "recomputed": 1 if is_atlas else 0,
        "hashed_only": 3,
        "hash_only_certificates": list(HASH_ONLY_CERTIFICATES),
        "upstream_pins_checked": 18,
        "declared_stale_pins": [
            {"id": pid, "pinned_prefix": p_sha, "shipped_prefix": s_sha}
            for pid, p_sha, s_sha in EXPECTED_DECLARED_STALE_PINS
        ],
        "coverage_boxes_recomputed": 71807792 if is_atlas else 0,
        "coverage_fields_identical": 10 if is_atlas else 0,
    }
    if include_replay_totals:
        blk["replayed_checks_passed"] = 39 if is_atlas else 0
        blk["replayed_negative_controls_passed"] = 17 if is_atlas else 0
    return blk


def expected_result(mode: str, *, include_branch_radii: bool = True) -> dict:
    require(mode in ("offline", "quick", "atlas"), f"Unknown mode: {mode!r}")
    return {
        "schema_version": SCHEMA_VERSION,
        "package_version": PACKAGE_VERSION,
        "profile": "public",
        "include_branch_radii": include_branch_radii,
        "local": build_local_payload(include_branch_radii=include_branch_radii),
        "public_atlas": _expected_public_atlas_block(mode, include_replay_totals=True),
        "metric": {
            "status": "NOT_INCLUDED",
            "note": "No private metric witness, production data, or global Ricci-flat certification is included.",
        },
        "g2_in_verdict": False,
    }


def reference_sha256(mode: str, *, include_branch_radii: bool = True) -> str:
    return sha256_bytes(canonical_json_bytes(expected_result(mode=mode, include_branch_radii=include_branch_radii)))


def _audit_receipt(files: dict[str, bytes], receipt: dict, notebook_path: Path | str | None = None) -> dict:
    req_mode = _require_str(receipt.get("requested_mode"), "requested_mode")
    exec_mode = _require_str(receipt.get("executed_mode"), "executed_mode")
    mode = _require_str(receipt.get("mode"), "mode")
    require(req_mode == exec_mode == mode, f"Mode mismatch: requested={req_mode}, executed={exec_mode}, mode={mode}")
    require(mode in ("offline", "quick", "atlas"), f"Unknown mode: {mode!r}")

    profile = _require_str(receipt.get("profile"), "profile")
    require(profile == "public", f"Unsupported receipt profile: {profile!r}")
    include_branch_radii = _require_bool(receipt.get("include_branch_radii"), "include_branch_radii")
    require(receipt.get("atlas_target") == PUBLIC_COMMIT, "Unexpected atlas_target commit")
    require(receipt.get("verifier_sha256") == VERIFIER_SHA256, "Unexpected verifier_sha256")
    require(receipt.get("chart_reference_sha256") == CHART_REFERENCE_SHA256, "Chart reference_sha256 mismatch")

    expected_files = {
        "result.json",
        "receipt.json",
        "environment.json",
        "sixty_windows_table.csv",
        "sixty_windows.svg",
        "sixty_four_images.svg",
        "README_RECEIPT.txt",
    }
    if include_branch_radii:
        expected_files.update({
            "real_part_bounds.csv",
            "polydisk_radii.csv",
            "sixty_windows_comparison.svg",
            "two_disks_face_criterion.svg",
        })
    if mode != "offline":
        expected_files.add("atlas.log")
    require(set(files) == expected_files, f"Unexpected 1.0.0rc3 file set: {sorted(files)}")

    env_data = loads_strict_json(files["environment.json"], reject_duplicate_keys=True)
    require(isinstance(env_data, dict), "environment.json must be a JSON object")
    require(sha256_bytes(files["environment.json"]) == receipt.get("environment_sha256"), "environment_sha256 mismatch")

    # Strict XML validation via xml.etree.ElementTree.fromstring on EVERY SVG!
    for svg_name in sorted(n for n in files if n.endswith(".svg")):
        svg_text = files[svg_name].decode("utf-8")
        validate_svg_xml(svg_text, svg_name)

    data = loads_strict_json(files["result.json"], reject_duplicate_keys=True)
    require(isinstance(data, dict), "result.json must be a JSON object")
    require(data.get("schema_version") == SCHEMA_VERSION, "Schema version mismatch in result.json")
    require(_require_bool(data.get("include_branch_radii"), "result.include_branch_radii") == include_branch_radii, "include_branch_radii mismatch")
    require(_require_bool(data.get("g2_in_verdict"), "g2_in_verdict") is False, "g2_in_verdict must be False")
    require(
        isinstance(data.get("metric"), dict) and data["metric"].get("status") == "NOT_INCLUDED",
        "metric.status must be NOT_INCLUDED",
    )

    expected = expected_result(mode=mode, include_branch_radii=include_branch_radii)
    expected_sha = sha256_bytes(canonical_json_bytes(expected))
    expected_local_sha = sha256_bytes(canonical_json_bytes(expected["local"]))

    loc = data.get("local")
    require(isinstance(loc, dict), "result.local must be an object")
    require(loc.get("one_surface") == expected["local"]["one_surface"], "Surface point or moment mismatch")
    require(loc.get("sixty_windows") == expected["local"]["sixty_windows"], "Sixty windows radii/limiting-root/rejected-step mismatch")
    require(loc.get("sixty_four_images") == expected["local"]["sixty_four_images"], "Sixty-four images / wall / stabilizer mismatch")
    require(loc.get("real_part_bounds") == expected["local"]["real_part_bounds"], "real_part_bounds mismatch")
    require(loc.get("polydisk_radii") == expected["local"]["polydisk_radii"], "polydisk_radii bracket/roots mismatch")
    require(data.get("public_atlas") == expected["public_atlas"], "public_atlas scope/counters/pins mismatch")
    require(data == expected, "Independent 1.0.0rc3 recomputation differs from archived result.json")

    actual_sha = sha256_bytes(files["result.json"])
    require(actual_sha == receipt.get("result_sha256") == expected_sha, "1.0.0rc3 result.json SHA-256 mismatch")
    require(receipt.get("local_sha256") == expected_local_sha, "1.0.0rc3 local_sha256 mismatch")
    require(receipt.get("real_part_bounds_sha256") == expected["local"]["real_part_bounds_sha256"], "Real-part JSON SHA mismatch")
    require(receipt.get("real_part_bounds_csv_sha256") == expected["local"]["real_part_bounds_csv_sha256"], "Real-part CSV SHA mismatch")
    require(receipt.get("polydisk_radii_sha256") == expected["local"]["polydisk_radii_sha256"], "Polydisk JSON SHA mismatch")
    require(receipt.get("polydisk_radii_csv_sha256") == expected["local"]["polydisk_radii_csv_sha256"], "Polydisk CSV SHA mismatch")

    exp_csv = sixty_windows_table_csv(expected["local"]["sixty_windows"]["charts"]).encode("utf-8")
    require(files["sixty_windows_table.csv"] == exp_csv, "Exported sixty_windows_table.csv differs from exact charts")
    if include_branch_radii:
        exp_real_part_csv = real_part_bounds_csv(expected["local"]["real_part_bounds"]["rows"]).encode("utf-8")
        require(files["real_part_bounds.csv"] == exp_real_part_csv, "Exported real_part_bounds.csv differs from exact real-part bounds")
        require(sha256_bytes(files["real_part_bounds.csv"]) == REAL_PART_CSV_SHA256, "Real-part CSV digest mismatch")
        require(expected["local"]["real_part_bounds_sha256"] == REAL_PART_JSON_SHA256, "Real-part JSON digest mismatch")

        exp_polydisk_csv = polydisk_radii_csv(expected["local"]["polydisk_radii"]["rows"]).encode("utf-8")
        require(files["polydisk_radii.csv"] == exp_polydisk_csv, "Exported polydisk_radii.csv differs from exact polydisk radii")
        require(sha256_bytes(files["polydisk_radii.csv"]) == EXPECTED_POLYDISK_CSV_SHA256, "Polydisk CSV digest mismatch")

    if mode != "offline":
        parsed_log = parse_atlas_log(files["atlas.log"].decode("utf-8"), mode=mode, include_replay_totals=True)
        require(parsed_log == data["public_atlas"], "atlas.log parsed summary disagrees with result.json")

    # Check that the selected chart and archived figures tell the same story.
    from .figures import (svg_sixty_windows, svg_sixty_four_grid,
                          svg_radius_comparison, svg_two_disks_face_criterion)
    from .thresholds import inspect_polydisk_radii
    params = receipt.get("effective_parameters")
    require(isinstance(params, dict) and params.get("mode") == mode
            and params.get("include_branch_radii") is include_branch_radii, "Invalid effective parameters")
    scope = {"local_exact": True, "real_part_bounds_included": include_branch_radii,
             "polydisk_radii_included": include_branch_radii, "atlas_mode": mode,
             "metric_included": False, "g2_in_verdict": False}
    require(canonical_json_bytes(receipt.get("scope_summary")) == canonical_json_bytes(scope),
            "Inconsistent receipt scope summary")
    roots, gauge = params.get("selected_S"), params.get("selected_g")
    charts = loc["sixty_windows"]["charts"]
    require(isinstance(roots, list) and all(type(i) is int for i in roots)
            and type(gauge) is int and any(c["S"] == roots and c["g"] == gauge
                                          for c in charts), "Invalid selected chart")
    selected = (roots, gauge)
    figures = {
        "sixty_windows.svg": svg_sixty_windows(charts, selected=selected),
        "sixty_four_images.svg": svg_sixty_four_grid(loc["sixty_four_images"]["decisions"]),
    }
    if include_branch_radii:
        v2 = loc["polydisk_radii"]
        figures["sixty_windows_comparison.svg"] = svg_radius_comparison(
            charts, loc["real_part_bounds"]["rows"], selected=selected,
            threshold_polydisk_rows=v2["rows"])
        figures["two_disks_face_criterion.svg"] = svg_two_disks_face_criterion(
            inspect_polydisk_radii(roots, gauge, data=v2))
    for name, rendered in figures.items():
        require(files[name] == rendered.encode("utf-8"), f"Figure mismatch: {name}")

    # Validate provenance honesty: inline notebook must never claim runtime_self_verification == True
    prov = receipt.get("program_provenance")
    require(isinstance(prov, dict), "Missing program_provenance in receipt.json")
    require(prov.get("execution_context") in ("inline_notebook", "package_cli"), "Unknown execution context")
    if prov["execution_context"] == "package_cli":
        from .verifier import _program_fingerprints
        require(canonical_json_bytes(prov) == canonical_json_bytes(_program_fingerprints()),
                "CLI sources differ from the auditing installation")
    if prov["execution_context"] == "inline_notebook":
        declared = prov.get("build_declared_manifest")
        require(isinstance(declared, dict) and declared.get("manifest_version") == "arithmon.k3.notebook/1"
                and declared.get("schema_version") == SCHEMA_VERSION
                and declared.get("package_version") == PACKAGE_VERSION
                and declared.get("include_branch_radii") is include_branch_radii, "Inconsistent notebook manifest")
        require(
            prov.get("runtime_self_verification") is False,
            "Inline notebook receipt must not claim runtime_self_verification=True",
        )

    notebook_audit = None
    if notebook_path is not None:
        if prov.get("execution_context") == "package_cli":
            raise ValueError(
                "Receipt was produced by package_cli (records .py source hashes, not an inline notebook manifest); "
                "omit --notebook for CLI receipts, or pass a notebook-produced receipt to verify against --notebook."
            )
        manifest = prov.get("build_declared_manifest")
        require(isinstance(manifest, dict), "Receipt does not carry a build_declared_manifest to verify against --notebook")
        notebook_audit = verify_notebook_against_manifest(notebook_path, manifest)

    elapsed = _check_timestamps(receipt)
    return {
        "schema_version": SCHEMA_VERSION,
        "profile": profile,
        "mode": mode,
        "include_branch_radii": include_branch_radii,
        "seconds": elapsed,
        "integrity_status": "PASS",
        "reference_status": "PASS",
        "local_recomputation_status": "PASS",
        "svg_xml_validation": "PASS",
        "reference_match": True,
        "charts": 60,
        "distinct_triangle_radii": 45,
        "polydisk_consecutive_brackets": 60 if include_branch_radii else None,
        "polydisk_improved_over_triangle": 59 if include_branch_radii else None,
        "group_order": 64,
        "strict_representatives": 1,
        "declared_stale_pins": 5 if mode != "offline" else None,
        "chart_reference_sha256": CHART_REFERENCE_SHA256,
        "real_part_bounds_sha256": expected["local"]["real_part_bounds_sha256"],
        "polydisk_radii_sha256": expected["local"]["polydisk_radii_sha256"],
        "polydisk_radii_csv_sha256": expected["local"]["polydisk_radii_csv_sha256"],
        "program_execution_context": prov.get("execution_context"),
        "notebook_external_audit": notebook_audit,
        "sha256": actual_sha,
        "atlas_audit_scope_note": (
            "Offline audit validates archived atlas.log and hashes; it does NOT re-execute 71,807,792 coverage boxes."
            if mode == "atlas"
            else "No atlas coverage recomputation in this mode."
        ),
    }


def audit(path: Path | str, *, notebook_path: Path | str | None = None) -> dict:
    """Audit a receipt archive without executing archived code."""
    files = _read_safe_zip(path)
    require("receipt.json" in files and "result.json" in files, "Missing receipt.json or result.json")
    receipt = loads_strict_json(files["receipt.json"], reject_duplicate_keys=True)
    require(isinstance(receipt, dict), "receipt.json must be a JSON object")

    schema_ver = receipt.get("schema_version")
    if schema_ver in SUPPORTED_SCHEMAS:
        return _audit_receipt(files, receipt, notebook_path=notebook_path)
    raise ValueError(f"Unsupported receipt schema_version: {schema_ver!r}")
