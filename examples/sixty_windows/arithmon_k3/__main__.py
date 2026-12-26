"""CLI entrypoint supporting 1.0.0rc3 subcommands.

Usage:
    python3 -m arithmon_k3 run --mode offline --out out [--charts-only] [--chart 1-2-4 --gauge 3]
    python3 -m arithmon_k3 run --mode quick --out out
    python3 -m arithmon_k3 run --mode atlas --out out
    python3 -m arithmon_k3 audit PATH_TO_RECEIPT.zip [--notebook NOTEBOOK.ipynb]
"""
from __future__ import annotations

import argparse
import json
import sys

from . import audit, pack_evidence
from .verifier import PUBLIC_REPO_URL


def _run_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m arithmon_k3 run")
    parser.add_argument("--mode", choices=("offline", "quick", "atlas"), default="offline")
    parser.add_argument("--out", default="out", help="Output directory for receipt ZIP, CSV, and SVG exports")
    parser.add_argument(
        "--charts-only",
        action="store_true",
        help="Emit chart-only profile without branch-radius comparisons",
    )
    parser.add_argument("--chart", default="1-2-4", help="Selected solved triple S as i-j-k (default: 1-2-4)")
    parser.add_argument("--gauge", type=int, default=3, help="Selected gauge index g not in S (default: 3)")
    parser.add_argument(
        "--repo-source",
        default=PUBLIC_REPO_URL,
        help="Git URL or local pinned checkout path for quick/atlas verification",
    )
    args = parser.parse_args(argv)
    try:
        sel_s = [int(x) for x in args.chart.split("-")]
        _, summary = pack_evidence(
            mode=args.mode,
            include_branch_radii=not args.charts_only,
            output_dir=args.out,
            repo_source=args.repo_source,
            selected=(sel_s, args.gauge),
        )
    except Exception as exc:
        print(json.dumps({"status": "FAIL", "mode": args.mode, "error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(summary, indent=2))
    return 0


def _audit_subcommand(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="python3 -m arithmon_k3 audit")
    parser.add_argument(
        "archives",
        nargs="+",
        help="Receipt ZIP archives to audit offline",
    )
    parser.add_argument(
        "--notebook",
        default=None,
        help="Optional .ipynb file to verify externally against the receipt's build-declared scientific cell manifest",
    )
    args = parser.parse_args(argv)
    results = []
    failed = False
    for path in args.archives:
        try:
            verdict = audit(path, notebook_path=args.notebook)
            results.append({"archive": path, "status": "PASS", "verdict": verdict})
        except Exception as exc:
            failed = True
            results.append({
                "archive": path,
                "status": "FAIL",
                "integrity_status": "FAIL",
                "reason": str(exc),
            })
    out_stream = sys.stderr if failed else sys.stdout
    print(json.dumps({"status": "FAIL" if failed else "PASS", "receipts": results}, indent=2), file=out_stream)
    return 1 if failed else 0


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args and args[0] == "run":
        return _run_subcommand(args[1:])
    if args and args[0] == "audit":
        return _audit_subcommand(args[1:])
    return _run_subcommand(args)


if __name__ == "__main__":
    raise SystemExit(main())
