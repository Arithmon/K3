"""Audit complete release receipts against a trusted copy of this distribution."""
import argparse
import json
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from arithmon_k3 import audit, canonical_json_bytes, loads_strict_json


def compare(path, notebook=None):
    ref = json.loads((ROOT / "claims.json").read_text(encoding="utf-8"))
    report = audit(path, notebook_path=notebook)
    with ZipFile(path) as archive:
        receipt = loads_strict_json(archive.read("receipt.json"))
    for field in ("package_version", "reader_version"):
        if receipt.get(field) != ref["package_version"]:
            raise ValueError(f"Different {field}")
    if not report["include_branch_radii"] or report["sha256"] != ref["result_sha256"][report["mode"]]:
        raise ValueError("This is not the complete release profile")
    if report["program_execution_context"] == "inline_notebook":
        if notebook is None:
            raise ValueError("Supply the executed notebook with --notebook")
        ref_manifest = json.loads((ROOT / "K3_One_Surface_Sixty_Windows.manifest.json").read_text())
        declared = receipt["program_provenance"]["build_declared_manifest"]
        if canonical_json_bytes(declared) != canonical_json_bytes(ref_manifest["build_declared_manifest"]):
            raise ValueError("Scientific cells differ from the distributed reference")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archives", type=Path, nargs="+")
    parser.add_argument("--notebook", type=Path)
    args = parser.parse_args()
    print(json.dumps([compare(p, args.notebook) for p in args.archives], indent=2))
