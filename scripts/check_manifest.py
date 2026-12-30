"""Generate or verify SHA-256 manifest.json for all canonical PC-1729 repository files."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from common import REPO_ROOT, enforce_no_optimize, sha256_file

MANIFEST_PATH = REPO_ROOT / "manifest.json"
EXCLUDE_PREFIXES = (".git/", "__pycache__/")
EXCLUDE_NAMES = {"manifest.json"}


def collect_files() -> dict[str, str]:
    entries: dict[str, str] = {}
    for p in sorted(REPO_ROOT.rglob("*")):
        if p.is_dir():
            continue
        rel = p.relative_to(REPO_ROOT).as_posix()
        if rel in EXCLUDE_NAMES:
            continue
        if any(rel.startswith(px) or "/__pycache__/" in rel for px in EXCLUDE_PREFIXES):
            continue
        if rel.endswith((".pyc", ".pyo")):
            continue
        entries[rel] = sha256_file(p)
    return entries


def main() -> None:
    enforce_no_optimize()
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true", help="Write manifest.json")
    args = ap.parse_args()

    actual = collect_files()
    if args.write:
        doc = {
            "schema": "pc-manifest/1",
            "problem": "PC-1729",
            "file_count": len(actual),
            "sha256": actual,
        }
        MANIFEST_PATH.write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST_WROTE {len(actual)} files")
        return

    if not MANIFEST_PATH.is_file():
        sys.stderr.write("ERROR: manifest.json missing\n")
        raise SystemExit(1)
    saved = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    expected = saved.get("sha256", {})
    if actual != expected:
        only_exp = sorted(set(expected) - set(actual))
        only_act = sorted(set(actual) - set(expected))
        diff_hash = sorted(k for k in set(actual) & set(expected) if actual[k] != expected[k])
        sys.stderr.write(f"MANIFEST_MISMATCH missing={only_exp} extra={only_act} changed={diff_hash}\n")
        raise SystemExit(1)
    print(f"MANIFEST_OK {len(actual)} files")


if __name__ == "__main__":
    main()
