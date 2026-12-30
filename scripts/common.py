"""Shared deterministic helpers and strict runtime guards for PC-1729."""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Any


def enforce_no_optimize() -> None:
    """Refuse execution under python -O / PYTHONOPTIMIZE with literal exit code 2."""
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
        sys.stderr.write(
            "ERROR: Optimization flags (-O / PYTHONOPTIMIZE) are forbidden; "
            "assertions must remain active.\n"
        )
        raise SystemExit(2)


REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
FIG_DIR = REPO_ROOT / "figures"


def ensure_dirs() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def arb_str(x: Any, digits: int = 25) -> str:
    """Canonical decimal formatting for flint.arb without radius annotation."""
    return x.str(digits, radius=False)


def mp_str(x: Any, digits: int = 25) -> str:
    import mpmath as mp

    return mp.nstr(x, digits)


def write_canonical_json(path: Path, obj: dict[str, Any]) -> None:
    """Write byte-identical canonical JSON (sorted keys, trailing newline)."""
    ensure_dirs()
    payload = json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    path.write_text(payload, encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def check_arb_ball_contains(ball: Any, target: float | str, tol_str: str = "1e-60") -> bool:
    """Verify certified Arb ball overlaps target within tolerance."""
    from flint import arb

    t = arb(target)
    tol = arb(tol_str)
    return bool(abs(ball - t) <= tol)
