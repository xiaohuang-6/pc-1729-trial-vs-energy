"""Hygiene, leak, bytecode, forbidden-file, and balanced-math checker for PC-1729."""

from __future__ import annotations

import re
import sys
from pathlib import Path

from common import REPO_ROOT, enforce_no_optimize

LEAK_PATTERNS = [
    re.compile(r"/global/homes/"),
    re.compile(r"/pscratch/"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"[A-Za-z0-9._%+-]+@(?!users\.noreply\.github\.com)[A-Za-z0-9.-]+\.[A-Za-z]{2,}"),
]

FORBIDDEN_EXTS = {".pdf", ".tex", ".aux", ".bbl", ".blg", ".pyc", ".pyo"}


def check_balanced_math(text: str, name: str) -> list[str]:
    errs: list[str] = []
    # Strip fenced code blocks and inline code spans first
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    stripped = re.sub(r"`[^`\n]*`", "", stripped)
    # Count unescaped $$
    dd = len(re.findall(r"(?<!\\)\$\$", stripped))
    if dd % 2 != 0:
        errs.append(f"{name}: unbalanced $$ count={dd}")
    # Remove $$...$$ then count single unescaped $
    no_dd = re.sub(r"(?<!\\)\$\$.*?(?<!\\)\$\$", "", stripped, flags=re.S)
    sd = len(re.findall(r"(?<!\\)\$", no_dd))
    if sd % 2 != 0:
        errs.append(f"{name}: unbalanced $ count={sd}")
    if re.search(r"^>\s*```math", text, flags=re.M):
        errs.append(f"{name}: forbidden > ```math blockquote")
    return errs


def main() -> None:
    enforce_no_optimize()
    pyc_count = 0
    leak_hits = 0
    forbidden_files: list[str] = []
    math_errs: list[str] = []

    for p in sorted(REPO_ROOT.rglob("*")):
        rel = p.relative_to(REPO_ROOT)
        if rel.parts[0] == ".git":
            continue
        if p.is_dir():
            if p.name == "__pycache__":
                pyc_count += 1
            continue
        if p.suffix.lower() in {".pyc", ".pyo"}:
            pyc_count += 1
        elif p.suffix.lower() in FORBIDDEN_EXTS:
            forbidden_files.append(str(rel))
        # Binary skip for text scans
        if p.suffix.lower() in {".png", ".jpg", ".jpeg", ".gif", ".ico", ".so", ".o"}:
            continue
        text = p.read_text(encoding="utf-8", errors="ignore")
        for pat in LEAK_PATTERNS:
            for m in pat.finditer(text):
                # Allow documented ORCID / noreply only; ignore regex itself inside check_hygiene.py
                if rel.as_posix() == "scripts/check_hygiene.py":
                    continue
                sys.stderr.write(f"LEAK_HIT {rel}: {m.group(0)[:40]}\n")
                leak_hits += 1
        if p.suffix.lower() == ".md":
            math_errs.extend(check_balanced_math(text, str(rel)))

    print(f"PYC_COUNT={pyc_count}")
    print(f"LEAK_HITS={leak_hits}")
    print(f"FORBIDDEN_FILES={len(forbidden_files)}")
    print(f"MATH_ERRORS={len(math_errs)}")
    for fe in forbidden_files:
        sys.stderr.write(f"FORBIDDEN_FILE: {fe}\n")
    for me in math_errs:
        sys.stderr.write(f"MATH_ERROR: {me}\n")
    if pyc_count or leak_hits or forbidden_files or math_errs:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
