#!/usr/bin/env python3
"""Self-contained Lean 4 formal verification runner for theory/lean/.

Extracts downloads/lean-4.36.0-linux.tar.zst into /tmp/lean4 on demand (never into
the shared workspace), compiles all Lean 4 modules into /tmp/lean4_build/TheoryLean/,
verifies zero sorry/admit/custom axiom declarations, and audits #print axioms for
every public theorem via theory/lean/VerifyAll.lean.
"""

from __future__ import annotations

import os
import pathlib
import re
import subprocess
import sys
import tarfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
LEAN_ARCHIVE = ROOT / "downloads" / "lean-4.36.0-linux.tar.zst"
LEAN_ROOT = pathlib.Path("/tmp/lean4")
LEAN_BIN = LEAN_ROOT / "lean-4.36.0-linux" / "bin" / "lean"
LEAN_BUILD = pathlib.Path("/tmp/lean4_build")
LEAN_DIR = ROOT / "theory" / "lean"

MODULES = ["Foundations", "CoreC1C3", "ClaimC4", "Extensions"]
ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}


def ensure_lean() -> None:
    if LEAN_BIN.exists() and os.access(LEAN_BIN, os.X_OK):
        return
    if not LEAN_ARCHIVE.exists():
        raise FileNotFoundError(f"Lean archive not found: {LEAN_ARCHIVE}")
    import zstandard

    print(f"Extracting Lean 4 toolchain from {LEAN_ARCHIVE} to {LEAN_ROOT}...")
    LEAN_ROOT.mkdir(parents=True, exist_ok=True)
    dctx = zstandard.ZstdDecompressor()
    with LEAN_ARCHIVE.open("rb") as fh:
        with dctx.stream_reader(fh) as reader:
            with tarfile.open(fileobj=reader, mode="r|") as tar:
                tar.extractall(LEAN_ROOT)
    if not LEAN_BIN.exists():
        raise RuntimeError(f"Expected Lean binary missing after extraction: {LEAN_BIN}")


def strip_comments(src: str) -> str:
    # Remove nested /- ... -/ block comments iteratively, then -- line comments.
    out = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if src[i : i + 2] == "/-":
            depth += 1
            i += 2
        elif depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
        elif depth == 0:
            out.append(src[i])
            i += 1
        else:
            i += 1
    no_blocks = "".join(out)
    return re.sub(r"--.*", "", no_blocks)


def audit_source_files() -> dict[str, list[str]]:
    theorems_by_mod: dict[str, list[str]] = {}
    for name in MODULES + ["VerifyAll"]:
        path = LEAN_DIR / f"{name}.lean"
        raw = path.read_text(encoding="utf-8")
        code = strip_comments(raw)
        if re.search(r"\b(sorry|admit)\b", code):
            raise RuntimeError(f"Forbidden sorry/admit found in {path}")
        if re.search(r"^\s*axiom\b", code, flags=re.M):
            raise RuntimeError(f"Forbidden custom axiom declaration found in {path}")
        if name != "VerifyAll":
            thms = re.findall(r"^theorem\s+([A-Za-z0-9_']+)", code, flags=re.M)
            theorems_by_mod[name] = thms
    return theorems_by_mod


def compile_and_audit(theorems_by_mod: dict[str, list[str]]) -> None:
    (LEAN_BUILD / "TheoryLean").mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "LEAN_PATH": str(LEAN_BUILD)}

    ver = subprocess.run([str(LEAN_BIN), "--version"], check=True, capture_output=True, text=True)
    print(ver.stdout.strip())

    for mod in MODULES:
        src = LEAN_DIR / f"{mod}.lean"
        olean = LEAN_BUILD / "TheoryLean" / f"{mod}.olean"
        print(f"Checking {src.relative_to(ROOT)} ...")
        proc = subprocess.run(
            [str(LEAN_BIN), "-o", str(olean), str(src)],
            env=env,
            capture_output=True,
            text=True,
        )
        if proc.stdout:
            print(proc.stdout, end="")
        if proc.stderr:
            print(proc.stderr, end="", file=sys.stderr)
        if proc.returncode != 0:
            raise RuntimeError(f"Lean check failed for {mod}.lean (exit {proc.returncode})")

    print("Running axiom audit via theory/lean/VerifyAll.lean ...")
    audit = subprocess.run(
        [str(LEAN_BIN), str(LEAN_DIR / "VerifyAll.lean")],
        env=env,
        capture_output=True,
        text=True,
    )
    if audit.stderr:
        print(audit.stderr, end="", file=sys.stderr)
    if audit.returncode != 0:
        if audit.stdout:
            print(audit.stdout, end="")
        raise RuntimeError(f"VerifyAll.lean failed (exit {audit.returncode})")

    print(audit.stdout, end="")

    seen: dict[str, set[str]] = {}
    pat_none = re.compile(
        r"'TheoryLean\.([^']+)' does not depend on any axioms"
    )
    pat_some = re.compile(
        r"'TheoryLean\.([^']+)' depends on axioms: \[([^\]]*)\]",
        flags=re.S,
    )
    for m in pat_none.finditer(audit.stdout):
        seen[m.group(1)] = set()
    for m in pat_some.finditer(audit.stdout):
        axs = {a.strip() for a in m.group(2).split(",") if a.strip()}
        bad = axs - ALLOWED_AXIOMS
        if bad:
            raise RuntimeError(
                f"Theorem TheoryLean.{m.group(1)} uses disallowed axioms: {sorted(bad)}"
            )
        seen[m.group(1)] = axs

    expected = [t for mod in MODULES for t in theorems_by_mod[mod]]
    missing = sorted(set(expected) - set(seen))
    if missing:
        raise RuntimeError(f"Theorems missing from VerifyAll.lean axiom audit: {missing}")

    counts = ", ".join(f"{m}={len(theorems_by_mod[m])}" for m in MODULES)
    all_used = sorted(set().union(*seen.values())) if seen else []
    print(
        f"\nLEAN 4 VERIFICATION PASSED: {len(seen)}/{len(expected)} theorems verified "
        f"({counts}); 0 sorry; 0 custom axioms; axioms used = {all_used}."
    )


def main() -> int:
    ensure_lean()
    theorems_by_mod = audit_source_files()
    compile_and_audit(theorems_by_mod)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
