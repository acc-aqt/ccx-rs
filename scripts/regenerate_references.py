#!/usr/bin/env python3
"""Regenerate the stored ccx reference outputs used by `cargo test`.

Runs the reference CalculiX binary on every tests/decks/*.inp (single-threaded, in a
temp dir) and stores <name>.dat, <name>.frd and <name>.sta (ccx's status file: attempts and
iterations per increment, a diagnostic that is not gated) in tests/reference/, plus
tests/reference/CCX_VERSION. A directory tests/decks/<name>/ (files for *INCLUDE) is copied
next to the deck, so include paths are relative to the deck's directory, which is ccx's
working directory. A deck whose name ends in `_fails` is a run ccx stops with exit 201; its
output up to the failure is stored.

Usage:  python3 scripts/regenerate_references.py [--ccx PATH]
The ccx binary defaults to $CCX, else the calculix-bench micromamba env.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "bench"))
from ccx_binary import DEFAULT_CCX, ccx_version  # noqa: E402

DECKS = REPO / "tests" / "decks"
REFERENCE = REPO / "tests" / "reference"
EXPECTED_VERSION = "2.24"
FAILURE_EXIT_CODE = 201
# The files of a reference output: the gated .dat and .frd, and the status file.
REFERENCE_SUFFIXES = (".dat", ".frd", ".sta")
# .frd header lines that change on every ccx run (run stamps, not results).
RUN_STAMP_PREFIXES = ("    1UDATE", "    1UTIME", "    1UCOMPILETIME", "    1UHOST")


def without_run_stamps(text: str) -> list[str]:
    return [line for line in text.split("\n") if not line.startswith(RUN_STAMP_PREFIXES)]


def store_reference(output: Path, reference: Path) -> None:
    """Copies `output` to `reference` unless they differ only in run-stamp header lines, so
    re-running ccx leaves unchanged references untouched in git."""
    new = output.read_text(errors="replace")
    if reference.is_file() and without_run_stamps(
        reference.read_text(errors="replace")
    ) == without_run_stamps(new):
        return
    shutil.copy(output, reference)


def run_deck(ccx: str, deck: Path) -> None:
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copy(deck, tmp)
        support = deck.with_suffix("")
        if support.is_dir():
            shutil.copytree(support, Path(tmp) / support.name)
        result = subprocess.run(
            [ccx, "-i", deck.stem], cwd=tmp, env=env, capture_output=True, text=True
        )
        expected = FAILURE_EXIT_CODE if deck.stem.endswith("_fails") else 0
        if result.returncode != expected:
            sys.exit(f"ccx failed on {deck.name} (exit {result.returncode}):\n{result.stdout}")
        for suffix in REFERENCE_SUFFIXES:
            store_reference(Path(tmp) / f"{deck.stem}{suffix}", REFERENCE / f"{deck.stem}{suffix}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ccx", default=os.environ.get("CCX", str(DEFAULT_CCX)))
    args = parser.parse_args()

    version = ccx_version(args.ccx)
    if version != EXPECTED_VERSION:
        sys.exit(f"reference binary must be ccx {EXPECTED_VERSION}, found {version}")
    REFERENCE.mkdir(parents=True, exist_ok=True)
    decks = sorted(DECKS.glob("*.inp"))
    for deck in decks:
        run_deck(args.ccx, deck)
        print(f"  {deck.name}")
    (REFERENCE / "CCX_VERSION").write_text(f"CalculiX Version {version}\n")
    print(f"regenerated {len(decks)} reference(s) with ccx {version}")


if __name__ == "__main__":
    main()
