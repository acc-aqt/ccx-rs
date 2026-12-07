#!/usr/bin/env python3
"""Classify the CalculiX test suite and store ccx 2.24 references for the in-scope decks.

Every <suite>/*.inp is copied (with its *INCLUDE files) into a temp dir and checked with
`ccx-rs --check -i <deck>`, so "in scope" is whatever ccx-rs itself accepts: coverage grows
when a feature lands and this script is re-run. A deck that fails the check is unsupported,
with ccx-rs's first error message as the reason. Decks listed in tests/suite/excluded.txt are
in scope but ill-posed for a ccx comparison (the file gives the reasons): their job dirs are
copied to tests/suite/excluded/<deck>/ so tests run them, but no reference is stored.
Decks listed in tests/suite/not_stored.txt are not-stored decks: once ccx-rs accepts them they
are recorded with the reason given there, and neither their job dir nor a reference is stored.
Decks listed in tests/suite/targets.txt (target decks of the current epic) get their reference
stored even while unsupported, so the gate finds it once they come into scope.

For every remaining in-scope deck this writes
  tests/suite/decks/<deck>/      the unmodified deck and its include files (the job dir)
  tests/suite/reference/<deck>.dat, .frd, .sta   ccx 2.24 output (single-threaded)
and tests/suite/classification.txt (one line per deck plus a summary). Both directories are
owned by this script: decks are re-copied on every run, references of decks neither in scope
nor targets are deleted, and a reference is rewritten only if more than ccx's run stamps
changed.

Usage:  python3 scripts/classify_test_suite.py [--suite DIR] [--ccx PATH] [--ccx-rs PATH]
The suite defaults to $CCX_TEST_SUITE, else ~/SoftwareProjects/calculix/test; ccx-rs defaults
to a fresh `cargo build --release` binary; ccx as in regenerate_references.py.
"""

import argparse
import collections
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from regenerate_references import (
    EXPECTED_VERSION,
    REFERENCE_SUFFIXES,
    REPO,
    store_reference,
)

sys.path.insert(0, str(REPO / "bench"))
from ccx_binary import DEFAULT_CCX, ccx_version

SUITE_DIR = REPO / "tests" / "suite"
DECKS = SUITE_DIR / "decks"
REFERENCE = SUITE_DIR / "reference"
EXCLUDED = SUITE_DIR / "excluded.txt"
EXCLUDED_DECKS = SUITE_DIR / "excluded"
NOT_STORED = SUITE_DIR / "not_stored.txt"
TARGETS = SUITE_DIR / "targets.txt"
CLASSIFICATION = SUITE_DIR / "classification.txt"
DEFAULT_SUITE = Path.home() / "SoftwareProjects/calculix/test"
INCLUDE = re.compile(r"^\s*\*\s*INCLUDE\s*,(.*)$", re.IGNORECASE)
INPUT = re.compile(r"INPUT\s*=\s*\"?([^,\"]+)\"?", re.IGNORECASE)
ERROR_PREFIX = re.compile(r"^\*ERROR reading input, line \d+ of [^:]+: ")


def read_list(path: Path) -> dict[str, str]:
    """`name  reason` lines; blank lines and `#` comments are ignored."""
    entries = {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            name, _, reason = line.partition(" ")
            entries[name] = reason.strip()
    return entries


def include_files(suite: Path, deck: Path) -> list[Path]:
    """Files named by *INCLUDE, recursively; paths are relative to the suite dir (ccx's CWD)."""
    found, pending = [], [deck]
    while pending:
        text = pending.pop().read_text(errors="replace")
        for line in text.splitlines():
            match = INCLUDE.match(line)
            name = match and INPUT.search(match.group(1))
            if name:
                relative = Path(name.group(1).strip())
                if (suite / relative).is_file() and relative not in found:
                    found.append(relative)
                    pending.append(suite / relative)
    return found


def stage(suite: Path, deck: Path, target: Path) -> None:
    shutil.copy(deck, target / deck.name)
    for relative in include_files(suite, deck):
        (target / relative).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(suite / relative, target / relative)


def check(ccx_rs: str, suite: Path, deck: Path) -> str | None:
    """None if ccx-rs accepts the deck, else the reason (first error line, location stripped)."""
    with tempfile.TemporaryDirectory() as tmp:
        stage(suite, deck, Path(tmp))
        result = subprocess.run(
            [ccx_rs, "--check", "-i", deck.stem], cwd=tmp, capture_output=True, text=True
        )
    if result.returncode == 0:
        return None
    # Warnings (e.g. long real fields) may precede the error on stderr.
    lines = result.stderr.strip().splitlines()
    errors = [line for line in lines if line.startswith("*ERROR")]
    first = (errors or lines or [f"exit code {result.returncode}"])[0]
    return ERROR_PREFIX.sub("", first)


def run_ccx(ccx: str, job_dir: Path, name: str) -> str | None:
    """Runs ccx in a copy of the job dir and stores the references; returns an error or None."""
    env = dict(os.environ, OMP_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / name
        shutil.copytree(job_dir, work)
        result = subprocess.run(
            [ccx, "-i", name], cwd=work, env=env, capture_output=True, text=True
        )
        if result.returncode != 0:
            return f"ccx 2.24 fails (exit {result.returncode})"
        for suffix in REFERENCE_SUFFIXES:
            store_reference(work / f"{name}{suffix}", REFERENCE / f"{name}{suffix}")
    return None


def store_target_reference(ccx: str, suite: Path, deck: Path) -> str | None:
    """Stores the references of an unsupported target deck, staged in a temp job dir;
    returns an error or None."""
    with tempfile.TemporaryDirectory() as tmp:
        job_dir = Path(tmp) / deck.stem
        job_dir.mkdir()
        stage(suite, deck, job_dir)
        return run_ccx(ccx, job_dir, deck.stem)


def status_of(
    name: str, check_error: str | None, excluded: dict[str, str], not_stored: dict[str, str]
) -> tuple[str, str]:
    """Status and reason of a deck from the outcome of check mode (None if ccx-rs accepts the
    deck, else its error) and the lists of excluded and not-stored decks."""
    if check_error is not None:
        return "unsupported", check_error
    if name in not_stored:
        return "not-stored", not_stored[name]
    if name in excluded:
        return "excluded", excluded[name]
    return "in-scope", ""


def build_ccx_rs() -> str:
    subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=REPO, check=True)
    return str(REPO / "target" / "release" / "ccx-rs")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--suite", default=os.environ.get("CCX_TEST_SUITE", str(DEFAULT_SUITE)))
    parser.add_argument("--ccx", default=os.environ.get("CCX", str(DEFAULT_CCX)))
    parser.add_argument("--ccx-rs", dest="ccx_rs")
    args = parser.parse_args()

    version = ccx_version(args.ccx)
    if version != EXPECTED_VERSION:
        sys.exit(f"reference binary must be ccx {EXPECTED_VERSION}, found {version}")
    ccx_rs = args.ccx_rs or build_ccx_rs()
    suite = Path(args.suite)
    decks = sorted(suite.glob("*.inp"))
    if not decks:
        sys.exit(f"no *.inp decks in {suite}")
    excluded = read_list(EXCLUDED)
    not_stored = read_list(NOT_STORED)
    targets = read_list(TARGETS)
    if set(targets) & set(not_stored):
        sys.exit(
            f"decks in targets.txt and not_stored.txt: {sorted(set(targets) & set(not_stored))}"
        )

    shutil.rmtree(DECKS, ignore_errors=True)
    shutil.rmtree(EXCLUDED_DECKS, ignore_errors=True)
    REFERENCE.mkdir(parents=True, exist_ok=True)
    rows = []
    # A failing target deck is reported after the loop, so the rebuild still completes.
    target_failures = []
    for deck in decks:
        name = deck.stem
        status, reason = status_of(name, check(ccx_rs, suite, deck), excluded, not_stored)
        if status == "unsupported":
            rows.append((name, status, reason))
            if name in targets:
                failure = store_target_reference(args.ccx, suite, deck)
                if failure:
                    target_failures.append(f"target deck {name}: {failure}")
        elif status == "not-stored":
            rows.append((name, status, reason))
        elif status == "excluded":
            job_dir = EXCLUDED_DECKS / name
            job_dir.mkdir(parents=True)
            stage(suite, deck, job_dir)
            rows.append((name, status, reason))
        else:
            job_dir = DECKS / name
            job_dir.mkdir(parents=True)
            stage(suite, deck, job_dir)
            failure = run_ccx(args.ccx, job_dir, name)
            if failure:
                shutil.rmtree(job_dir)
                rows.append((name, "excluded", failure))
            else:
                rows.append((name, "in-scope", ""))
        print(f"  {name:<40} {rows[-1][1]:<12} {rows[-1][2]}")
    (REFERENCE / "CCX_VERSION").write_text(f"CalculiX Version {version}\n")
    in_scope = {name for name, status, _ in rows if status == "in-scope"}
    for stale in REFERENCE.glob("*.*"):
        if stale.suffix in REFERENCE_SUFFIXES and stale.stem not in in_scope | set(targets):
            stale.unlink()
    write_classification(rows, set(excluded) - {d.stem for d in decks})
    unknown_not_stored = set(not_stored) - {d.stem for d in decks}
    if unknown_not_stored:
        print(f"WARNING: not_stored.txt names decks not in the suite: {sorted(unknown_not_stored)}")
    unknown_targets = set(targets) - {d.stem for d in decks}
    if unknown_targets:
        print(f"WARNING: targets.txt names decks not in the suite: {sorted(unknown_targets)}")
    if set(targets) & in_scope:
        print(f"targets.txt names in-scope decks (remove them): {sorted(set(targets) & in_scope)}")
    if target_failures:
        sys.exit("\n".join(target_failures))


def write_classification(rows, unknown_exclusions) -> None:
    counts = collections.Counter(status for _, status, _ in rows)
    reasons = collections.Counter(r for _, s, r in rows if s == "unsupported")
    lines = [
        "# Generated by scripts/classify_test_suite.py -- do not edit.",
        f"# decks: {len(rows)}  in-scope: {counts['in-scope']}  excluded: {counts['excluded']}"
        f"  not-stored: {counts['not-stored']}  unsupported: {counts['unsupported']}",
        "# top unsupported reasons:",
        *(f"#   {n:4d}  {reason}" for reason, n in reasons.most_common(15)),
        *(f"{name}\t{status}\t{reason}".rstrip() for name, status, reason in rows),
    ]
    CLASSIFICATION.write_text("\n".join(lines) + "\n")
    print("\n".join(line for line in lines[1:] if line.startswith("#")))
    if unknown_exclusions:
        print(f"WARNING: excluded.txt names decks not in the suite: {sorted(unknown_exclusions)}")


if __name__ == "__main__":
    main()
