#!/usr/bin/env python3
"""Performance harness: ccx-rs vs ccx 2.24 wall time, peak memory and ccx-rs phase times,
at several thread counts, on a C3D10/C3D20R size sweep and the real decks in bench/decks.

Per case: a reference run (ccx, 1 thread) gives the expected results. Every
(solver, threads) configuration is then run once under `/usr/bin/time -l` (peak RSS;
ccx-rs with --timing for the phase breakdown) and its .dat/.frd checked against the
reference with the spec gate (outputs.compare). Only a configuration that agrees is timed
with hyperfine (that first run is the warm-up). Rows go to the CSV as they finish.

Usage (repo root, calculix-bench python, after `cargo build --release`):
  python3 bench/perf.py [--sizes 1000,10000,100000,300000] [--kinds C3D10,C3D20R]
                        [--threads 1,10] [--runs 5] [--no-real] [--no-sweep] [--append]
                        [--out bench/results/perf.csv] [--work DIR] [--ccx PATH] [--reference PATH]
Run it on an otherwise idle machine that cannot sleep (`caffeinate -dimsu python3 ...`):
hyperfine measures wall time, so a system sleep inflates a run (visible as max_s >> median_s).
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import UTC, datetime
from pathlib import Path

import outputs
import sweep
from ccx_binary import CCX_RS, DEFAULT_CCX

REPO = Path(__file__).resolve().parent.parent
REAL_DECKS = REPO / "bench/decks"
PHASES = ["parse", "assemble", "order", "factorize", "solve", "recovery", "write", "total"]
COLUMNS = (
    [
        "case",
        "kind",
        "source",
        "nodes",
        "dofs",
        "equations",
        "solver",
        "threads",
        "verified",
        "runs",
        "median_s",
        "mean_s",
        "stddev_s",
        "min_s",
        "max_s",
        "times_s",
        "peak_rss_mb",
        "nnz_l",
    ]
    + PHASES
    + ["load_avg_1m", "date"]
)


def size_label(dofs):
    return f"{dofs // 1_000_000}M" if dofs >= 1_000_000 else f"{dofs // 1000}k"


def cases(kinds, sizes, real):
    """(case name, kind, source, deck text) for the sweep and the real decks."""
    for kind in kinds:
        for size in sizes:
            divisions = sweep.divisions_for_dofs(kind, size)
            yield (
                f"{kind}_{size_label(size)}",
                kind,
                "sweep",
                sweep.cantilever_deck(kind, divisions),
            )
    if real:
        for deck in sorted(REAL_DECKS.glob("*.inp")):
            text = deck.read_text()
            kind = re.search(r"TYPE\s*=\s*(\w+)", text, re.IGNORECASE).group(1).upper()
            yield deck.stem, kind, "real", text


def run_once(exe, workdir, threads, timing):
    """One run under /usr/bin/time -l: (stdout, stderr, peak RSS in MB). Raises on failure.
    ccx-rs prints its --timing report on stderr, followed by /usr/bin/time's lines."""
    command = ["/usr/bin/time", "-l", str(exe), "-i", "job"] + (["--timing"] if timing else [])
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    result = subprocess.run(command, cwd=workdir, env=env, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"{exe} failed ({result.returncode}): {result.stderr[-500:]}")
    rss = re.search(r"(\d+)\s+maximum resident set size", result.stderr)
    return result.stdout, result.stderr, int(rss.group(1)) / 2**20


def equations(ccx_stdout):
    match = re.search(r"number of equations\s+(\d+)", ccx_stdout)
    return int(match.group(1)) if match else ""


def phase_times(stderr):
    """Phase seconds and nnz_l from the `--timing` report (other stderr lines are ignored)."""
    report = stderr.split(" ccx-rs timing", 1)[1]
    names = PHASES + ["nnz_l"]
    values = {}
    for line in report.splitlines()[1:]:
        fields = line.split()
        if len(fields) >= 2 and fields[0] in names:
            values.setdefault(fields[0], fields[1])
    return {name: values[name] for name in names}


def agreement(workdir, reference):
    """'yes' if workdir's results pass the gate against the reference dir, else why not."""
    for suffix, read in (("dat", outputs.read_dat), ("frd", outputs.read_frd)):
        problem = outputs.compare(
            read(workdir / f"job.{suffix}"), read(reference / f"job.{suffix}")
        )
        if problem:
            return f"no: .{suffix} {problem}"
    return "yes"


def hyperfine(exe, workdir, threads, runs):
    """Wall-clock times (s) of `runs` runs: {times, median, mean, stddev, min, max}
    (hyperfine 2.x JSON schema)."""
    export = workdir / "hyperfine.json"
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    subprocess.run(
        [
            "hyperfine",
            "-N",
            "--warmup",
            "0",
            "--runs",
            str(runs),
            "--style",
            "none",
            "--export-json",
            str(export),
            f"{exe} -i job",
        ],
        cwd=workdir,
        env=env,
        check=True,
        capture_output=True,
    )
    result = json.loads(export.read_text())["results"][0]
    wall = result["summary"]["time_wall_clock"]
    times = [m["time_wall_clock"]["value"] for m in result["measurements"]]
    return dict(times=times, **{k: wall[k] for k in ("median", "mean", "stddev", "min", "max")})


def prepare(workdir, deck):
    if workdir.exists():
        shutil.rmtree(workdir)
    workdir.mkdir(parents=True)
    (workdir / "job.inp").write_text(deck)


def measure(case, kind, source, deck, args, write_row):
    base = args.work / case
    reference = base / "reference"
    prepare(reference, deck)
    reference_stdout, reference_stderr, reference_rss = run_once(
        args.reference, reference, 1, timing=False
    )
    nodes = len(re.findall(r"^\d+\s*,", deck.split("*ELEMENT")[0], re.MULTILINE))
    common = {
        "case": case,
        "kind": kind,
        "source": source,
        "nodes": nodes,
        "dofs": 3 * nodes,
        "equations": equations(reference_stdout),
    }
    for solver, exe in (("ccx", args.ccx), ("ccx-rs", CCX_RS)):
        for threads in args.threads:
            workdir = base / f"{solver}_t{threads}"
            row = dict(common, solver=solver, threads=threads)
            if solver == "ccx" and threads == 1 and args.ccx == args.reference:
                workdir, stderr, rss = reference, reference_stderr, reference_rss
            else:
                prepare(workdir, deck)
                _, stderr, rss = run_once(exe, workdir, threads, timing=solver == "ccx-rs")
            row["peak_rss_mb"] = f"{rss:.1f}"
            if solver == "ccx-rs":
                times = phase_times(stderr)
                row.update(times)
            row["verified"] = agreement(workdir, reference)
            if row["verified"] == "yes":
                row["load_avg_1m"] = f"{os.getloadavg()[0]:.2f}"
                result = hyperfine(exe, workdir, threads, args.runs)
                row.update(
                    runs=len(result["times"]),
                    median_s=f"{result['median']:.4f}",
                    mean_s=f"{result['mean']:.4f}",
                    stddev_s=f"{result['stddev'] or 0:.4f}",
                    min_s=f"{result['min']:.4f}",
                    max_s=f"{result['max']:.4f}",
                    times_s=";".join(f"{t:.4f}" for t in result["times"]),
                )
            row["date"] = datetime.now(UTC).isoformat(timespec="seconds")
            write_row(row)
            print(
                f"{case:>14} {solver:>6} t={threads:<3} verified={row['verified'][:60]} "
                f"median={row.get('median_s', '-')} s rss={row['peak_rss_mb']} MB",
                flush=True,
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--sizes", default="1000,10000,100000,300000", help="target DOF counts of the sweep"
    )
    parser.add_argument("--kinds", default="C3D10,C3D20R")
    parser.add_argument("--threads", default="1,10")
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument("--no-real", action="store_true", help="skip bench/decks")
    parser.add_argument("--no-sweep", action="store_true", help="only the real decks")
    parser.add_argument(
        "--append",
        action="store_true",
        help="keep the rows already in --out (resume an interrupted run)",
    )
    parser.add_argument("--out", type=Path, default=REPO / "bench/results/perf.csv")
    parser.add_argument("--work", type=Path, help="keep run directories here")
    parser.add_argument("--ccx", type=Path, default=DEFAULT_CCX, help="timed ccx binary")
    parser.add_argument(
        "--reference", type=Path, help="ccx binary for the reference results (default: --ccx)"
    )
    args = parser.parse_args()
    args.reference = args.reference or args.ccx
    args.threads = [int(t) for t in args.threads.split(",")]
    if not CCX_RS.exists():
        sys.exit(f"{CCX_RS} missing: run `cargo build --release` first")
    if args.work is None:
        args.work = Path(tempfile.mkdtemp(prefix="ccx-rs-perf-"))
    args.work = args.work.resolve()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    rows = []
    if args.append and args.out.exists():
        with open(args.out) as f:
            rows = list(csv.DictReader(f))

    def write_row(row):
        rows.append(row)
        with open(args.out, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=COLUMNS)
            writer.writeheader()
            writer.writerows(rows)

    sizes = [] if args.no_sweep else [int(s) for s in args.sizes.split(",")]
    for case in cases(args.kinds.split(","), sizes, not args.no_real):
        measure(*case, args, write_row)
    print(f"wrote {args.out} ({len(rows)} rows); run directories in {args.work}")


if __name__ == "__main__":
    main()
