#!/usr/bin/env python3
"""Performance harness: ccx-rs vs ccx 2.24 wall time, peak memory and ccx-rs phase times,
at several thread counts, on a C3D10/C3D20R size sweep and the real decks in bench/decks.

Per case: a reference run (ccx, 1 thread) gives the expected results. Every
(solver, threads) configuration is then run once under `/usr/bin/time -l` (peak RSS;
ccx-rs with --timing for the phase breakdown) and its .dat/.frd checked against the
reference with the spec gate (outputs.compare). Only a configuration that agrees is timed
with hyperfine (that first run is the warm-up). Rows go to the CSV as they finish.

Linear solvers: ccx factors with SPOOLES. ccx-rs is timed once per --ccx-rs-solvers entry
(CCX_RS_SOLVER in its environment): faer (default), and pastix once per --pastix-ordering entry
(CCX_RS_PASTIX_ORDERING: ccx-rs, the nested dissection faer factors with, or scotch, PaStiX's
own), with OPENBLAS_NUM_THREADS=1. PaStiX needs `cargo build --release --features pastix`.
Each configuration runs in its own work dir and is verified before it is timed; the run stops
if ccx-rs's --timing report names another linear solver. The CSV's linear_solver (spooles,
faer, pastix) and ordering (nd, scotch; empty for ccx) columns say what each row measured;
a CSV without them reads as spooles / faer / nd. --environment writes the run's environment
(report.py's keys plus the linear solvers, PaStiX version, its BLAS and the BLAS thread
setting) to a key,value CSV.

Usage (repo root, calculix-bench python, after `cargo build --release`):
  python3 bench/perf.py [--sizes 1000,10000,100000,300000] [--kinds C3D10,C3D20R]
                        [--threads 1,10] [--runs 5] [--no-real] [--no-sweep] [--append]
                        [--ccx-rs-solvers faer,pastix] [--pastix-ordering ccx-rs,scotch]
                        [--out bench/results/perf.csv] [--environment PATH]
                        [--work DIR] [--ccx PATH] [--reference PATH]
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
# --pastix-ordering value (CCX_RS_PASTIX_ORDERING) -> the CSV's ordering column.
PASTIX_ORDERINGS = {"ccx-rs": "nd", "scotch": "scotch"}
# Keeps BLAS to one thread next to PaStiX's own threads.
BLAS_THREADS = {"OPENBLAS_NUM_THREADS": "1"}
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
        "linear_solver",
        "ordering",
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


def read_perf(path):
    """The rows of a perf CSV ([] if there is none). A CSV written before the linear_solver and
    ordering columns measured ccx with SPOOLES and ccx-rs with faer on its nested dissection."""
    if not path.exists():
        return []
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        if not row.get("linear_solver"):
            ccx = row["solver"] == "ccx"
            row["linear_solver"] = "spooles" if ccx else "faer"
            row["ordering"] = "" if ccx else "nd"
    return rows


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


def configurations(ccx, ccx_rs_solvers, pastix_orderings):
    """(solver, linear solver, ordering, binary, environment variables) of every timed
    configuration: ccx, then ccx-rs once per linear solver (PaStiX once per ordering)."""
    yield "ccx", "spooles", "", ccx, {}
    for linear_solver in ccx_rs_solvers:
        if linear_solver == "faer":
            yield "ccx-rs", "faer", "nd", CCX_RS, {"CCX_RS_SOLVER": "faer"}
            continue
        for ordering in pastix_orderings:
            variables = {
                "CCX_RS_SOLVER": "pastix",
                "CCX_RS_PASTIX_ORDERING": ordering,
                **BLAS_THREADS,
            }
            yield "ccx-rs", "pastix", PASTIX_ORDERINGS[ordering], CCX_RS, variables


def environment(threads, variables):
    return dict(os.environ, OMP_NUM_THREADS=str(threads), **variables)


def run_once(exe, workdir, env, timing):
    """One run under /usr/bin/time -l: (stdout, stderr, peak RSS in MB). Raises on failure.
    ccx-rs prints its --timing report on stderr, followed by /usr/bin/time's lines."""
    command = ["/usr/bin/time", "-l", str(exe), "-i", "job"] + (["--timing"] if timing else [])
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


def timed_linear_solver(stderr):
    """The linear solver and CCX_RS_PASTIX_ORDERING ("" for faer) the `--timing` report names."""
    report = stderr.split(" ccx-rs timing", 1)[1]
    values = {"ordering": ""}
    for line in report.splitlines()[1:]:
        fields = line.split()
        if len(fields) == 2 and fields[0] in ("linear_solver", "ordering"):
            values[fields[0]] = fields[1]
    return values["linear_solver"], values["ordering"]


def agreement(workdir, reference):
    """'yes' if workdir's results pass the gate against the reference dir, else why not."""
    for suffix, read in (("dat", outputs.read_dat), ("frd", outputs.read_frd)):
        problem = outputs.compare(
            read(workdir / f"job.{suffix}"), read(reference / f"job.{suffix}")
        )
        if problem:
            return f"no: .{suffix} {problem}"
    return "yes"


def hyperfine(exe, workdir, env, runs):
    """Wall-clock times (s) of `runs` runs: {times, median, mean, stddev, min, max}
    (hyperfine 2.x JSON schema)."""
    export = workdir / "hyperfine.json"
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
        args.reference, reference, environment(1, {}), timing=False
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
    for solver, linear_solver, ordering, exe, variables in configurations(
        args.ccx, args.ccx_rs_solvers, args.pastix_ordering
    ):
        label = solver if linear_solver in ("spooles", "faer") else f"{solver}-pastix-{ordering}"
        for threads in args.threads:
            workdir = base / f"{label}_t{threads}"
            env = environment(threads, variables)
            row = dict(
                common,
                solver=solver,
                linear_solver=linear_solver,
                ordering=ordering,
                threads=threads,
            )
            if solver == "ccx" and threads == 1 and args.ccx == args.reference:
                workdir, stderr, rss = reference, reference_stderr, reference_rss
            else:
                prepare(workdir, deck)
                _, stderr, rss = run_once(exe, workdir, env, timing=solver == "ccx-rs")
            row["peak_rss_mb"] = f"{rss:.1f}"
            if solver == "ccx-rs":
                expected = (linear_solver, variables.get("CCX_RS_PASTIX_ORDERING", ""))
                if timed_linear_solver(stderr) != expected:
                    raise RuntimeError(
                        f"{workdir}: ccx-rs ran {timed_linear_solver(stderr)}, not {expected}"
                    )
                row.update(phase_times(stderr))
            row["verified"] = agreement(workdir, reference)
            if row["verified"] == "yes":
                row["load_avg_1m"] = f"{os.getloadavg()[0]:.2f}"
                result = hyperfine(exe, workdir, env, args.runs)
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
                f"{case:>14} {label:>20} t={threads:<3} verified={row['verified'][:60]} "
                f"median={row.get('median_s', '-')} s rss={row['peak_rss_mb']} MB",
                flush=True,
            )


def pkg_config(*options):
    """pkg-config's answer for PaStiX ("" if it has none), looking in $PASTIX_DIR first."""
    env = dict(os.environ)
    if pastix_dir := env.get("PASTIX_DIR"):
        env["PKG_CONFIG_PATH"] = os.pathsep.join(
            filter(None, [f"{pastix_dir}/lib/pkgconfig", env.get("PKG_CONFIG_PATH")])
        )
    try:
        result = subprocess.run(
            ["pkg-config", *options, "pastix"], env=env, capture_output=True, text=True
        )
    except OSError:
        return ""
    return result.stdout.strip() if result.returncode == 0 else ""


def pastix_blas(libs):
    for flag, name in (("openblas", "OpenBLAS"), ("Accelerate", "Accelerate"), ("mkl", "MKL")):
        if flag in libs:
            return name
    return "unknown"


def linear_solver_environment(ccx_rs_solvers, pastix_orderings):
    """The environment.csv keys of the linear solvers this run measures."""
    measured = [
        f"pastix (orderings {', '.join(pastix_orderings)})" if s == "pastix" else s
        for s in ccx_rs_solvers
    ]
    values = {"ccx linear solver": "SPOOLES", "ccx-rs linear solvers": "; ".join(measured)}
    if "pastix" not in ccx_rs_solvers:
        keys = ("pastix version", "pastix BLAS", "BLAS threads (PaStiX runs)")
        return values | dict.fromkeys(keys, "not measured")
    return values | {
        "pastix version": pkg_config("--modversion") or "unknown",
        "pastix BLAS": pastix_blas(pkg_config("--libs", "--static")),
        "BLAS threads (PaStiX runs)": " ".join(f"{k}={v}" for k, v in BLAS_THREADS.items()),
    }


def write_environment(path, ccx, ccx_rs_solvers, pastix_orderings):
    """report.py's environment keys plus the linear solvers', as a key,value CSV."""
    import report  # imported here: report imports this module

    environment = report.collect_environment(ccx)
    environment |= linear_solver_environment(ccx_rs_solvers, pastix_orderings)
    report.write_environment(path, environment)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--sizes", default="1000,10000,100000,300000", help="target DOF counts of the sweep"
    )
    parser.add_argument("--kinds", default="C3D10,C3D20R")
    parser.add_argument("--threads", default="1,10")
    parser.add_argument("--runs", type=int, default=5)
    parser.add_argument(
        "--ccx-rs-solvers",
        default="faer",
        help="linear solvers ccx-rs is timed with (CCX_RS_SOLVER): faer, pastix",
    )
    parser.add_argument(
        "--pastix-ordering",
        default="ccx-rs",
        help="orderings PaStiX is timed with (CCX_RS_PASTIX_ORDERING): ccx-rs, scotch",
    )
    parser.add_argument("--no-real", action="store_true", help="skip bench/decks")
    parser.add_argument("--no-sweep", action="store_true", help="only the real decks")
    parser.add_argument(
        "--append",
        action="store_true",
        help="keep the rows already in --out (resume an interrupted run)",
    )
    parser.add_argument("--out", type=Path, default=REPO / "bench/results/perf.csv")
    parser.add_argument("--environment", type=Path, help="write the run's environment.csv here")
    parser.add_argument("--work", type=Path, help="keep run directories here")
    parser.add_argument("--ccx", type=Path, default=DEFAULT_CCX, help="timed ccx binary")
    parser.add_argument(
        "--reference", type=Path, help="ccx binary for the reference results (default: --ccx)"
    )
    args = parser.parse_args()
    args.reference = args.reference or args.ccx
    args.threads = [int(t) for t in args.threads.split(",")]
    args.ccx_rs_solvers = args.ccx_rs_solvers.split(",")
    args.pastix_ordering = args.pastix_ordering.split(",")
    if unknown := set(args.ccx_rs_solvers) - {"faer", "pastix"}:
        parser.error(f"unknown --ccx-rs-solvers {', '.join(sorted(unknown))}")
    if unknown := set(args.pastix_ordering) - set(PASTIX_ORDERINGS):
        parser.error(f"unknown --pastix-ordering {', '.join(sorted(unknown))}")
    if not CCX_RS.exists():
        sys.exit(f"{CCX_RS} missing: run `cargo build --release` first")
    if args.work is None:
        args.work = Path(tempfile.mkdtemp(prefix="ccx-rs-perf-"))
    args.work = args.work.resolve()
    args.out.parent.mkdir(parents=True, exist_ok=True)

    if args.environment:
        write_environment(args.environment, args.ccx, args.ccx_rs_solvers, args.pastix_ordering)
    rows = read_perf(args.out) if args.append else []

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
