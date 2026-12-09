"""Performance harness end to end (bench/perf.py): needs ccx 2.24, hyperfine and
`cargo build --release`; skipped otherwise."""

import csv
import shutil
import subprocess
import sys
from pathlib import Path

import perf
import pytest

BENCH = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(
    not (perf.DEFAULT_CCX.exists() and shutil.which("hyperfine") and perf.CCX_RS.exists()),
    reason="needs ccx 2.24, hyperfine and target/release/ccx-rs",
)


def run_perf(tmp_path, *extra):
    out = tmp_path / "perf.csv"
    subprocess.run(
        [
            sys.executable,
            str(BENCH / "perf.py"),
            "--sizes",
            "1000",
            "--kinds",
            "C3D10",
            "--threads",
            "1,2",
            "--runs",
            "2",
            "--no-real",
            "--work",
            str(tmp_path / "work"),
            "--out",
            str(out),
            *extra,
        ],
        check=False,
        capture_output=True,
        text=True,
    )
    with open(out) as f:
        return list(csv.DictReader(f))


def test_one_command_writes_a_verified_timed_row_per_solver_and_thread_count(tmp_path):
    rows = run_perf(tmp_path)
    assert {(r["solver"], r["threads"]) for r in rows} == {
        ("ccx", "1"),
        ("ccx", "2"),
        ("ccx-rs", "1"),
        ("ccx-rs", "2"),
    }
    for row in rows:
        assert row["case"] == "C3D10_1k"
        assert row["verified"] == "yes", row
        assert int(row["equations"]) > 0
        times = [float(t) for t in row["times_s"].split(";")]
        assert len(times) == 2
        assert min(times) <= float(row["median_s"]) <= max(times)
        assert float(row["peak_rss_mb"]) > 0
    for row in rows:
        phases = [row[p] for p in perf.PHASES]
        if row["solver"] == "ccx-rs":
            assert all(float(p) >= 0 for p in phases)
        else:
            assert all(p == "" for p in phases)


def test_each_row_names_the_linear_solver_and_ordering_it_measured(tmp_path):
    rows = run_perf(tmp_path, "--ccx-rs-solvers", "faer")
    assert {(r["solver"], r["threads"], r["linear_solver"], r["ordering"]) for r in rows} == {
        ("ccx", "1", "spooles", ""),
        ("ccx", "2", "spooles", ""),
        ("ccx-rs", "1", "faer", "nd"),
        ("ccx-rs", "2", "faer", "nd"),
    }
    assert all(r["verified"] == "yes" and r["median_s"] for r in rows)


def test_appending_to_a_csv_without_linear_solver_columns_reads_them_as_before(tmp_path):
    old_columns = [c for c in perf.COLUMNS if c not in ("linear_solver", "ordering")]
    with open(tmp_path / "perf.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=old_columns, restval="")
        writer.writeheader()
        writer.writerow({"case": "old", "solver": "ccx", "threads": "1", "verified": "yes"})
        writer.writerow({"case": "old", "solver": "ccx-rs", "threads": "1", "verified": "yes"})
    rows = run_perf(tmp_path, "--append")
    old = {r["solver"]: (r["linear_solver"], r["ordering"]) for r in rows if r["case"] == "old"}
    assert old == {"ccx": ("spooles", ""), "ccx-rs": ("faer", "nd")}
    assert len(rows) == 6


def test_a_solver_that_disagrees_with_the_reference_is_not_timed(tmp_path):
    # A ccx stand-in that runs ccx and then corrupts every displacement it wrote.
    fake = tmp_path / "bad_ccx"
    fake.write_text(
        "#!/bin/sh\n"
        f'"{perf.DEFAULT_CCX}" "$@" || exit 1\n'
        "sed -i '' -E 's/^( -1 {9}[0-9])( |-)[0-9]/\\1\\29/' job.frd\n"
    )
    fake.chmod(0o755)
    rows = run_perf(tmp_path, "--ccx", str(fake), "--reference", str(perf.DEFAULT_CCX))
    ccx_rows = [r for r in rows if r["solver"] == "ccx"]
    assert ccx_rows and all(r["verified"] != "yes" and r["times_s"] == "" for r in ccx_rows)
    assert all(r["verified"] == "yes" for r in rows if r["solver"] == "ccx-rs")


def test_the_environment_file_records_the_linear_solvers_next_to_the_machine(tmp_path):
    environment = tmp_path / "environment.csv"
    run_perf(tmp_path, "--ccx-rs-solvers", "faer", "--environment", str(environment))
    with open(environment) as f:
        values = {row["key"]: row["value"] for row in csv.DictReader(f)}
    for key in ("ccx-rs commit", "ccx version", "machine", "cores", "memory", "rustc"):
        assert values[key], key
    assert values["ccx linear solver"] == "SPOOLES"
    assert values["ccx-rs linear solvers"] == "faer"
    for key in ("pastix version", "pastix BLAS", "BLAS threads (PaStiX runs)"):
        assert values[key] == "not measured", key
