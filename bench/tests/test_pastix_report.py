"""The PaStiX comparison report (bench/pastix_report.py) from a perf CSV."""

import csv
import subprocess
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
FIELDS = [
    "case",
    "dofs",
    "solver",
    "linear_solver",
    "ordering",
    "threads",
    "verified",
    "median_s",
    "min_s",
    "max_s",
    "nnz_l",
    "order",
    "factorize",
    "load_avg_1m",
]


def row(solver, linear_solver, ordering, threads, median, factorize="", order="", nnz_l=""):
    return {
        "case": "C3D20R_100k",
        "dofs": "91488",
        "solver": solver,
        "linear_solver": linear_solver,
        "ordering": ordering,
        "threads": threads,
        "verified": "yes",
        "median_s": median,
        "min_s": median and f"{float(median) * 0.98:.4f}",
        "max_s": median and f"{float(median) * 1.03:.4f}",
        "nnz_l": nnz_l,
        "order": order,
        "factorize": factorize,
        "load_avg_1m": "1.5",
    }


def write_csv(path, rows, fields):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def build_report(tmp_path, rows):
    perf_csv = tmp_path / "perf.csv"
    environment = tmp_path / "environment.csv"
    out = tmp_path / "report.md"
    write_csv(perf_csv, rows, FIELDS)
    write_csv(environment, [{"key": "pastix version", "value": "6.5.0"}], ["key", "value"])
    subprocess.run(
        [
            sys.executable,
            str(BENCH / "pastix_report.py"),
            "--perf",
            str(perf_csv),
            "--environment",
            str(environment),
            "--out",
            str(out),
        ],
        check=True,
    )
    return out.read_text()


def table_line(report, *cells):
    return any(
        [cell.strip() for cell in line.strip().strip("|").split("|")][: len(cells)] == list(cells)
        for line in report.splitlines()
    )


def test_wall_times_per_linear_solver_and_the_best_pastix_against_faer(tmp_path):
    report = build_report(
        tmp_path,
        [
            row("ccx", "spooles", "", "10", "6.707"),
            row("ccx-rs", "faer", "nd", "10", "3.269", "2.209", "0.222", "121361085"),
            row("ccx-rs", "pastix", "nd", "10", "3.864", "1.403", "1.590", "106632954"),
            row("ccx-rs", "pastix", "scotch", "10", "3.465", "1.559", "1.108", "117389007"),
        ],
    )
    assert table_line(
        report, "C3D20R_100k", "91488", "10", "6.707", "3.269", "3.864", "3.465", "0.94"
    )
    assert table_line(report, "C3D20R_100k", "91488", "10", "0.222", "1.590", "1.108")
    assert table_line(report, "C3D20R_100k", "91488", "10", "2.209", "1.403", "1.559", "1.57")
    assert table_line(report, "C3D20R_100k", "91488", "10", "121.4", "106.6", "117.4")
    assert table_line(report, "pastix version", "6.5.0")


def test_an_unverified_configuration_shows_no_time_and_is_listed(tmp_path):
    unverified = row("ccx-rs", "pastix", "scotch", "1", "")
    unverified["verified"] = "no: u differs"
    report = build_report(
        tmp_path,
        [
            row("ccx", "spooles", "", "1", "18.654"),
            row("ccx-rs", "faer", "nd", "1", "6.316", "5.272", "0.221", "121361085"),
            unverified,
        ],
    )
    assert table_line(report, "C3D20R_100k", "91488", "1", "18.654", "6.316", "–", "–", "–")
    assert "no: u differs" in report


def test_the_wall_time_spread_and_the_single_run_phases_are_shown(tmp_path):
    report = build_report(
        tmp_path,
        [
            row("ccx", "spooles", "", "10", "6.707"),
            row("ccx-rs", "faer", "nd", "10", "3.269", "2.209", "0.222", "121361085"),
        ],
    )
    assert table_line(report, "C3D20R_100k", "91488", "10", "6.573–6.908", "3.204–3.367", "–", "–")
    assert "single run" in report
