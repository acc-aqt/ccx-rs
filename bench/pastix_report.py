"""Markdown report of a PaStiX comparison run of bench/perf.py (#185).

    python bench/pastix_report.py --perf bench/results/pastix_perf.csv \
        --environment bench/results/pastix_environment.csv --out bench/results/pastix_perf.md

Tables per case and thread count: wall time of ccx (SPOOLES), ccx-rs with faer and ccx-rs with
PaStiX on each ordering, with the spread of the timed runs; the ordering (analysis) and factorize phases; nnz(L). Ratios are faer's
time over the faster PaStiX ordering's, so above 1 means PaStiX is faster. Unverified
configurations have no time and are listed at the end.
"""

import argparse
import csv
from pathlib import Path

from perf import read_perf

CONFIGURATIONS = {
    ("spooles", ""): "ccx SPOOLES",
    ("faer", "nd"): "ccx-rs faer",
    ("pastix", "nd"): "ccx-rs PaStiX nd",
    ("pastix", "scotch"): "ccx-rs PaStiX scotch",
}
FAER = ("faer", "nd")
PASTIX = [("pastix", "nd"), ("pastix", "scotch")]
MISSING = "–"
PHASE_NOTE = (
    "From a single run (the verification run before the timed runs), not a median: "
    "differences of a few percent are within noise."
)


def configuration(row):
    return (row["linear_solver"], row["ordering"])


def number(row, field):
    if row is None or row["verified"] != "yes" or not row.get(field):
        return None
    return float(row[field])


def seconds(value):
    return MISSING if value is None else f"{value:.3f}"


def millions(value):
    return MISSING if value is None else f"{value / 1e6:.1f}"


def faer_over_best_pastix(runs, field):
    faer = number(runs.get(FAER), field)
    pastix = [number(runs.get(key), field) for key in PASTIX]
    pastix = [value for value in pastix if value is not None]
    if faer is None or not pastix:
        return MISSING
    return f"{faer / min(pastix):.2f}"


def group(rows):
    """{(case, dofs, threads): {configuration: row}} in the order the rows were measured."""
    groups = {}
    for row in rows:
        key = (row["case"], row["dofs"], row["threads"])
        groups.setdefault(key, {})[configuration(row)] = row
    return groups


def table(header, lines):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(line) + " |" for line in lines]
    return "\n".join(out)


def wall_table(groups):
    header = ["case", "DOF", "threads", *CONFIGURATIONS.values(), "faer / best PaStiX"]
    lines = [
        [
            *key,
            *(seconds(number(runs.get(c), "median_s")) for c in CONFIGURATIONS),
            faer_over_best_pastix(runs, "median_s"),
        ]
        for key, runs in groups.items()
    ]
    return table(header, lines)


def spread(row):
    low, high = number(row, "min_s"), number(row, "max_s")
    return MISSING if low is None or high is None else f"{low:.3f}–{high:.3f}"


def spread_table(groups):
    header = ["case", "DOF", "threads", *CONFIGURATIONS.values()]
    lines = [[*key, *(spread(runs.get(c)) for c in CONFIGURATIONS)] for key, runs in groups.items()]
    return table(header, lines)


def phase_table(groups, field, ratio):
    solvers = [FAER, *PASTIX]
    header = ["case", "DOF", "threads", *(CONFIGURATIONS[c] for c in solvers)]
    header += ["faer / best PaStiX"] if ratio else []
    lines = []
    for key, runs in groups.items():
        line = [*key, *(seconds(number(runs.get(c), field)) for c in solvers)]
        lines.append(line + ([faer_over_best_pastix(runs, field)] if ratio else []))
    return table(header, lines)


def fill_table(groups):
    solvers = [FAER, *PASTIX]
    header = ["case", "DOF", "threads", *(CONFIGURATIONS[c] for c in solvers)]
    lines = [
        [*key, *(millions(number(runs.get(c), "nnz_l")) for c in solvers)]
        for key, runs in groups.items()
    ]
    return table(header, lines)


def unverified(rows):
    failed = [row for row in rows if row["verified"] != "yes"]
    if not failed:
        return "Every configuration passed the gate against ccx before it was timed."
    header = ["case", "threads", "configuration", "verified"]
    lines = [
        [row["case"], row["threads"], CONFIGURATIONS.get(configuration(row), "?"), row["verified"]]
        for row in failed
    ]
    return table(header, lines)


def environment_table(path):
    with open(path) as f:
        return table(["key", "value"], [[r["key"], r["value"]] for r in csv.DictReader(f)])


def build_report(rows, environment_path):
    groups = group(rows)
    loads = [float(row["load_avg_1m"]) for row in rows if row.get("load_avg_1m")]
    sections = [
        "# PaStiX against faer: benchmark tables",
        "Median wall time and phases in seconds, nnz(L) in millions. Ratios are faer's time "
        "over the faster PaStiX ordering's: above 1 means PaStiX is faster. PaStiX uses "
        "OpenBLAS (no AMX); faer uses its own kernels.",
        f"1-minute load average during the runs: {min(loads):.2f} to {max(loads):.2f}."
        if loads
        else "",
        "## Wall time",
        wall_table(groups),
        "## Wall time spread (fastest–slowest timed run)",
        spread_table(groups),
        "## Factorize",
        PHASE_NOTE,
        phase_table(groups, "factorize", ratio=True),
        "## Ordering and symbolic analysis",
        PHASE_NOTE,
        phase_table(groups, "order", ratio=False),
        "## nnz(L)",
        fill_table(groups),
        "## Unverified configurations",
        unverified(rows),
        "## Environment",
        environment_table(environment_path),
    ]
    return "\n\n".join(section for section in sections if section) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--perf", type=Path, required=True, help="perf CSV from bench/perf.py")
    parser.add_argument("--environment", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="Markdown file to write")
    args = parser.parse_args()
    args.out.write_text(build_report(read_perf(args.perf), args.environment))
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
