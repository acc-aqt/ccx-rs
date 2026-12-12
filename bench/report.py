#!/usr/bin/env python3
"""Benchmark report: regenerates bench/REPORT.md, its section files and plots from the CSVs.

Reads <results>/accuracy.csv, accuracy_summary.csv, perf.csv, suite.csv (and
environment.csv if present), <suite-dir>/classification.txt and expected_failures.txt, and the
"report"-tagged entries of docs/ccx-notes.toml (shared with the README), and writes the Markdown
report with PNG plots in <report dir>/plots. The long sections go to files of their own beside
it, named after it (REPORT-accuracy.md, -waivers, -locking, -agreement, -performance), which
REPORT.md links; a section without content has no file, and an old one is removed. By default
the existing CSVs are reused; --rerun measures again first (release build, then the named harnesses):
  accuracy  bench/accuracy.py (analytical benchmarks, ccx-rs and ccx 2.24)      ~2 min
  models    bench/models.py (model picture and GIFs per benchmark, after accuracy)
  suite     every in-scope test-suite deck vs its stored ccx 2.24 reference    ~10 s
  perf      bench/perf.py under caffeinate (full sweep, 1 and 10 threads)      ~1-2 h
Re-measuring also rewrites <results>/environment.csv (machine, commit, ccx version and its
solver, given by --ccx-solver). Every speed ratio names that solver: ccx's direct solvers differ a
lot in speed.

The models step writes model_<benchmark>.png, deform_<benchmark>.gif and refine_<benchmark>.gif
into the plots folder; they are committed, and a plain run only links the ones that exist. It
needs cgx 2.24 (default ~/src/cgx/CalculiX/cgx_2.24/src/cgx, override with --cgx), an X display
for the cgx window (`open -a XQuartz`; DISPLAY defaults to :0) and ImageMagick (`magick`).
cgx build guide: https://github.com/acc-aqt/calculix-models/blob/main/docs/cgx-macos/README.md

Usage (repo root, calculix-bench python):
  python3 bench/report.py                       # reuse CSVs, regenerate report + plots
  python3 bench/report.py --rerun accuracy,suite  # or --rerun all
  python3 bench/report.py --rerun accuracy,models # refresh the benchmark media
"""

import argparse
import csv
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import tomllib
from datetime import UTC, datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import model_picture
import models
import outputs
from benchmarks import BENCHMARKS
from ccx_binary import CCX_RS, DEFAULT_CCX, DEFAULT_CCX_SOLVER, DEFAULT_CGX, ccx_version
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import NullFormatter

REPO = Path(__file__).resolve().parent.parent
PYTHON = sys.executable
PHASES = ["parse", "assemble", "order", "factorize", "solve", "recovery", "write"]
SOFT_GOAL_DOFS = 100_000
HARNESSES = ("accuracy", "models", "suite", "perf")
NOTES = REPO / "docs/ccx-notes.toml"

# Light-mode chart system (dataviz reference palette, validated per subset in use).
SURFACE, INK, INK_2, GRID, AXIS = "#ffffff", "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SLOTS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# Sequential ramp (one hue, light to dark) of the ratio chart: 0 to 1.
RATIO_RAMP = ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
# Fixed colour per element type: linear types take slots 1-4, quadratic types 5-8, so each
# convergence panel (linear or quadratic) shows one validated four-hue set.
ELEMENT_STYLE = {
    "C3D8": (SLOTS[0], "o"),
    "C3D8R": (SLOTS[1], "s"),
    "C3D4": (SLOTS[2], "^"),
    "C3D6": (SLOTS[3], "D"),
    "C3D20": (SLOTS[4], "o"),
    "C3D20R": (SLOTS[5], "s"),
    "C3D10": (SLOTS[6], "^"),
    "C3D15": (SLOTS[7], "D"),
}
# C3D8I runs in the locking cases only, where it is a fifth linear type: the violet of C3D10
# (a quadratic type) with a marker of its own.
LOCKING_STYLE = {"C3D8": ELEMENT_STYLE["C3D8"], "C3D8I": (SLOTS[6], "v")} | ELEMENT_STYLE
# Plane, shell and beam elements run in benchmarks of their own and take the style of a solid of
# their order; a beam that of the solid ccx makes of it.
ALL_STYLES = LOCKING_STYLE | {
    "CPS4": ELEMENT_STYLE["C3D8"],
    "CPS4R": ELEMENT_STYLE["C3D8R"],
    "CPS3": ELEMENT_STYLE["C3D4"],
    "CPS8": ELEMENT_STYLE["C3D20"],
    "CPS8R": ELEMENT_STYLE["C3D20R"],
    "CPS6": ELEMENT_STYLE["C3D10"],
    "CAX4": ELEMENT_STYLE["C3D8"],
    "CAX4R": ELEMENT_STYLE["C3D8R"],
    "CAX3": ELEMENT_STYLE["C3D4"],
    "CAX8": ELEMENT_STYLE["C3D20"],
    "CAX8R": ELEMENT_STYLE["C3D20R"],
    "CAX6": ELEMENT_STYLE["C3D10"],
    "S4": ELEMENT_STYLE["C3D8"],
    "S4R": ELEMENT_STYLE["C3D8R"],
    "S3": ELEMENT_STYLE["C3D4"],
    "S8": ELEMENT_STYLE["C3D20"],
    "S8R": ELEMENT_STYLE["C3D20R"],
    "S6": ELEMENT_STYLE["C3D10"],
    "B31": LOCKING_STYLE["C3D8I"],
    "B31R": ELEMENT_STYLE["C3D8R"],
    "B32": ELEMENT_STYLE["C3D20"],
    "B32R": ELEMENT_STYLE["C3D20R"],
}
LINEAR = [
    "C3D8",
    "C3D8R",
    "C3D4",
    "C3D6",
    "C3D8I",
    "CPS4",
    "CPS4R",
    "CPS3",
    "CAX4",
    "CAX4R",
    "CAX3",
    "S4",
    "S4R",
    "S3",
    "B31",
    "B31R",
]
QUADRATIC = [
    "C3D20",
    "C3D20R",
    "C3D10",
    "C3D15",
    "CPS8",
    "CPS8R",
    "CPS6",
    "CAX8",
    "CAX8R",
    "CAX6",
    "S8",
    "S8R",
    "S6",
    "B32",
    "B32R",
]
SOLVER_STYLE = {"ccx": (SLOTS[0], "o", "ccx 2.24"), "ccx-rs": (SLOTS[1], "s", "ccx-rs")}

# ---------------------------------------------------------------- inputs


def read_notes(path):
    """The entries of each list in the notes file that are tagged for the report."""
    with open(path, "rb") as f:
        notes = tomllib.load(f)
    return {
        kind: [e for e in notes.get(kind, []) if "report" in e["render"]]
        for kind in ("differences", "tolerance_decisions", "comparison_notes", "dev_vs_2_24")
    }


def read_csv(path):
    if not path.exists():
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def truthy(value):
    return str(value) == "True"


def read_classification(path):
    """Counts from the header, per-deck lines, top reasons."""
    counts, decks, reasons = {}, [], []
    in_reasons = False
    for line in path.read_text().splitlines():
        if line.startswith("# decks:"):
            tokens = line[2:].replace(":", "").split()
            counts = {tokens[i]: int(tokens[i + 1]) for i in range(0, len(tokens), 2)}
        elif line.startswith("# top unsupported reasons"):
            in_reasons = True
        elif line.startswith("#") and in_reasons:
            count, _, reason = line[1:].strip().partition("  ")
            reasons.append((reason.strip(), int(count)))
        elif line and not line.startswith("#"):
            name, status, *reason = line.split("\t")
            decks.append((name, status, reason[0] if reason else ""))
    return counts, decks, reasons


def read_expected_failures(path):
    """Deck names from `name  reason` lines."""
    lines = (line.split() for line in path.read_text().splitlines())
    return [fields[0] for fields in lines if fields and not fields[0].startswith("#")]


def in_scope(counts):
    """Decks that pass check mode and are stored, excluded decks included."""
    return counts.get("in-scope", 0) + counts.get("excluded", 0)


def coverage(counts, expected_failures):
    """In-scope decks that pass the gate: neither excluded nor an expected failure."""
    return counts.get("in-scope", 0) - len(expected_failures)


def coverage_breakdown(counts, expected_failures):
    failures = len(expected_failures)
    not_stored = counts.get("not-stored", 0)
    return (
        f"{in_scope(counts)} in scope, {counts.get('excluded', 0)} excluded, "
        f"{failures} expected failure{'' if failures == 1 else 's'}"
        + (f"; {not_stored} more supported but not stored" if not_stored else "")
    )


# ---------------------------------------------------------------- environment


def command_output(command):
    """stdout of command ("" if it cannot run); the exit code is ignored."""
    try:
        return subprocess.run(command, capture_output=True, text=True).stdout.strip()
    except OSError:
        return ""


def collect_environment(ccx, ccx_solver):
    commit = command_output(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"]) or "unknown"
    solver_sources = ["src", "Cargo.toml", "Cargo.lock"]
    if command_output(["git", "-C", str(REPO), "status", "--porcelain", "--"] + solver_sources):
        commit += " (with uncommitted solver changes)"
    memory = number(command_output(["sysctl", "-n", "hw.memsize"]))
    return {
        "measured (date)": datetime.now(UTC).isoformat(timespec="seconds"),
        "ccx-rs commit": commit,
        "ccx version": f"CalculiX {version} ({ccx})"
        if (version := ccx_version(ccx))
        else "unknown",
        "ccx solver": ccx_solver,
        "machine": command_output(["sysctl", "-n", "machdep.cpu.brand_string"])
        or platform.processor(),
        "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "cores": str(os.cpu_count()),
        "memory": f"{memory / 2**30:.0f} GB" if memory else "unknown",
        "load average (1, 5, 15 min)": " ".join(f"{v:.2f}" for v in os.getloadavg()),
        "rustc": command_output(["rustc", "--version"]) or "unknown",
    }


def write_environment(path, environment):
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["key", "value"])
        writer.writerows(environment.items())


def read_environment(path):
    return {row["key"]: row["value"] for row in read_csv(path)}


def ccx_solver(environment):
    return environment.get("ccx solver", "solver not recorded")


def ccx_label(environment):
    return f"ccx 2.24 ({ccx_solver(environment)})"


# ---------------------------------------------------------------- re-measuring


def build_release():
    subprocess.run(["cargo", "build", "--release"], cwd=REPO, check=True)


def run_accuracy(results):
    subprocess.run(
        [PYTHON, str(REPO / "bench/accuracy.py"), "--jobs", "6", "--out", str(results)],
        cwd=REPO,
        check=True,
    )


def run_perf(results):
    command = [PYTHON, str(REPO / "bench/perf.py"), "--out", str(results / "perf.csv")]
    if shutil.which("caffeinate"):
        command = ["caffeinate", "-dimsu"] + command
    subprocess.run(command, cwd=REPO, check=True)


def run_suite(results, suite_dir, ccx_rs):
    """Every stored in-scope deck through ccx-rs, gated against its ccx 2.24 reference. A deck
    with a nonlinear step that does not pass is followed by both solvers' iterations."""
    rows = []
    tolerances = read_tolerances(suite_dir / "tolerances.txt")
    for deck_dir in sorted(p for p in (suite_dir / "decks").iterdir() if p.is_dir()):
        rel = tolerances.get(deck_dir.name, outputs.REL)
        row, iterations = run_suite_deck(deck_dir, suite_dir / "reference", ccx_rs, rel)
        rows.append(row)
        print(f"  {row['deck']:16} {row['status']:5} gate ratio {row['gate_ratio']}")
        if iterations:
            print(iterations)
    write_rows(results / "suite.csv", rows)


def read_tolerances(path):
    """{deck: relative gate tolerance} from `name  relative  reason` lines (tolerance decisions)."""
    tolerances = {}
    if path.exists():
        for line in path.read_text().splitlines():
            fields = line.split()
            if fields and not fields[0].startswith("#"):
                tolerances[fields[0]] = float(fields[1])
    return tolerances


def run_suite_deck(deck_dir, reference, ccx_rs, rel=outputs.REL):
    """The suite.csv row of the deck, and for a deck that does not pass the iteration table of
    outputs.iteration_table (None if it has no nonlinear step or a status file is missing)."""
    name = deck_dir.name
    with tempfile.TemporaryDirectory(prefix="ccx-rs-suite-") as tmp:
        work = Path(tmp) / name
        shutil.copytree(deck_dir, work)
        start = datetime.now()
        result = subprocess.run(
            [str(ccx_rs), "-i", name],
            cwd=work,
            capture_output=True,
            env=dict(os.environ, OMP_NUM_THREADS="1"),
        )
        seconds = (datetime.now() - start).total_seconds()
        if result.returncode != 0:
            row = {"deck": name, "status": "error", "gate_ratio": "", "seconds": f"{seconds:.3f}"}
            return row, suite_iteration_table(work, reference, name)
        ratio = max(
            outputs.gate_ratio(
                outputs.read_dat(work / f"{name}.dat"),
                outputs.read_dat(reference / f"{name}.dat"),
                rel,
            ),
            outputs.gate_ratio(
                outputs.read_frd(work / f"{name}.frd"),
                outputs.read_frd(reference / f"{name}.frd"),
                rel,
            ),
        )
        iterations = suite_iteration_table(work, reference, name) if ratio > 1.0 else None
    row = {
        "deck": name,
        "status": "pass" if ratio <= 1.0 else "fail",
        "gate_ratio": f"{ratio:.3g}",
        "seconds": f"{seconds:.3f}",
    }
    return row, iterations


def suite_iteration_table(work, reference, name):
    """Both solvers' attempts and iterations for a deck that did not pass; the status file is a
    diagnostic and never decides the status."""
    produced, stored = work / f"{name}.sta", reference / f"{name}.sta"
    if not (produced.exists() and stored.exists()):
        return None
    return outputs.iteration_table(outputs.read_sta(produced), outputs.read_sta(stored))


def write_rows(path, rows):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------- formatting


def table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines)


def percent(value):
    return f"{100 * float(value):+.3g}%"


def seconds(value):
    v = number(value)
    return "-" if v is None else f"{v:.3f}" if v < 10 else f"{v:.1f}"


def reported_only(summary_row):
    """A series without a rate or finest-mesh criterion: its ratio to the reference is the
    result."""
    return not summary_row["expected_rate"] and not summary_row["finest_limit"]


def verdict(summary_row):
    criteria = truthy(summary_row["rate_ok"]) and truthy(summary_row["finest_ok"])
    if not truthy(summary_row["outputs_agree"]):
        return "FAIL (ccx mismatch)"
    if reported_only(summary_row):
        return "reported"
    if criteria:
        return "ok"
    return "waived" if summary_row["exception"] else "FAIL"


def figure_link(plots, name, caption):
    return f"![{caption}]({plots.name}/{name})"


# ---------------------------------------------------------------- plots


def style_axes(ax, title=None):
    ax.set_facecolor(SURFACE)
    ax.grid(True, which="major", color=GRID, linewidth=1, linestyle="-")
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(colors=INK_2, labelsize=8, which="both")
    if title:
        ax.set_title(title, color=INK, fontsize=9, loc="left")


def new_figure(rows, cols, width, height, title, subtitle):
    plt.rcParams.update(
        {"font.family": "sans-serif", "font.size": 9, "text.color": INK, "axes.labelcolor": INK_2}
    )
    fig, axes = plt.subplots(rows, cols, figsize=(width, height), squeeze=False, facecolor=SURFACE)
    fig.text(
        0.01,
        1 - 0.22 / height,
        title,
        color=INK,
        fontsize=11,
        fontweight="bold",
        ha="left",
        va="top",
    )
    fig.text(0.01, 1 - 0.45 / height, subtitle, color=INK_2, fontsize=8.5, ha="left", va="top")
    return fig, axes


def series_line(ax, xs, ys, colour, marker, label):
    ax.plot(
        xs,
        ys,
        color=colour,
        linewidth=2,
        solid_joinstyle="round",
        solid_capstyle="round",
        marker=marker,
        markersize=6,
        markerfacecolor=colour,
        markeredgecolor=SURFACE,
        markeredgewidth=1.5,
        label=label,
    )


def save(fig, path):
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.7 / fig.get_figheight()))
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def plot_convergence(benchmark, rows, path):
    quantities = sorted({r["quantity"] for r in rows})
    fig, axes = new_figure(
        len(quantities),
        2,
        9,
        2.6 * len(quantities) + 0.8,
        f"Convergence: {benchmark}",
        "|relative error| of ccx-rs vs the analytical solution, by element size h "
        "(log-log; zero errors omitted)",
    )
    for i, quantity in enumerate(quantities):
        for j, (family, kinds) in enumerate((("linear", LINEAR), ("quadratic", QUADRATIC))):
            ax = axes[i][j]
            style_axes(ax, f"{quantity} - {family} elements")
            for kind in kinds:
                series = sorted(
                    (float(r["h"]), abs(float(r["error_ccx_rs"])))
                    for r in rows
                    if r["quantity"] == quantity
                    and r["element"] == kind
                    and float(r["error_ccx_rs"]) != 0.0
                )
                if series:
                    colour, marker = ALL_STYLES[kind]
                    series_line(ax, *zip(*series, strict=True), colour, marker, kind)
            if ax.lines:
                ax.set_xscale("log")
                ax.set_yscale("log")
                levels = sorted({x for line in ax.lines for x in line.get_xdata()})
                ax.set_xticks(levels, [f"{h:.3g}" for h in levels])
                ax.xaxis.set_minor_formatter(NullFormatter())
                ax.legend(fontsize=7.5, frameon=False, labelcolor=INK)
            ax.set_xlabel("element size h")
            ax.set_ylabel("|relative error|")
    save(fig, path)


def plot_accuracy_delta(rows, path):
    """ccx-rs vs ccx gate ratio per benchmark and mesh level (worst over the run's blocks)."""
    benchmarks = list(dict.fromkeys(r["benchmark"] for r in rows))
    cols = min(len(benchmarks), 3)
    grid_rows = math.ceil(len(benchmarks) / cols)
    floor = 1e-10
    fig, axes = new_figure(
        grid_rows,
        cols,
        9,
        2.6 * grid_rows + 1.1,
        "ccx-rs vs ccx 2.24: gate ratio per mesh level",
        "worst max|a-b| / allowed difference over all output blocks of a run; "
        f"<= 1 passes; identical outputs (0) drawn at {floor:g}",
    )
    for index, benchmark in enumerate(benchmarks):
        ax = axes[index // cols][index % cols]
        style_axes(ax, benchmark)
        ax.axhline(1.0, color=INK_2, linewidth=1, linestyle="--")
        for element, (colour, marker) in ALL_STYLES.items():
            worst = {}
            for r in rows:
                if r["benchmark"] == benchmark and r["element"] == element:
                    level = int(r["level"])
                    worst[level] = max(worst.get(level, 0.0), float(r["gate_ratio"]))
            if worst:
                levels = sorted(worst)
                series_line(
                    ax, levels, [max(worst[lv], floor) for lv in levels], colour, marker, element
                )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ax.set_ylim(floor / 3, 3.0)
        ax.set_xlabel("mesh level")
        ax.set_ylabel("gate ratio")
    for index in range(len(benchmarks), grid_rows * cols):
        axes[index // cols][index % cols].set_visible(False)
    handles = {}
    for ax in fig.axes:
        for handle, label in zip(*ax.get_legend_handles_labels(), strict=True):
            handles.setdefault(label, handle)
    fig.legend(
        list(handles.values()),
        list(handles),
        ncol=8,
        fontsize=7.5,
        frameon=False,
        labelcolor=INK,
        loc="upper left",
        bbox_to_anchor=(0.0, 1 - 0.62 / fig.get_figheight()),
    )
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.95 / fig.get_figheight()))
    fig.savefig(path, dpi=150, facecolor=SURFACE)
    plt.close(fig)


def perf_series(perf, solver, threads, kind, value):
    points = sorted(
        (int(r["dofs"]), number(r[value]))
        for r in perf
        if r["source"] == "sweep"
        and r["solver"] == solver
        and int(r["threads"]) == threads
        and r["kind"] == kind
        and number(r[value]) is not None
    )
    return points


def plot_perf_grid(perf, value, ylabel, title, subtitle, path):
    kinds = sorted({r["kind"] for r in perf if r["source"] == "sweep"})
    threads = sorted({int(r["threads"]) for r in perf})
    fig, axes = new_figure(len(kinds), len(threads), 9, 2.8 * len(kinds) + 0.8, title, subtitle)
    for i, kind in enumerate(kinds):
        for j, t in enumerate(threads):
            ax = axes[i][j]
            style_axes(ax, f"{kind}, {t} thread{'s' if t > 1 else ''}")
            for solver, (colour, marker, label) in SOLVER_STYLE.items():
                points = perf_series(perf, solver, t, kind, value)
                if points:
                    series_line(ax, *zip(*points, strict=True), colour, marker, label)
                    x, y = points[-1]
                    ax.annotate(
                        f"{y:.3g}",
                        (x, y),
                        xytext=(6, 0),
                        textcoords="offset points",
                        va="center",
                        fontsize=7.5,
                        color=INK,
                    )
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlabel("degrees of freedom")
            ax.set_ylabel(ylabel)
            ax.margins(x=0.15)
            ax.legend(fontsize=7.5, frameon=False, labelcolor=INK, loc="upper left")
    save(fig, path)


def plot_phases(perf, path):
    rows = [
        r
        for r in perf
        if r["solver"] == "ccx-rs"
        and number(r["total"]) is not None
        and (nominal_dofs(r) >= SOFT_GOAL_DOFS or r["source"] == "real")
    ]
    rows.sort(key=lambda r: (r["source"], r["kind"], int(r["dofs"]), int(r["threads"])))
    labels = [f"{r['case']}, {r['threads']}t" for r in rows]
    fig, axes = new_figure(
        1,
        1,
        9,
        0.42 * len(rows) + 1.6,
        "ccx-rs phase breakdown",
        "wall-clock seconds per phase (single --timing run per configuration, "
        "cases >= 100k DOF and real decks)",
    )
    ax = axes[0][0]
    style_axes(ax)
    ax.grid(True, axis="x", color=GRID)
    ax.grid(False, axis="y")
    left = [0.0] * len(rows)
    for k, phase in enumerate(PHASES):
        widths = [number(r[phase]) or 0.0 for r in rows]
        ax.barh(
            labels,
            widths,
            left=left,
            height=0.55,
            color=SLOTS[k],
            edgecolor=SURFACE,
            linewidth=1.5,
            label=phase,
        )
        left = [a + b for a, b in zip(left, widths, strict=True)]
    for y, total in enumerate(number(r["total"]) for r in rows):
        ax.annotate(
            f"{total:.3g} s",
            (total, y),
            xytext=(4, 0),
            textcoords="offset points",
            va="center",
            fontsize=7.5,
            color=INK,
        )
    ax.invert_yaxis()
    ax.set_xlabel("seconds")
    ax.margins(x=0.08)
    ax.legend(
        ncol=len(PHASES),
        fontsize=7.5,
        frameon=False,
        labelcolor=INK,
        loc="lower left",
        bbox_to_anchor=(0, 1.0),
    )
    save(fig, path)


def plot_speedup(perf, ccx, path):
    threads = sorted({int(r["threads"]) for r in perf})
    kinds = sorted({r["kind"] for r in perf if r["source"] == "sweep"})
    fig, axes = new_figure(
        1,
        len(threads),
        9,
        3.4,
        f"{ccx} time / ccx-rs time",
        "median wall clock at the same thread count; above 1 = ccx-rs faster",
    )
    for j, t in enumerate(threads):
        ax = axes[0][j]
        style_axes(ax, f"{t} thread{'s' if t > 1 else ''}")
        ax.axhline(1.0, color=AXIS, linewidth=1)
        for k, kind in enumerate(kinds):
            ccx = dict(perf_series(perf, "ccx", t, kind, "median_s"))
            rs = dict(perf_series(perf, "ccx-rs", t, kind, "median_s"))
            points = [(d, ccx[d] / rs[d]) for d in sorted(ccx) if d in rs]
            if points:
                x, y = points[-1]
                label = f"{kind} ({y:.2f}x at {x:,} DOF)"
                series_line(ax, *zip(*points, strict=True), SLOTS[k], "os"[k % 2], label)
        ax.set_xscale("log")
        ax.set_ylim(bottom=0)
        ax.set_xlabel("degrees of freedom")
        ax.set_ylabel("speed-up")
        ax.legend(fontsize=7.5, frameon=False, labelcolor=INK, loc="upper left")
    save(fig, path)


# ---------------------------------------------------------------- sections


def accuracy_section(rows, summary, plots, stem="REPORT"):
    files = section_files(stem)
    out = [
        "## Accuracy against analytical solutions",
        "",
        "Each benchmark is a mesh-refinement series per element type, run through ccx-rs "
        "and ccx 2.24 on identical decks (bench/accuracy.py, bench/benchmarks.py). Rate = "
        "observed convergence order of |error| in h from the two finest levels above the "
        'print-precision noise floor ("exact" = reproduced to print precision, "-" = one '
        "level above it: no rate). Verdict: "
        "ok = rate within 0.3 of the expected order and finest error within the limit; "
        f"waived = a documented element limitation (reasons in [Waivers]({files['waivers']})); "
        "a waiver never covers ccx-rs vs ccx agreement; reported = a benchmark on the coarse "
        "meshes of its paper, without a criterion: its ratio to the reference is the result "
        f"(see [Distorted meshes and locking]({files['locking']})).",
        "",
    ]
    body = [
        [
            s["benchmark"],
            s["element"],
            s["quantity"],
            s["levels"],
            s["finest_dof"],
            s["expected_rate"] or "-",
            s["observed_rate"],
            percent(s["finest_error"]),
            f"{100 * float(s['finest_limit']):g}%" if s["finest_limit"] else "-",
            verdict(s),
        ]
        for s in summary
    ]
    out.append(
        table(
            [
                "benchmark",
                "element",
                "quantity",
                "levels",
                "finest DOF",
                "expected rate",
                "observed rate",
                "finest error",
                "limit",
                "verdict",
            ],
            body,
        )
    )
    counts = {v: sum(1 for s in summary if verdict(s) == v) for v in ("ok", "waived", "reported")}
    reported = f"{counts['reported']} reported, " if counts["reported"] else ""
    out += [
        "",
        f"{len(summary)} benchmark/element/quantity series: {counts['ok']} ok, "
        f"{counts['waived']} waived, {reported}{len(summary) - sum(counts.values())} failed. "
        f"The reason for each waiver is in [Waivers]({files['waivers']}).",
    ]
    out += closed_form_notes(dict.fromkeys(r["benchmark"] for r in rows))
    out += ["", "### Convergence plots", ""]
    for benchmark in dict.fromkeys(r["benchmark"] for r in rows):
        series = [r for r in rows if r["benchmark"] == benchmark]
        if len({r["level"] for r in series}) < 2:
            continue
        if benchmark not in models.PICTURES:  # shown with its ratio table
            out += media_row(benchmark, plots)
        name = f"convergence_{benchmark}.png"
        plot_convergence(benchmark, series, plots / name)
        out += [figure_link(plots, name, f"convergence of {benchmark}"), ""]
    return out


def waivers_section(summary):
    """The documented element limitations behind the verdict `waived`, and the waivers on file
    that a series no longer needs."""
    out = [
        "## Waivers",
        "",
        "Why each series with the verdict `waived` in the accuracy table may miss its rate or "
        "its limit. A waiver never covers ccx-rs vs ccx agreement.",
        "",
    ]
    out += [
        f"- **{s['benchmark']} {s['element']} {s['quantity']}** "
        f"(finest error {percent(s['finest_error'])}, rate {s['observed_rate']}): {s['exception']}"
        for s in summary
        if s["exception"] and verdict(s) == "waived"
    ]
    unused = [s for s in summary if s["exception"] and verdict(s) == "ok"]
    if unused:
        out += [
            "",
            "Waivers on file whose series now meets both criteria: "
            + ", ".join(f"{s['benchmark']} {s['element']} {s['quantity']}" for s in unused)
            + ".",
        ]
    return out


# The cases without a criterion, by table: (heading, {benchmark: name of the case in the table}).
RATIO_TABLES = [
    (
        "MacNeal-Harder straight beam (6 x 1 x 1 cells)",
        {f"mh_straight_beam_{s}": s for s in ("rectangular", "trapezoidal", "parallelogram")},
    ),
    (
        "MacNeal-Harder curved and twisted beam (6 x 1 x 1 and 12 x 2 x 1 cells)",
        {"mh_curved_beam": "curved", "mh_twisted_beam": "twisted"},
    ),
    (
        "MacNeal-Harder thick cylinder (5 cells along the radius)",
        {f"mh_cylinder_nu{d}": f"nu = 0.{d}" for d in ("49", "499", "4999")},
    ),
    ("Cook's membrane (n x n cells)", {"cooks_membrane": ""}),
    (
        "Cook's membrane with plane stress elements (n x n cells)",
        {"cooks_membrane_plane_stress": ""},
    ),
    (
        "Scordelis-Lo roof with shell elements (n x n cells on a quarter)",
        {"scordelis_lo_roof": ""},
    ),
    (
        "Pinched cylinder with shell elements (n x n cells on an octant)",
        {"pinched_cylinder": ""},
    ),
    (
        "Cantilever with beam elements (5n elements along the length)",
        {"cantilever_beam": ""},
    ),
]
OFF_REFERENCE = 0.1  # an element further than this from the reference is listed as a finding
# Why the elements behave as the tables show. The numbers are those of the tables at the time
# of writing; the tables are regenerated, this text is not.
LOCKING_NOTES = [
    "**Linear elements in bending (C3D8, C3D4, C3D6).** With one element across the section "
    "they reach 0.6 to 25% of the tip displacement of the straight and the curved beam, on "
    "the rectangular mesh as on the distorted ones, and 7 to 47% on the twisted beam: "
    "constant or fully integrated linear strain cannot bend without shear (shear locking). "
    "ccx's C3D8 is the plain isoparametric brick; the HEXA(8) of the paper (0.981 on the "
    "rectangular beam, 0.069 on the trapezoidal one) is another formulation.",
    "**C3D8I** adds incompatible modes to C3D8 for bending. On the rectangular beam it reaches "
    "0.97 to 0.98 where C3D8 has 0.025 and 0.093, and 0.99 on the twisted beam. The modes need "
    "cells close to rectangular: 0.53 to 0.62 on the parallelogram mesh, 0.03 to 0.05 on the "
    "trapezoidal one. They also cure the locking in volume (0.986 on the cylinder at every "
    "Poisson ratio), and on Cook's membrane it starts at 0.875 against 0.478 for C3D8.",
    "**C3D8R in bending.** One integration point at the centre sees no bending strain when "
    "the section is one element deep, so the stiffness is that of ccx's hourglass control: "
    "2 to 7% of the tip displacement on the straight and curved beam, 60 to 65% on the "
    "twisted beam (two elements across the width). On Cook's membrane it needs n = 16 to come "
    "within 4%.",
    "**C3D20** reproduces the HEX20 of the paper to its three printed digits on the straight "
    "beam (in-plane / out-of-plane 0.970 / 0.961 rectangular, 0.886 / 0.920 trapezoidal, "
    "0.967 / 0.941 parallelogram) and the curved beam in plane (0.875), and is within 0.001 "
    "of it on the twisted beam (0.991 / 0.995); out of plane the curved beam is at 0.930 "
    "against 0.946 in the paper. "
    "The trapezoidal mesh costs it 4 to 9% against the rectangular one.",
    "**C3D20R** is not run on the straight beam: a row of single elements with 2 x 2 x 2 "
    "integration has a zero-energy mode, the stiffness matrix is singular, and ccx-rs stops "
    '(see "Singular models" in [Deliberate behavioural differences]({differences}); the paper '
    "notes the same singularity for its HEX20(R)). "
    "Where it runs it is the most accurate element of every case.",
    "**Quadratic tetrahedra and wedges (C3D10, C3D15)** match C3D20 on the rectangular beam "
    "(0.96 to 0.97) but lose most of it when the cells they split are distorted: 0.31 to 0.58 "
    "on the trapezoidal mesh and 0.69 to 0.85 on the parallelogram mesh. On the curved and "
    "twisted beam, where their curved edges follow the geometry, they stay within 11%.",
    "**Nearly incompressible material.** C3D8 locks in volume: 0.845, 0.359 and 0.053 of the "
    "bore displacement at nu = 0.49, 0.499 and 0.4999. C3D4 and C3D6 are at 0.62 to 0.79. "
    "C3D20 holds 0.999 and 0.986 and falls to 0.879 at nu = 0.4999. The elements with reduced "
    "integration (C3D8R 0.997, C3D20R 1.000) do not depend on the Poisson ratio, C3D10 and "
    "C3D15 (0.999 falling to 0.997) hardly.",
    "**Cook's membrane: skewed and tapered cells.** The quadratic elements are within 6% on "
    "2 x 2 cells (the tetrahedra and wedges within 11%) and within 1.1% (2.2%) on 4 x 4. The "
    "linear elements start at 0.20 to 0.48: C3D8 comes within 10% at n = 8, C3D8R at n = 16, "
    "C3D4 and C3D6 only at n = 32.",
    "**Cook's membrane: solid slab against plane stress.** The reference 23.96 is the "
    "converged value in plane stress. The slab of solid elements (half the thickness of 1, "
    "one element through it, free to contract at the clamped edge) converges to about 23.967: "
    "C3D20R gives 23.9560, 23.9629 and 23.9656 at n = 32, 64 and 128 (the last two outside "
    "this series). That is 0.03% above the reference, so a ratio within that of 1 is as close "
    "as the model gets.",
    "**Cook's membrane: plane stress elements.** ccx expands them into one layer of solid "
    "elements, which is the slab above: CPS4, CPS8, CPS8R, CPS3 and CPS6 give the ratios of "
    "C3D8, C3D20, C3D20R, C3D6 and C3D15 to 0.001. CPS4R is the exception: it is softer than "
    "C3D8R on every mesh (0.448 against 0.288 at n = 4).",
    "**Shells: the meshes.** A roof (a quarter of it) and a cylinder (an octant) of MacNeal and "
    "Harder, held by diaphragms, each with symmetry planes. ccx makes a knot where the normals "
    "of two shells at a node are more than 20 degrees apart, and ccx-rs stops there. The flat "
    "elements S3, S4 and S4R would need one on 2 x 2 cells of the roof and on 4 x 4 of the "
    "cylinder, so their series leave these levels out.",
    "**Shells: S8R** is the best shell element of ccx: within 1.5% on the roof from n = 2, and "
    "0.870, 0.973 and 1.004 on the cylinder at n = 4, 8 and 16. Beyond that the deflection "
    "under the point force keeps rising (1.014 at n = 32): the reference is that of thin "
    "shells, while a solid, also the one ccx makes of a shell, has no finite deflection under a "
    "point force.",
    "**Shells: S4, S8 and S6** lock on coarse meshes and converge. All three need n = 8 on the "
    "roof and n = 32 on the cylinder to come within 6%, the quadratic S8 and S6 with more "
    "nodes for little gain over S4 (0.524 and 0.701 against 0.450 on the cylinder at n = 8).",
    "**Shells: S3** becomes one layer of the linear wedge C3D6, which locks in bending: it "
    "reaches 0.71 (roof) and 0.70 (cylinder) at n = 64.",
    "**Shells: S4R does not converge.** It becomes one layer of C3D8R, whose one integration "
    "point sees no bending, so that the bending stiffness is that of ccx's hourglass control "
    "and falls with the mesh size. From far too stiff (0.02 on the coarsest meshes) the "
    "deflection of the roof passes the reference and reaches 1.38 at n = 64; at n = 128, "
    "outside this series, ccx-rs has 2.04 and, on the cylinder, 1.55.",
    "**Beams.** The Timoshenko cantilever of the [convergence section]({accuracy}) with beam "
    "elements, held "
    "at the root node and loaded at the tip node: ccx makes one solid element across the "
    "section of each beam. B32 and B32R (C3D20 and C3D20R) are within 0.3% from n = 1, and "
    "B31 (C3D8I) within 0.7%: its incompatible modes bend. B31R becomes C3D8R, whose one "
    "integration point sees no bending: the beam is 5.4 times too soft at n = 2 and 8.1 times "
    "at n = 16, held only by ccx's hourglass control.",
]


def ratio_table(names, rows):
    """Ratio to the reference per element, one line per case, quantity, level and solver."""
    rows = [r for r in rows if r["benchmark"] in names]
    run = {r["element"] for r in rows}
    solids = run <= LOCKING_STYLE.keys()
    elements = [e for e in ALL_STYLES if (e in LOCKING_STYLE if solids else e in run)]
    levels = sorted({int(r["level"]) for r in rows})
    cases = {}
    for r in rows:
        key = (r["benchmark"], r["quantity"], int(r["level"]))
        cases.setdefault(key, {})[r["element"]] = r
    body = []
    for benchmark, quantity, level in sorted(
        cases, key=lambda k: (list(names).index(k[0]), k[1], k[2])
    ):
        label = names[benchmark] or f"n = {level}"
        if names[benchmark] and len(levels) > 1:
            label += f", n = {level}"
        runs = cases[(benchmark, quantity, level)]
        for column, solver in (("ccx_rs", "ccx-rs"), ("ccx", "ccx 2.24")):
            ratios = [
                f"{float(runs[e][column]) / float(runs[e]['exact']):.3f}" if e in runs else "-"
                for e in elements
            ]
            body.append([label, quantity, solver, *ratios])
    return table(["case", "quantity", "solver", *elements], body)


def off_reference(benchmark, rows):
    """'C3D8 (0.026 in_plane_shear), ...': each element whose worst ccx-rs ratio on the
    coarsest mesh it runs on (the only one of a MacNeal-Harder problem) is further than
    OFF_REFERENCE from 1."""
    rows = [r for r in rows if r["benchmark"] == benchmark]
    worst, coarsest = {}, {}
    for r in rows:
        level = int(r["level"])
        coarsest[r["element"]] = min(level, coarsest.get(r["element"], level))
    for r in rows:
        if int(r["level"]) == coarsest[r["element"]]:
            error = float(r["error_ccx_rs"])
            if abs(error) > abs(worst.get(r["element"], (0.0, ""))[0]):
                worst[r["element"]] = (error, r["quantity"])
    return ", ".join(
        f"{element} ({1 + worst[element][0]:.3f} {worst[element][1]})"
        for element in ALL_STYLES
        if element in worst and abs(worst[element][0]) > OFF_REFERENCE
    )


def ratio_grid(rows):
    """(line labels, ratios per line) of the ratio chart of the solid elements: one line per
    case, quantity and level in the order of the tables, the ccx-rs ratio per element (None: not run), and a line
    (heading, None) before each table's lines."""
    lines = []
    for heading, names in RATIO_TABLES:
        cases = {}
        for r in rows:
            if r["benchmark"] in names and r["element"] in LOCKING_STYLE:
                key = (list(names).index(r["benchmark"]), r["quantity"], int(r["level"]))
                cases.setdefault(key, {})[r["element"]] = float(r["ccx_rs"]) / float(r["exact"])
        if not cases:
            continue
        lines.append((heading.split(" (")[0], None))
        several_levels = len({level for _, _, level in cases}) > 1
        for position, quantity, level in sorted(cases):
            name = list(names.values())[position]
            label = " ".join(filter(None, [name, quantity.replace("_", " ")]))
            if several_levels:
                label += f", n = {level}"
            ratios = cases[(position, quantity, level)]
            lines.append((label, [ratios.get(e) for e in LOCKING_STYLE]))
    return lines


def plot_ratio_grid(rows, path):
    """Heat map of the ccx-rs ratio to the reference: one hue, darker = closer to 1."""
    lines = ratio_grid(rows)
    elements = list(LOCKING_STYLE)
    height = 0.27 * len(lines) + 1.3
    fig, axes = new_figure(
        1,
        1,
        9,
        height,
        "Distorted meshes and locking: ratio to the reference",
        "computed displacement of ccx-rs / reference value, per element type; darker = closer "
        "to 1, blank = not run",
    )
    ax = axes[0][0]
    ramp = LinearSegmentedColormap.from_list("ratio", RATIO_RAMP)
    for y, (label, ratios) in enumerate(lines):
        if ratios is None:
            ax.text(-0.6, y, label, ha="left", va="center", fontsize=8.5, fontweight="bold")
            continue
        for x, ratio in enumerate(ratios):
            if ratio is None:
                continue
            shade = min(max(ratio, 0.0), 1.0)
            ax.add_patch(
                plt.Rectangle(
                    (x - 0.5, y - 0.5), 1, 1, facecolor=ramp(shade), edgecolor=SURFACE, lw=2
                )
            )
            ax.text(
                x,
                y,
                f"{ratio:.3f}",
                ha="center",
                va="center",
                fontsize=7.5,
                color=SURFACE if shade > 0.55 else INK,
            )
    ax.set_xlim(-0.5, len(elements) - 0.5)
    ax.set_ylim(len(lines) - 0.5, -0.5)
    ax.set_xticks(range(len(elements)), elements)
    ax.xaxis.tick_top()
    labelled = [y for y, (_, ratios) in enumerate(lines) if ratios is not None]
    ax.set_yticks(labelled, [lines[y][0] for y in labelled])
    ax.tick_params(length=0, colors=INK_2, labelsize=8)
    for side in ax.spines.values():
        side.set_visible(False)
    save(fig, path)


def picture_lines(names, plots):
    """The model pictures that exist of a table's benchmarks, each with a caption line."""
    out = []
    for benchmark, name in names.items():
        if not (plots / f"model_{benchmark}.png").exists():
            continue
        case = models.media_case(benchmark)
        words = model_picture.caption(case)
        if steps := case.probes.get("loads"):
            words += "; " + ", ".join(f"step {i} {q}" for i, q in enumerate(steps, 1))
        out += [
            figure_link(plots, f"model_{benchmark}.png", f"model of {benchmark}"),
            "",
            f"*Model, {name or benchmark}: {words}.*",
            "",
        ]
    return out


def locking_section(rows, summary, plots=None, stem="REPORT"):
    """The cases without a criterion: the ratio chart, per table the model pictures that exist
    and the ratios, the elements far from the reference and the notes on why. Empty if the
    results have no such case; without `plots` no chart is drawn and no picture linked."""
    reported = {s["benchmark"] for s in summary if reported_only(s)}
    rows = [r for r in rows if r["benchmark"] in reported]
    if not rows:
        return []
    out = [
        "## Distorted meshes and locking",
        "",
        "The solid-element problems of MacNeal and Harder (A proposed standard set of problems "
        "to test finite element accuracy, Finite Elements in Analysis and Design 1, 1985) and "
        "Cook's membrane, each on the coarse meshes of its paper (bench/benchmarks.py). Element "
        "types the papers do not have split each brick into six tetrahedra or two wedges. "
        "The tables give the ratio of the computed displacement to the reference value; a "
        "ratio below 1 is a model that is too stiff. A poor ratio is a property of the element "
        "on that mesh, shared by ccx 2.24 (its line is under each ccx-rs line), and not a "
        "failure: these series have no criterion and the verdict `reported`. `-` = the element "
        "does not run on the case. The Scordelis-Lo roof and the pinched cylinder do the same for "
        "the shell elements, and the cantilever for the beam elements, on successively finer "
        "meshes.",
        "",
    ]
    if plots:
        plot_ratio_grid(rows, plots / "locking_ratios.png")
        out += [figure_link(plots, "locking_ratios.png", "ratio to the reference"), ""]
    for heading, names in RATIO_TABLES:
        if any(r["benchmark"] in names for r in rows):
            out += [f"### {heading}", ""]
            out += picture_lines(names, plots) if plots else []
            out += [ratio_table(names, rows), ""]
    out += [
        f"### Elements more than {OFF_REFERENCE:.0%} from the reference",
        "",
        "Worst ratio of ccx-rs on the coarsest mesh each element runs on (the tables have the "
        "finer ones):",
        "",
    ]
    for benchmark in sorted(reported):
        out.append(f"- **{benchmark}**: {off_reference(benchmark, rows) or 'none'}")
    out += ["", "### Why", ""]
    out += [f"- {note.format(**section_files(stem))}" for note in LOCKING_NOTES]
    return out


def closed_form_notes(benchmarks):
    """The section on the benchmarks whose error is the same on every mesh and in both
    solvers, with the reason each one gives (`Benchmark.note`); nothing if none has one."""
    notes = [
        f"- **{name}**: {BENCHMARKS[name].note}"
        for name in benchmarks
        if name in BENCHMARKS and BENCHMARKS[name].note
    ]
    if not notes:
        return []
    heading = "### Differences from the closed form that ccx 2.24 shares on every mesh"
    return ["", heading, "", *notes]


def media_row(benchmark, plots):
    """One line linking the benchmark's media that exist, or nothing; the model picture adds
    a caption line."""
    links = [
        figure_link(plots, name, caption)
        for name, caption in models.media_files(benchmark).items()
        if (plots / name).exists()
    ]
    out = [" ".join(links), ""] if links else []
    if (plots / f"model_{benchmark}.png").exists() and benchmark in models.MEDIA:
        out += [f"*Model: {model_picture.caption(models.media_case(benchmark))}.*", ""]
    return out


def agreement_section(rows, summary, suite, plots, notes, stem="REPORT"):
    out = [
        "## Agreement between ccx-rs and ccx 2.24",
        "",
        "Gate (spec): per output block and step, max|a-b| <= 1e-6 max|b| + 1e-12, with "
        "identical block structure. Gate ratio = worst max|a-b| / allowed difference over all "
        "blocks of a run: <= 1 passes, 0 = identical. These decisions refine the spec gate "
        "(maintainer-approved):",
        "",
    ]
    out += entry_lines(notes["tolerance_decisions"]) + [""]
    out += ["How specific outputs are compared:", ""]
    out += entry_lines(notes["comparison_notes"]) + [""]
    by_benchmark = {}
    for s in summary:
        by_benchmark.setdefault(s["benchmark"], []).append(s)
    body = []
    for name, group in by_benchmark.items():
        decks = [r for r in rows if r["benchmark"] == name]
        runs = {(r["element"], r["level"]): r for r in decks}
        body.append(
            [
                name,
                len(runs),
                max(float(s["max_gate_ratio"]) for s in group),
                f"{max(float(s['max_ccx_rs_vs_ccx_error_diff']) for s in group):.2g}",
                "yes" if all(truthy(s["outputs_agree"]) for s in group) else "NO",
                *(
                    f"{sum(float(r[solver]) for r in runs.values()):.3g}"
                    for solver in ("seconds_ccx_rs", "seconds_ccx")
                ),
            ]
        )
    worst = max(rows, key=lambda r: float(r["gate_ratio"]))
    out.append(
        table(
            [
                "benchmark",
                "decks",
                "max gate ratio",
                "max error difference ccx-rs vs ccx",
                "all within gate",
                "run time ccx-rs (s)",
                "run time ccx 2.24 (s)",
            ],
            body,
        )
    )
    out += [
        "",
        "Run time: wall time of all decks of the benchmark, one thread per run, measured "
        "while the other decks of the harness ran in parallel (a rough figure; the timing "
        f"sweep is in [Performance]({section_files(stem)['performance']})).",
        "",
        f"Largest benchmark gate ratio: {worst['gate_ratio']} ({worst['benchmark']} "
        f"{worst['element']} level {worst['level']}, {int(worst['dof']):,} DOF).",
        "",
    ]
    plot_accuracy_delta(rows, plots / "accuracy_delta.png")
    out += [figure_link(plots, "accuracy_delta.png", "ccx-rs vs ccx gate ratio per mesh level")]
    if suite:
        worst = max(suite, key=lambda r: number(r["gate_ratio"]) or 0.0)
        passing = sum(1 for r in suite if r["status"] == "pass")
        out += [
            "",
            f"CalculiX test suite: {passing} of {len(suite)} stored in-scope decks within "
            f"the gate against ccx 2.24 references; max gate ratio {worst['gate_ratio']} "
            f"({worst['deck']}).",
            "",
            "<details><summary>Per-deck gate ratios</summary>",
            "",
            table(
                ["deck", "status", "gate ratio", "ccx-rs seconds"],
                [[r["deck"], r["status"], r["gate_ratio"], r["seconds"]] for r in suite],
            ),
            "",
            "</details>",
        ]
    return out


def coverage_section(classification, expected_failures):
    counts, decks, reasons = classification
    out = [
        "## CalculiX test-suite coverage",
        "",
        "scripts/classify_test_suite.py runs `ccx-rs --check` on every deck of the CalculiX "
        "test suite: a deck is in scope iff ccx-rs accepts every keyword, parameter and "
        "element type. In-scope decks are compared with ccx 2.24 output "
        "(tests/ccx_test_suite.rs in `cargo test`; re-checked here by bench/report.py), except "
        "the excluded ones. Coverage is the number of in-scope decks that pass the gate: "
        "in-scope decks minus excluded decks minus expected failures "
        "(tests/suite/expected_failures.txt). A not-stored deck (tests/suite/not_stored.txt) "
        "passes check mode but is neither stored in the repo nor compared: it is not in scope.",
        "",
        table(
            ["suite decks", "coverage", "in scope", "excluded", "expected failures", "unsupported"],
            [
                [
                    counts.get("decks", len(decks)),
                    coverage(counts, expected_failures),
                    in_scope(counts),
                    counts.get("excluded", 0),
                    len(expected_failures),
                    counts.get("unsupported", 0),
                ]
            ],
        ),
        "",
        "### Excluded in-scope decks",
        "",
    ]
    excluded = [f"- **{name}**: {reason}" for name, status, reason in decks if status == "excluded"]
    out += excluded or ["None."]
    out += [
        "",
        "### Not-stored decks",
        "",
    ]
    not_stored = [
        f"- **{name}**: {reason}" for name, status, reason in decks if status == "not-stored"
    ]
    out += not_stored or ["None."]
    out += [
        "",
        "### Top reasons for unsupported decks",
        "",
        table(["first unsupported feature", "decks"], reasons),
    ]
    return out


def median(perf, case, solver, threads):
    return number(cell(perf, case, solver, threads, "median_s"))


def cell(perf, case, solver, threads, column):
    for r in perf:
        if r["case"] == case and r["solver"] == solver and int(r["threads"]) == threads:
            return r[column]
    return ""


def time_with_spread(perf, case, solver, threads):
    """`median [min-max]` seconds of the timed runs, `-` if not timed."""
    values = [number(cell(perf, case, solver, threads, c)) for c in ("median_s", "min_s", "max_s")]
    if values[0] is None:
        return "-"
    if None in values:
        return seconds(values[0])
    median_s, low, high = values
    return f"{seconds(median_s)} [{seconds(low)}-{seconds(high)}]"


def ratio_text(ccx, rs):
    return "-" if ccx is None or rs is None else f"{ccx / rs:.2f}"


def perf_cases(perf):
    cases = {}
    for r in perf:
        cases.setdefault(r["case"], r)
    return sorted(cases.values(), key=lambda r: (r["source"] != "sweep", r["kind"], int(r["dofs"])))


def performance_section(perf, environment, plots, stem="REPORT"):
    files = section_files(stem)
    ccx_name = ccx_label(environment)
    loads = [number(r["load_avg_1m"]) for r in perf if number(r["load_avg_1m"]) is not None]
    dates = sorted(r["date"] for r in perf if r["date"])
    threads = sorted({int(r["threads"]) for r in perf})
    out = [
        "## Performance",
        "",
        f"bench/perf.py, ccx-rs against {ccx_name}, measured {dates[0][:16]} to {dates[-1][:16]} UTC on an otherwise idle "
        f"machine (no other workload; run under `caffeinate` so the machine cannot sleep; 1-minute "
        f"load average {min(loads):.2f}-{max(loads):.2f} when each timing started; this is the harness's "
        "own load: the 1-minute average decays slowly after the preceding verification and "
        "10-thread runs). Sweep = 2:1:1 "
        "steel box clamped at x=0 under gravity (bench/sweep.py); real decks = bench/decks. Every "
        "configuration is first run once and its results checked against the ccx 1-thread "
        "reference with the accuracy gate; only verified configurations are timed: hyperfine, "
        "that first run as warm-up, then 5 runs. Times are `median [min-max]` in seconds over "
        "the timed runs (every run in perf.csv). Threads: OMP_NUM_THREADS for both solvers "
        f"({', '.join(map(str, threads))}). Peak memory = maximum resident set size of the "
        "verification run.",
        "",
        "Scope: the size sweep covers C3D10 and C3D20R, the element types ticket #19 asks to "
        "time. The other six types (C3D4, C3D6, C3D8, C3D8R, C3D15, C3D20) are covered by the "
        f"[accuracy benchmarks]({files['accuracy']}) and the "
        f"[test suite]({files['agreement']}) but not timed. 1M DOF was not run: the sparse "
        "factor alone would exceed this machine's memory (see the "
        f"[soft performance goal]({files['report']}#soft-performance-goal)).",
        "",
        "Real decks: the NAFEMS LE10 fine meshes (C3D20 and C3D20R) from the calculix-models "
        "project, with only *EL PRINT S, COORD reduced to S. Those meshes are mapped, not "
        "unstructured. The I-beam and tube benchmarks (also mapped meshes, loaded through "
        "*COUPLING with *DISTRIBUTING or through *DISTRIBUTING COUPLING) pass `ccx-rs --check` "
        "since the constraint cards are supported, and all their mesh levels are within the gate "
        "against ccx 2.24; they are not in bench/decks yet, so they were not timed. No other "
        "calculix-models deck passes `ccx-rs --check`: the lens-cap studies use *SPRING and "
        "*RIGID BODY in a deck with a *CONTACT PAIR (their mesh include files have no step), "
        "and the tennis-impact studies use *SPRING, *MASS and *DYNAMIC. So no unstructured "
        "real deck could be timed.",
        "",
    ]
    header = ["case", "DOF"]
    for t in threads:
        header += [f"{ccx_name} {t}t", f"ccx-rs {t}t", f"speed-up {t}t"]
    header += ["RSS ccx 1t (MB)", "RSS ccx-rs 1t (MB)"]
    body = []
    for r in perf_cases(perf):
        line = [r["case"], f"{int(r['dofs']):,}"]
        for t in threads:
            ccx, rs = median(perf, r["case"], "ccx", t), median(perf, r["case"], "ccx-rs", t)
            line += [
                time_with_spread(perf, r["case"], "ccx", t),
                time_with_spread(perf, r["case"], "ccx-rs", t),
                ratio_text(ccx, rs),
            ]
        line += [
            cell(perf, r["case"], "ccx", 1, "peak_rss_mb"),
            cell(perf, r["case"], "ccx-rs", 1, "peak_rss_mb"),
        ]
        body.append(line)
    out += [
        table(header, body),
        "",
        f"Speed-up = {ccx_name} time / ccx-rs time at the same thread count.",
        "",
    ]
    unverified = [r for r in perf if r["verified"] != "yes"]
    if unverified:
        out += [
            "Configurations that failed verification (not timed): "
            + ", ".join(
                f"{r['case']} {r['solver']} {r['threads']}t ({r['verified']})" for r in unverified
            ),
            "",
        ]
    plot_perf_grid(
        perf,
        "median_s",
        "median wall clock (s)",
        "Wall-clock time vs problem size",
        "median of 5 hyperfine runs, log-log",
        plots / "timing.png",
    )
    plot_perf_grid(
        perf,
        "peak_rss_mb",
        "peak RSS (MB)",
        "Peak memory vs problem size",
        "maximum resident set size, log-log",
        plots / "memory.png",
    )
    plot_speedup(perf, ccx_name, plots / "speedup.png")
    plot_phases(perf, plots / "phases.png")
    out += [
        figure_link(plots, "timing.png", "wall-clock time scaling"),
        "",
        figure_link(plots, "speedup.png", f"speed-up of ccx-rs over {ccx_name}"),
        "",
        figure_link(plots, "memory.png", "peak memory scaling"),
        "",
    ]
    out += phase_section(perf, plots)
    return out


def phase_section(perf, plots):
    rows = [r for r in perf if r["solver"] == "ccx-rs" and number(r["total"]) is not None]
    rows.sort(key=lambda r: (r["source"] != "sweep", r["kind"], int(r["dofs"]), int(r["threads"])))
    out = [
        "### ccx-rs phase breakdown",
        "",
        "From `ccx-rs --timing` on the verification run (one run, so it can differ slightly "
        "from the hyperfine median). nnz(L) = stored factor entries.",
        "",
        table(
            ["case", "threads", "nnz(L)"] + PHASES + ["total"],
            [
                [r["case"], r["threads"], f"{int(float(r['nnz_l'])):,}"]
                + [seconds(r[p]) for p in PHASES]
                + [seconds(r["total"])]
                for r in rows
            ],
        ),
        "",
        figure_link(plots, "phases.png", "ccx-rs phase breakdown"),
        "",
    ]
    return out


def dominant_phase(row):
    phase = max(PHASES, key=lambda p: number(row[p]) or 0.0)
    total = number(row["total"]) or 1.0
    return phase, (number(row[phase]) or 0.0) / total


def nominal_dofs(row):
    """Target size of a sweep case (C3D10_100k -> 100000; the mesh lands near it), else the DOFs."""
    suffix = row["case"].rsplit("_", 1)[-1]
    if row["source"] == "sweep" and re.fullmatch(r"\d+[kM]", suffix):
        return int(suffix[:-1]) * (1000 if suffix[-1] == "k" else 1_000_000)
    return int(row["dofs"])


def factor_extrapolation(perf, target):
    """(kind, GB of factor values at `target` DOF, exponent) from the two largest sweep sizes."""
    best = None
    for kind in sorted({r["kind"] for r in perf if r["source"] == "sweep"}):
        points = sorted(
            (int(r["dofs"]), float(r["nnz_l"]))
            for r in perf
            if r["kind"] == kind
            and r["source"] == "sweep"
            and r["solver"] == "ccx-rs"
            and number(r["nnz_l"])
        )
        points = sorted(set(points))
        if len(points) < 2:
            continue
        (d1, n1), (d2, n2) = points[-2:]
        exponent = math.log(n2 / n1) / math.log(d2 / d1)
        gigabytes = n2 * (target / d2) ** exponent * 8 / 1e9
        if best is None or gigabytes > best[1]:
            best = (kind, gigabytes, exponent)
    return best


def soft_goal_section(perf, environment):
    ccx_name = ccx_label(environment)
    out = [
        "## Soft performance goal",
        "",
        f"Goal (spec story 69): ccx-rs no slower than ccx single-threaded at >= {SOFT_GOAL_DOFS:,} "
        "DOF. Sweep cases count by their nominal size (the 100k meshes have 91-92k DOF).",
        "",
    ]
    checked = []
    for r in perf_cases(perf):
        if nominal_dofs(r) < SOFT_GOAL_DOFS:
            continue
        ccx, rs = median(perf, r["case"], "ccx", 1), median(perf, r["case"], "ccx-rs", 1)
        if ccx is not None and rs is not None:
            checked.append((r["case"], int(r["dofs"]), ccx, rs))
    if not checked:
        return out + ["Not evaluated: no verified 1-thread timings at that size."]
    slower = [c for c in checked if c[3] > c[2]]
    phases = {r["case"]: r for r in perf if r["solver"] == "ccx-rs" and int(r["threads"]) == 1}
    out.append(f"Soft goal: **{'NOT MET' if slower else 'MET'}** against {ccx_name}")
    out.append("")
    if slower:
        out.append("Shortfall:")
        for case, dofs, ccx, rs in slower:
            phase, share = dominant_phase(phases[case])
            out.append(
                f"- {case} ({dofs:,} DOF): ccx-rs {rs:.2f} s vs {ccx_name} {ccx:.2f} s, "
                f"{rs / ccx:.2f}x "
                f"slower; {phase} takes {100 * share:.0f}% of the ccx-rs run."
            )
        out.append("")
    faster = [c for c in checked if c[3] <= c[2]]
    if faster:
        out.append(
            f"ccx-rs is no slower than {ccx_name} in: "
            + ", ".join(f"{case} ({ccx / rs:.2f}x faster)" for case, _, ccx, rs in faster)
            + "."
        )
        out.append("")
    largest = max(checked, key=lambda c: c[1])
    phase, share = dominant_phase(phases[largest[0]])
    out.append(
        f"Explanation: at >= {SOFT_GOAL_DOFS:,} DOF the run time is dominated by the sparse "
        f"factorization ({largest[0]}, ccx-rs 1 thread: {phase} {100 * share:.0f}% of the run). "
        "ccx-rs factors with faer's supernodal Cholesky after a nested-dissection ordering by "
        "recursive coordinate bisection (src/ordering.rs; it replaced AMD, which needed 5x the "
        f"factorization work on C3D20R at 100k DOF); ccx 2.24 factors with "
        f"{ccx_solver(environment)}. Assembly, ordering "
        "and stress recovery are a few percent each. With 10 threads the factorization "
        "parallelises in both solvers, while ccx-rs assembly and recovery are still "
        "sequential: that is the main remaining hotspot. At <= 10k DOF ccx-rs gains nothing "
        "from 10 threads."
    )
    extrapolation = factor_extrapolation(perf, 1_000_000)
    if largest[1] < 1_000_000 and extrapolation:
        kind, gigabytes, exponent = extrapolation
        out += [
            "",
            f"1M DOF was not run: nnz(L) grows about as n^{exponent:.2f} ({kind}, two largest "
            f"sizes), so the ccx-rs factor alone would need about {gigabytes:.0f} GB at 1M DOF; "
            "ccx's peak RSS follows the same trend. That exceeds the memory of this machine. "
            "`python3 bench/perf.py --sizes 1000000` runs it on a larger one.",
        ]
    return out


def markdown(text):
    return text.replace("*", "\\*").replace("|", "\\|")


def entry_lines(entries):
    return [f"- **{markdown(e['title'])}**: {markdown(e['text'])}" for e in entries]


DIFFERENCES = "Deliberate behavioural differences from ccx 2.24"


def differences_section(notes):
    out = [
        "## CalculiX development source vs ccx 2.24",
        "",
        "ccx-rs follows the development source for formulations and is judged against ccx "
        "2.24 output. Where the two differ:",
        "",
    ]
    out += entry_lines(notes["dev_vs_2_24"])
    out += [
        "",
        f"## {DIFFERENCES}",
        "",
        table(
            ["What", "ccx 2.24", "ccx-rs", "Why"],
            [
                [markdown(d[key]) for key in ("what", "ccx", "ccx_rs", "why")]
                for d in notes["differences"]
            ],
        ),
    ]
    return out


def environment_section(environment, perf):
    threads = sorted({r["threads"] for r in perf}, key=int)
    loads = [number(r["load_avg_1m"]) for r in perf if number(r["load_avg_1m"]) is not None]
    rows = [[key, value] for key, value in environment.items()]
    rows.append(["thread counts (perf)", ", ".join(threads) + " (OMP_NUM_THREADS, both solvers)"])
    if loads:
        rows.append(
            [
                "load average during perf (1 min, at each timing)",
                f"{min(loads):.2f}-{max(loads):.2f}",
            ]
        )
    rows.append(["report date", datetime.now(UTC).isoformat(timespec="seconds")])
    return ["## Environment", "", table(["item", "value"], rows)]


def headline(summary, classification, expected_failures):
    counts = classification[0]
    failed = sum(1 for s in summary if verdict(s).startswith("FAIL"))
    waived = sum(1 for s in summary if verdict(s) == "waived")
    reported = sum(1 for s in summary if verdict(s) == "reported")
    without_criterion = (
        f"{reported} reported without a criterion (distorted meshes and locking), "
        if reported
        else ""
    )
    worst = max((float(s["max_gate_ratio"]) for s in summary), default=0.0)
    agree = sum(1 for s in summary if truthy(s["outputs_agree"]))
    return [
        "## Summary",
        "",
        f"- Accuracy: {len(summary)} benchmark series, "
        f"{len(summary) - failed - waived - reported} meet the "
        f"rate and finest-mesh criteria, {waived} waived (documented element limitations), "
        f"{without_criterion}{failed} failed.",
        f"- ccx-rs vs ccx 2.24: {agree} of {len(summary)} benchmark series within the gate on "
        f"every level (max gate ratio {worst:.3g}).",
        f"- Test suite: coverage {coverage(counts, expected_failures)} of "
        f"{counts.get('decks', 0)} suite decks ({coverage_breakdown(counts, expected_failures)}), "
        f"{counts.get('unsupported', 0)} unsupported.",
    ]


# The long sections, each in a file of its own beside the report: (key, title of the file).
SECTION_FILES = [
    ("accuracy", "Accuracy against analytical solutions"),
    ("waivers", "Waivers"),
    ("locking", "Distorted meshes and locking"),
    ("agreement", "Agreement between ccx-rs and ccx 2.24"),
    ("performance", "Performance"),
]


def section_files(stem):
    """File name of each section file of the report `<stem>.md`, and `report` for the report,
    with the anchor of the deliberate differences in `differences`."""
    files = {key: f"{stem}-{key}.md" for key, _ in SECTION_FILES}
    files["report"] = f"{stem}.md"
    files["differences"] = f"{stem}.md#{anchor(DIFFERENCES)}"
    return files


def anchor(heading):
    """The anchor GitHub gives a Markdown heading."""
    return re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-")


def section_file(stem, title, lines):
    """A section file: its title, a link back to the report, then the section."""
    return [
        f"# ccx-rs v1 benchmark report: {title}",
        "",
        f"Part of the [benchmark report]({stem}.md).",
        "",
        *lines,
        "",
    ]


def contents(stem, sections, headings):
    """The list of the sections: the files of their own, then the headings of the report."""
    files = section_files(stem)
    titles = dict(SECTION_FILES)
    out = ["## Sections", ""]
    out += [f"- [{titles[key]}]({files[key]})" for key in sections]
    out += [f"- [{heading}](#{anchor(heading)})" for heading in headings]
    return out


def build_report(results, suite_dir, report, environment, notes):
    rows = read_csv(results / "accuracy.csv")
    summary = read_csv(results / "accuracy_summary.csv")
    perf = read_csv(results / "perf.csv")
    suite = read_csv(results / "suite.csv")
    classification = read_classification(suite_dir / "classification.txt")
    expected_failures = read_expected_failures(suite_dir / "expected_failures.txt")
    plots = report.parent / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    stem = report.stem
    sections = {
        "accuracy": accuracy_section(rows, summary, plots, stem),
        "waivers": waivers_section(summary),
        "locking": locking_section(rows, summary, plots, stem),
        "agreement": agreement_section(rows, summary, suite, plots, notes, stem),
        "performance": performance_section(perf, environment, plots, stem),
    }
    sections = {key: lines for key, lines in sections.items() if lines}
    soft_goal = soft_goal_section(perf, environment)
    lines = [
        "# ccx-rs v1 benchmark report",
        "",
        "Generated by `python3 bench/report.py` from the CSVs in bench/results (raw data), "
        f"with the long sections in files of their own ({stem}-*.md). "
        "Re-measure with `--rerun all` (see the script header).",
        "",
    ]
    lines += headline(summary, classification, expected_failures)
    lines += ["- " + next(line for line in soft_goal if line.startswith("Soft goal")), ""]
    rest = [
        environment_section(environment, perf),
        coverage_section(classification, expected_failures),
        soft_goal,
        differences_section(notes),
    ]
    headings = [line[3:] for part in rest for line in part if line.startswith("## ")]
    lines += contents(stem, sections, headings) + [""]
    for part in rest:
        lines += part + [""]
    report.write_text("\n".join(lines))
    titles = dict(SECTION_FILES)
    for key, title in titles.items():
        path = report.with_name(section_files(stem)[key])
        if key in sections:
            path.write_text("\n".join(section_file(stem, title, sections[key])))
        else:
            path.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--rerun", default="", help="comma list of accuracy,models,suite,perf, or all"
    )
    parser.add_argument("--results", type=Path, default=REPO / "bench/results")
    parser.add_argument("--suite-dir", type=Path, default=REPO / "tests/suite")
    parser.add_argument(
        "--report",
        type=Path,
        default=REPO / "bench/REPORT.md",
        help="main report; its section files are written beside it as <stem>-<section>.md",
    )
    parser.add_argument("--notes", type=Path, default=NOTES)
    parser.add_argument("--ccx", type=Path, default=Path(os.environ.get("CCX", DEFAULT_CCX)))
    parser.add_argument(
        "--ccx-solver",
        help=f"direct solver the --ccx binary is built with, recorded when re-measuring "
        f"(default {DEFAULT_CCX_SOLVER} for the calculix-bench ccx, else unknown)",
    )
    parser.add_argument("--cgx", type=Path, default=DEFAULT_CGX)
    args = parser.parse_args()
    rerun = set(HARNESSES) if args.rerun == "all" else {h for h in args.rerun.split(",") if h}
    unknown = rerun - set(HARNESSES)
    if unknown:
        sys.exit(f"unknown harness(es): {', '.join(sorted(unknown))}")
    if "models" in rerun and (missing := models.missing_tools(args.cgx)):
        sys.exit(
            f"--rerun models needs {', '.join(missing)}; see the cgx build guide {models.CGX_GUIDE}"
        )
    environment_file = args.results / "environment.csv"
    solver = args.ccx_solver or (DEFAULT_CCX_SOLVER if args.ccx == DEFAULT_CCX else "unknown")
    if rerun:
        build_release()
        write_environment(environment_file, collect_environment(args.ccx, solver))
    if "accuracy" in rerun:
        run_accuracy(args.results)
    if "models" in rerun:
        plots = args.report.parent / "plots"
        models.render_all(plots, read_csv(args.results / "accuracy.csv"), args.cgx)
        print("\n".join(models.size_lines(plots)))
    if "suite" in rerun:
        run_suite(args.results, args.suite_dir, CCX_RS)
    if "perf" in rerun:
        run_perf(args.results)
    environment = read_environment(environment_file) or collect_environment(args.ccx, solver)
    build_report(args.results, args.suite_dir, args.report, environment, read_notes(args.notes))
    print(
        f"wrote {args.report}, its section files {args.report.stem}-*.md "
        f"and plots in {args.report.parent / 'plots'}"
    )


if __name__ == "__main__":
    main()
