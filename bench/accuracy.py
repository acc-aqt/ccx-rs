#!/usr/bin/env python3
"""Analytical benchmark harness: refinement series for every element type, run through ccx-rs
and ccx 2.24 on identical decks.

Writes <out>/accuracy.csv (one row per benchmark, element, level, quantity) and
<out>/accuracy_summary.csv (observed rate, finest error and verdicts per benchmark, element,
quantity) and prints the summary. Exit code 1 if any criterion fails without a documented
exception (see EXCEPTIONS).

Usage (repo root, calculix-bench python, after `cargo build --release`):
  python3 bench/accuracy.py [--benchmarks cantilever,gravity_bar] [--kinds C3D8,C3D10]
                            [--max-level N] [--jobs N] [--out bench/results] [--work DIR]
"""

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import mesh as meshing
import outputs
from benchmarks import BENCHMARKS
from ccx_binary import CCX_RS, DEFAULT_CCX

REPO = Path(__file__).resolve().parent.parent
RATE_SLACK = 0.3
ALL_TYPES = [
    *meshing.LOCKING_TYPES,
    *meshing.PLANE_STRESS_TYPES,
    *meshing.AXISYMMETRIC_TYPES,
    *meshing.SHELL_TYPES,
    *meshing.BEAM_TYPES,
]
# Expected asymptotic rate of |error| in the element size h, by element order.
EXPECTED_RATE = {
    ("displacement", False): 2.0,
    ("displacement", True): 3.0,
    ("stress", False): 1.0,
    ("stress", True): 2.0,
}
# Relative errors below this are print round-off (.dat 7 digits; .frd 6 digits and ccx's
# 4-5 digit extrapolation literals, e.g. a2 = 1.1455), so no rate is measured there.
NOISE_FLOOR = {"displacement": 1e-6, "stress": 1e-4}
# (benchmark, element, quantity) -> why the element cannot meet the rate or finest-mesh
# criterion on these series. An exception waives only the rate/finest verdicts, never
# ccx-rs vs ccx agreement; it is reported in the summary next to the measured numbers.
_LOCKING = (
    "linear {0}: constant strain in the bending plane locks in bending (shear "
    "locking); converges at the expected rate but reaches 1% only beyond n=16 "
    "(70k DOF, the finest linear level)"
)
_CONTACT_SURFACE_STRESS = (
    "linear {0}: both quantities are read from the nodal stress on the contact surface, a "
    "first-order value that scatters from node to node where the two meshes do not match; "
    "{1} (30k DOF, the finest level). ccx 2.24 gives the same values, and the quadratic "
    "elements meet the limit"
)
_TIED_INTERFACE = (
    "linear {0}: the radial stress at the tied interface is a first-order nodal value of a "
    "stress with the gradient 2 B / b^3 = 0.8 p per unit radius; the error halves every level "
    "(rate {1}) to {2} at n=64 (the finest level), 1% needs n of about {3}. ccx 2.24 gives "
    "the same values; the hoop stress at the bore and the displacement of the outer surface "
    "meet the limit"
)
_SPOT_CONTACT = (
    "linear {0}: flat faces, so a polygon of 4n sides lies in one of 5n and the two touch near "
    "the corners only. The contact stress has rows for the points in contact alone, which carry "
    "a multiple of the mean pressure: their mean is {1} high at n=64 (220k DOF, the finest "
    "level), falling at rate 1. The resultant of the contact pressure is within 0.01% there. "
    "ccx 2.24 gives the same values, and the quadratic elements meet the limit"
)
_ALTERNATING_PRESSURE = (
    "{0}: {1} keeps the volume, which the element cannot follow at every integration point "
    "(volumetric locking). It answers with a pressure that alternates from point to point, and "
    "the extrapolation to a surface node, with elements on one side only, keeps it: {2}. ccx "
    "2.24 gives the same values, and C3D20R meets the limit"
)
_PLASTIC_BORE = (
    "the hoop stress at the bore is st = sr + Y with st - sr = Y met at every level, so the "
    "error is one of the pressure alone, and it is measured against Y - p = -0.27 Y"
)
_CREEP_SURFACE = (
    "st - sr at the bore, which is free of the pressure, meets the limit, and the error of "
    "the hoop stress falls with the mesh at the rate given"
)
_CENTRE_VALUE = (
    "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the bore is the stress half an element inside the wall, where the "
    "radial stress has risen by Y h / r: a first-order offset that halves every level"
)
EXCEPTIONS = {
    **{
        ("plastic_sphere", kind, "bore_hoop_stress"): _ALTERNATING_PRESSURE.format(
            kind, "plastic flow", _PLASTIC_BORE
        )
        for kind in ("C3D8", "C3D20", "C3D4", "C3D10", "C3D6")
    },
    ("plastic_sphere", "C3D8R", "bore_hoop_stress"): f"{_CENTRE_VALUE}, measured against "
    "Y - p = -0.27 Y",
    **{
        ("creep_cylinder", kind, quantity): _ALTERNATING_PRESSURE.format(
            kind, "creep flow", _CREEP_SURFACE
        )
        for kind, quantity in (
            ("C3D8", "bore_hoop_stress"),
            ("C3D8", "outer_hoop_stress"),
            ("C3D20", "bore_hoop_stress"),
            ("C3D4", "bore_hoop_stress"),
            ("C3D6", "bore_hoop_stress"),
        )
    },
    ("cantilever", "C3D4", "tip_deflection"): _LOCKING.format("tetrahedra"),
    ("cantilever", "C3D4", "root_stress"): _LOCKING.format("tetrahedra"),
    ("cantilever", "C3D6", "tip_deflection"): _LOCKING.format("wedges"),
    ("cantilever", "C3D6", "root_stress"): _LOCKING.format("wedges"),
    (
        "cantilever",
        "C3D8R",
        "root_stress",
    ): "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the root top fibre is the stress at (h/2, H/2-h/2): a first-order "
    "offset of about h/H (6.6% at n=16; rate 1 as expected)",
    **{
        (
            "cantilever_sections",
            kind,
            "cut_bending_moment",
        ): f"{why}: the section moment integrates the extrapolated nodal sxx over the cut; "
        f"the error falls by 4 per level (rate 2) to {finest} at n=16 (70k DOF, the finest "
        f"linear level), 1% needs n of about {needed}. The shear force meets both criteria"
        for kind, why, finest, needed in (
            ("C3D8R", "one integration point copied to all 8 nodes", "1.24%", 18),
            ("C3D4", "linear tetrahedra lock in bending (shear locking)", "2.32%", 25),
            ("C3D6", "linear wedges lock in bending (shear locking)", "2.46%", 26),
        )
    },
    **{
        ("rigid_end_moment", kind, quantity): _LOCKING.format(name)
        for kind, name in (("C3D4", "tetrahedra"), ("C3D6", "wedges"))
        for quantity in ("end_rotation", "end_deflection", "fibre_stress")
    },
    **{
        ("mean_rotation_bending", kind, "section_rotation"): _LOCKING.format(name)
        for kind, name in (("C3D4", "tetrahedra"), ("C3D6", "wedges"))
    },
    (
        "rigid_end_moment",
        "C3D8R",
        "fibre_stress",
    ): "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of "
    "about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both "
    "criteria",
    **{
        ("coupling_end_moment", kind, quantity): _LOCKING.format(name)
        for kind, name in (("C3D4", "tetrahedra"), ("C3D6", "wedges"))
        for quantity in ("end_rotation", "end_deflection", "fibre_stress")
    },
    (
        "coupling_end_moment",
        "C3D8R",
        "fibre_stress",
    ): "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of "
    "about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both "
    "criteria",
    (
        "coupling_end_moment",
        "C3D8",
        "fibre_stress",
    ): "the error of the nodal stress at the top fibre of the root changes its sign between "
    "the levels (+4.7%, -0.7%, -1.2%, -0.8% at n=2, 4, 8, 16), so it has no rate; it meets "
    "the 1% limit at n=16. The rotation and the deflection meet both criteria",
    **{
        ("distributing_end_moment", kind, quantity): _LOCKING.format(name)
        for kind, name in (("C3D4", "tetrahedra"), ("C3D6", "wedges"))
        for quantity in ("section_rotation", "section_deflection", "fibre_stress")
    },
    (
        "distributing_end_moment",
        "C3D8R",
        "fibre_stress",
    ): "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the top fibre is the stress at y = H/2-h/2: a first-order offset of "
    "about h/H (6.0% at n=16; rate 1 as expected). The rotation and the deflection meet both "
    "criteria",
    (
        "distributing_end_moment",
        "C3D8",
        "fibre_stress",
    ): "the error of the nodal stress at the top fibre of the root changes its sign between "
    "the levels (+4.7%, -0.7%, -1.2%, -0.8% at n=2, 4, 8, 16), so it has no rate; it meets "
    "the 1% limit at n=16. The rotation and the deflection meet both criteria",
    (
        "gravity_bar",
        "C3D8",
        "support_stress",
    ): "first-order nodal stress on the supported face, error 0.169/n exactly halving: 1.06% "
    "at n=16, below 1% from n=17",
    (
        "gravity_bar",
        "C3D8",
        "tip_displacement",
    ): "pre-asymptotic at a section corner: successive rates 1.10, 1.42, 1.58 rising toward 2; "
    "error already 0.016% at n=16",
    **{
        (
            "lame",
            kind,
            "bore_radial_stress",
        ): f"linear {kind}: the radial stress at the loaded bore is a first-order nodal value of a field "
        f"with gradient 2B/a^3 = 2.7 p per unit radius; the error halves every level (rate 1.0) to "
        f"{finest} at n=128 (200k DOF, the finest level), 1% needs n of about {needed}. Hoop stress "
        f"and u_r at the same nodes meet both criteria"
        for kind, finest, needed in (
            ("C3D8", "1.81%", 230),
            ("C3D8R", "1.04%", 135),
            ("C3D4", "1.17%", 150),
            ("C3D6", "1.30%", 170),
        )
    },
    **{
        (
            "kirsch",
            kind,
            quantity,
        ): f"linear {kind}: the hoop stress on the hole is a first-order nodal value at one node of a "
        f"field that falls from 3 S to -S along a quarter of the hole; the error halves every level "
        f"(rate {rate}) to {finest} at n=128 (200k DOF, the finest level), 1% needs n of about "
        f"{needed}. u_r at the hole meets both criteria"
        for kind, quantity, rate, finest, needed in (
            ("C3D8R", "hoop_stress_at_0", "0.98", "2.67%", 340),
            ("C3D8R", "hoop_stress_at_90", "0.98", "1.25%", 160),
            ("C3D4", "hoop_stress_at_0", "1.02", "2.32%", 300),
            ("C3D6", "hoop_stress_at_0", "1.02", "2.28%", 290),
        )
    },
    (
        "kirsch",
        "C3D4",
        "hoop_stress_at_90",
    ): "pre-asymptotic at one node: the error changes sign, -17.5, -5.5, -1.0, +0.04, +0.15, "
    "+0.11% at n=4..128, so the last two levels give rate 0.54; it is 0.11% at n=128",
    **{
        (
            "lame_sphere",
            kind,
            quantity,
        ): f"linear {kind}: the stress at the loaded bore is a first-order nodal value of a field "
        f"with gradient 3 p a^3 b^3 / ((b^3 - a^3) a^4) = 3.4 p per unit radius; the error halves "
        f"every level (rate {rate}) to {finest} at n=32 (108k DOF, the finest "
        f"level), 1% needs n of about {needed}. u_r at the same nodes meets both criteria"
        for kind, quantity, rate, finest, needed in (
            ("C3D8", "bore_radial_stress", "0.95", "9.06%", 290),
            ("C3D8", "bore_hoop_stress", "0.91", "5.27%", 170),
            ("C3D8R", "bore_radial_stress", "0.96", "5.22%", 170),
            ("C3D8R", "bore_hoop_stress", "0.96", "3.64%", 120),
            ("C3D4", "bore_radial_stress", "0.97", "6.57%", 210),
            ("C3D6", "bore_radial_stress", "0.97", "6.12%", 200),
            ("C3D6", "bore_hoop_stress", "0.91", "1.56%", 50),
        )
    },
    **{
        (benchmark, kind, "contact_pressure"): _SPOT_CONTACT.format(kind, high)
        for benchmark in ("concentric_cylinders", "concentric_cylinders_outer_slave")
        for kind, high in (("C3D8", "227%"), ("C3D8R", "188%"), ("C3D4", "230%"), ("C3D6", "227%"))
    },
    **{
        ("tied_cylinders", kind, "interface_radial_stress"): _TIED_INTERFACE.format(
            kind, rate, finest, needed
        )
        for kind, rate, finest, needed in (
            ("C3D8", "1.01", "2.12%", 140),
            ("C3D8R", "1.00", "1.20%", 80),
            ("C3D4", "1.00", "1.53%", 100),
            ("C3D6", "1.00", "1.50%", 100),
        )
    },
    **{
        ("hertz", kind, quantity): _CONTACT_SURFACE_STRESS.format(kind, what)
        for kind, quantity, what in (
            (
                "C3D8",
                "contact_radius",
                "the radius is +1.2, +18.9, +5.7% off at n=8, 12, 16 without settling",
            ),
            (
                "C3D8",
                "peak_pressure",
                "the peak pressure stays +5.8, +4.4, +5.3% high at n=8, 12, 16",
            ),
            (
                "C3D4",
                "contact_radius",
                "the radius is -28.5, -19.0, -13.9% off at n=8, 12, 16 (rate about 1)",
            ),
        )
    },
    (
        "nafems_le10",
        "C3D4",
        "syy_at_D",
    ): "linear tetrahedra in plate bending (constant strain through each element, shear "
    "locking): error +48.7, +23.3, +7.9, +2.3% at n=2..16 with the rate rising to 1.8; "
    "under 2% needs n=32 (~620k DOF), beyond the finest linear level (82k DOF)",
    **{
        (
            "nafems_r0031_1",
            kind,
            "szx_shear_span",
        ): f"linear {name}: the interlaminar shear stress on the interface is a first-order nodal "
        f"value of a stress that rises from zero at the bottom face to 4.1 MPa across the 0.1 mm "
        f"of the first ply; the magnitude is {errors}% low at n=2, 4, 8 (rate {rate}; 177k DOF, "
        f"the finest level), 5% needs n of about {needed}. sxx and uz meet the limit"
        for kind, name, errors, rate, needed in (
            ("C3D4", "tetrahedra", "54.0, 30.1, 14.7", "1.03", 24),
            ("C3D6", "wedges", "16.8, 8.7, 5.25", "0.72", 9),
        )
    },
    (
        "torsion",
        "C3D8R",
        "max_shear_stress",
    ): "one integration point at the element centre and ccx copies it to all 8 nodes, so the "
    "nodal stress at the middle of a side is the stress half an element inside the section: "
    "the error halves every level (rate 0.99) to 1.15% at n=128 (100k DOF, the finest level), "
    "1% needs n of about 150. The torque meets both criteria",
    (
        "rotating_disk",
        "C3D20R",
        "bore_hoop_stress",
    ): "pre-asymptotic at the bore: successive rates 1.30, 1.63, 1.76, 1.69. The last one dips "
    "because ccx's 4-digit a8 extrapolation literals (2.549, -0.683, 0.183, -0.04904; each row "
    "sums to 0.99996) put every nodal stress 4e-5 low, a fifth of the 0.021% error left at n=32. "
    "With unrounded literals the rates are 1.31, 1.64, 1.82, 1.91 rising toward 2 and the error "
    "at n=32 is 0.017%",
}
# The coupled cantilever has the nodal loads of the cantilever, so its solution and exceptions.
EXCEPTIONS.update(
    {
        ("coupled_cantilever", kind, quantity): reason
        for (benchmark, kind, quantity), reason in list(EXCEPTIONS.items())
        if benchmark == "cantilever"
    }
)

# benchmark -> relative part of the gate in the .frd ERROR block, where it is not the plain 1e-6.
# Each entry is a [[tolerance_decisions]] entry of docs/ccx-notes.toml.
ERROR_BLOCK_REL = {"nafems_r0031_1": 1e-5}


def run_solver(exe, case, workdir):
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / "job.inp").write_text(case.deck)
    env = dict(os.environ, OMP_NUM_THREADS="1")
    started = time.perf_counter()
    result = subprocess.run(
        [str(exe), "-i", "job"], cwd=workdir, env=env, capture_output=True, text=True
    )
    seconds = time.perf_counter() - started
    if result.returncode != 0:
        raise RuntimeError(
            f"{exe} failed on {case.name}:\n{result.stdout[-2000:]}{result.stderr[-2000:]}"
        )
    return outputs.read_dat(workdir / "job.dat"), outputs.read_frd(workdir / "job.frd"), seconds


def evaluate(benchmark, case, ccx_rs, ccx, work):
    dat_rs, frd_rs, seconds_rs = run_solver(ccx_rs, case, work / case.name / "ccx-rs")
    dat_cx, frd_cx, seconds_cx = run_solver(ccx, case, work / case.name / "ccx")
    error_rel = ERROR_BLOCK_REL.get(benchmark.name)
    mismatch = outputs.compare(dat_rs, dat_cx) or outputs.compare(frd_rs, frd_cx, error_rel)
    ratio = max(
        outputs.gate_ratio(dat_rs, dat_cx),
        outputs.gate_ratio(frd_rs, frd_cx, error_rel=error_rel),
    )
    shutil.rmtree(work / case.name)
    values_rs = benchmark.extract(case, dat_rs, frd_rs)
    values_cx = benchmark.extract(case, dat_cx, frd_cx)
    rows = []
    for quantity, exact in benchmark.exact().items():
        rs, cx = values_rs[quantity], values_cx[quantity]
        rows.append(
            {
                "benchmark": benchmark.name,
                "element": case.kind,
                "level": case.level,
                "h": case.h,
                "dof": case.dof,
                "quantity": quantity,
                "exact": exact,
                "ccx_rs": rs,
                "ccx": cx,
                "error_ccx_rs": (rs - exact) / abs(exact),
                "error_ccx": (cx - exact) / abs(exact),
                "outputs_agree": mismatch is None,
                "gate_ratio": f"{ratio:.3g}",
                "mismatch": mismatch or "",
                "seconds_ccx_rs": f"{seconds_rs:.3g}",
                "seconds_ccx": f"{seconds_cx:.3g}",
            }
        )
    return rows


def observed_rate(series, floor):
    """Rate from the two finest levels whose |error| is above the noise floor; None if fewer
    than two are (the element reproduces the solution to print precision)."""
    usable = [(r["h"], abs(r["error_ccx_rs"])) for r in series if abs(r["error_ccx_rs"]) > floor]
    if len(usable) < 2:
        return None
    (h1, e1), (h2, e2) = usable[-2], usable[-1]
    return math.log(e1 / e2) / math.log(h1 / h2)


def summarize(rows):
    groups = {}
    for row in rows:
        groups.setdefault((row["benchmark"], row["element"], row["quantity"]), []).append(row)
    summary = []
    for (bench, kind, quantity), series in groups.items():
        series.sort(key=lambda r: r["level"])
        benchmark = BENCHMARKS[bench]
        family = benchmark.quantities[quantity]
        expected = (
            EXPECTED_RATE[(family, kind in meshing.QUADRATIC)] if benchmark.rate_criterion else None
        )
        rate = observed_rate(series, NOISE_FLOOR[family])
        finest = series[-1]["error_ccx_rs"]
        limit = benchmark.finest_limit
        accurate = limit is None or abs(finest) <= limit
        if rate is not None:
            rate_label = f"{rate:.2f}"
        else:
            rate_label = "exact" if abs(finest) <= NOISE_FLOOR[family] else "-"
        exception = EXCEPTIONS.get((bench, kind, quantity), "")
        summary.append(
            {
                "benchmark": bench,
                "element": kind,
                "quantity": quantity,
                "levels": " ".join(str(r["level"]) for r in series),
                "finest_dof": series[-1]["dof"],
                "expected_rate": "" if expected is None else expected,
                "observed_rate": rate_label,
                "rate_ok": rate is None or expected is None or rate >= expected - RATE_SLACK,
                "finest_error": finest,
                "finest_limit": "" if limit is None else limit,
                "finest_ok": accurate,
                "max_ccx_rs_vs_ccx_error_diff": max(
                    abs(r["error_ccx_rs"] - r["error_ccx"]) for r in series
                ),
                "max_gate_ratio": max(float(r["gate_ratio"]) for r in series),
                "outputs_agree": all(r["outputs_agree"] for r in series),
                "exception": exception,
            }
        )
    return summary


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--benchmarks", default=",".join(BENCHMARKS))
    parser.add_argument("--kinds", default=",".join(ALL_TYPES))
    parser.add_argument(
        "--max-level", type=int, default=None, help="skip finer levels (quick runs)"
    )
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--ccx", default=os.environ.get("CCX", str(DEFAULT_CCX)))
    parser.add_argument("--ccx-rs", default=str(CCX_RS))
    parser.add_argument("--out", default=str(REPO / "bench/results"))
    parser.add_argument("--work", default=None, help="scratch directory (default: a temp dir)")
    args = parser.parse_args()

    tasks = []
    for name in args.benchmarks.split(","):
        benchmark = BENCHMARKS[name]
        for kind in args.kinds.split(","):
            if kind not in benchmark.element_types:
                continue
            for level in benchmark.levels(kind):
                if args.max_level is None or level <= args.max_level:
                    tasks.append((benchmark, kind, level))
    work = Path(args.work or tempfile.mkdtemp(prefix="ccx-accuracy-"))

    def job(task):
        benchmark, kind, level = task
        rows = evaluate(benchmark, benchmark.case(kind, level), args.ccx_rs, args.ccx, work)
        print(
            f"  {benchmark.name} {kind} n={level}: "
            + ", ".join(f"{r['quantity']} {r['error_ccx_rs']:+.3e}" for r in rows),
            flush=True,
        )
        return rows

    # Largest first so the long runs do not end up last.
    tasks.sort(key=lambda t: -t[2] * (8 if t[1] in meshing.QUADRATIC else 1))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = [row for rows in pool.map(job, tasks) for row in rows]
    rows.sort(
        key=lambda r: (
            r["benchmark"],
            ALL_TYPES.index(r["element"]),
            r["quantity"],
            r["level"],
        )
    )
    summary = summarize(rows)
    out = Path(args.out)
    write_csv(out / "accuracy.csv", rows)
    write_csv(out / "accuracy_summary.csv", summary)

    failed = False
    print(
        f"\n{'benchmark':12} {'element':7} {'quantity':17} {'rate':>6} {'exp':>4} {'finest err':>11}  agree  verdict"
    )
    for s in summary:
        criteria = s["rate_ok"] and s["finest_ok"]
        ok = s["outputs_agree"] and (criteria or bool(s["exception"]))
        failed |= not ok
        verdict = "ok" if criteria and s["outputs_agree"] else "waived" if ok else "FAIL"
        if ok and s["expected_rate"] == "" and s["finest_limit"] == "":
            verdict = "reported"  # no criterion: the ratio to the reference is the result
        print(
            f"{s['benchmark']:12} {s['element']:7} {s['quantity']:17} {s['observed_rate']:>6} "
            f"{s['expected_rate']!s:>4} {s['finest_error']:+11.3e}  {str(s['outputs_agree']):5}  {verdict}"
        )
    print(f"\nwrote {out / 'accuracy.csv'} and {out / 'accuracy_summary.csv'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
