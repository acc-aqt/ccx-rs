"""Benchmark media harness: a model picture, a deformation GIF and a refinement GIF per benchmark.

Each benchmark in MEDIA gets model_<benchmark>.png (PyVista, off-screen), deform_<benchmark>.gif
and refine_<benchmark>.gif (cgx 2.24 frames assembled by ImageMagick) in the report's plots
folder. Every benchmark of the registry is either in MEDIA or in SKIPPED with a reason.
cantilever_circle, which runs no C3D8, gets deform_cantilever_circle.gif from its own steps.
Run through `python3 bench/report.py --rerun accuracy,models` (see the report script header).
"""

import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import accuracy
import model_picture
from benchmarks import BENCHMARKS
from ccx_binary import CCX_RS
from cgx import assemble_gif, display_problem, fixed_range, run_batch
from outputs import frd_field

CGX_GUIDE = "https://github.com/acc-aqt/calculix-models/blob/main/docs/cgx-macos/README.md"
ISOMETRIC = ("rot y", "rot r 30", "rot u 25", "frame")
TOP = ("rot z", "frame")
DEFORM_FRAMES = 24
DEFORM_PEAK = 0.1  # largest displacement at the peak frame, as a fraction of the model size
EDGE_LIMIT = 20000  # refinement frames draw element edges up to this many elements
REFINE_SECONDS = 1.0  # per refinement frame
GIF_LIMIT = 1_000_000  # bytes; larger GIFs bloat the repository
LABEL_FONT = "/System/Library/Fonts/Geneva.ttf"  # ImageMagick finds no font by name on macOS


@dataclass(frozen=True)
class Media:
    level: int  # the C3D8 level of the model picture and deformation GIF (second-coarsest)
    view: str  # PyVista view direction: "isometric" or "xy" (looking along z)
    cgx_camera: tuple  # cgx camera lines (rot / frame / zoom)


@dataclass(frozen=True)
class SolvedLevel:
    elements: int
    mises_max: float  # largest nodal von Mises stress of the level's ccx-rs solution


MEDIA = {
    "cantilever": Media(4, "isometric", ISOMETRIC),
    "gravity_bar": Media(4, "isometric", ISOMETRIC),
    "kirsch": Media(8, "xy", TOP),
    "lame": Media(8, "xy", TOP),
    "lame_sphere": Media(8, "isometric", ISOMETRIC),
    "rotating_bar": Media(4, "isometric", ISOMETRIC),
    "rotating_disk": Media(8, "xy", TOP),
    "nafems_le1": Media(4, "xy", TOP),
    "nafems_le10": Media(4, "isometric", ISOMETRIC),
    "torsion": Media(8, "isometric", ISOMETRIC),
    "nafems_r0031_1": Media(4, "isometric", ISOMETRIC),
    "plastic_sphere": Media(8, "isometric", ISOMETRIC),
    "creep_cylinder": Media(8, "xy", TOP),
}


@dataclass(frozen=True)
class Picture:
    level: int  # the C3D8 level of the model picture
    view: str  # as in Media, or "side" for a slender beam
    size: tuple = model_picture.PICTURE_SIZE  # px


# Reported series get the model picture only: a deformation scaled to the model size would not
# show how stiff the mesh is, and all but Cook's membrane have one mesh.
PICTURES = {
    "cooks_membrane": Picture(4, "xy"),
    "mh_curved_beam": Picture(1, "isometric"),
    "mh_twisted_beam": Picture(1, "isometric"),
    "mh_cylinder_nu49": Picture(1, "xy"),
    **{
        f"mh_straight_beam_{shape}": Picture(1, "side", (1200, 500))
        for shape in ("rectangular", "trapezoidal", "parallelogram")
    },
}

SKIPPED = {
    "cantilever_beam": "beam elements: the media show solid ones",
    "cantilever_circle": "NLGEOM on quadratic elements: render_roll_up_gif shows its steps instead",
    "cantilever_sections": "same model as cantilever (one extra print request)",
    "coupled_cantilever": "same model as cantilever (loaded through a reference node)",
    "concentric_cylinders": "same shape as lame, in two bodies",
    "coupling_end_moment": "same shape as cantilever, with one node outside the mesh",
    "distributing_end_moment": "same shape as cantilever, with one node outside the mesh",
    "concentric_cylinders_outer_slave": "same shape as lame, in two bodies",
    "tied_cylinders": "same shape as lame, in two bodies",
    "creep_relaxation": "one cube in a homogeneous state",
    "cyclic_bar_combined": "one cube in a homogeneous state",
    "cyclic_bar_kinematic": "one cube in a homogeneous state",
    "elastica_cantilever": "NLGEOM: the deformation GIF scales a linear displacement field",
    "hertz": "the contact zone is a tenth of the side of the model: the media would not show it",
    "hyperelastic_neo_hooke": "three cubes in homogeneous states",
    "hyperelastic_ogden": "three cubes in homogeneous states",
    "hyperfoam": "three cubes in homogeneous states",
    "inflated_cylinder": "NLGEOM: the deformation GIF scales a linear displacement field",
    "limited_bar": "NLGEOM: the deformation GIF scales a linear displacement field",
    "linked_bar": "NLGEOM: the deformation GIF scales a linear displacement field",
    "mean_rotation_bending": "same shape as cantilever, with three nodes outside the mesh",
    "mean_rotation_roll": "NLGEOM: the deformation GIF scales a linear displacement field",
    "rigid_end_moment": "same shape as cantilever, with two nodes outside the mesh",
    "rigid_end_roll": "NLGEOM: the deformation GIF scales a linear displacement field",
    "lame_axisymmetric": "the section of the wall of lame",
    "cooks_membrane_plane_stress": "same model as cooks_membrane (with plane elements)",
    "nafems_le1_plane_stress": "same model as nafems_le1 (with plane elements)",
    "mh_cylinder_nu499": "same model as mh_cylinder_nu49 (another Poisson ratio)",
    "mh_cylinder_nu4999": "same model as mh_cylinder_nu49 (another Poisson ratio)",
    "mohr_coulomb_compression": "one cube in a homogeneous state",
    "pinched_cylinder": "shell elements: the media show solid ones",
    "scordelis_lo_roof": "shell elements: the media show solid ones",
}


def media_files(benchmark):
    """{file name: caption} of a benchmark's media, in the order the report shows them."""
    files = {f"model_{benchmark}.png": f"model of {benchmark}"}
    if benchmark in MEDIA or benchmark == ROLL_UP:
        files[f"deform_{benchmark}.gif"] = f"deformation of {benchmark}"
    if benchmark in MEDIA:
        files[f"refine_{benchmark}.gif"] = f"mesh refinement of {benchmark}"
    return files


def size_lines(plots, benchmarks=MEDIA):
    """One line per existing media file in plots with its size, warning when a GIF exceeds
    GIF_LIMIT."""
    lines = []
    for benchmark in benchmarks:
        for name in media_files(benchmark):
            if not (path := plots / name).exists():
                continue
            size = path.stat().st_size
            warning = (
                "  warning: GIF over 1 MB" if name.endswith(".gif") and size > GIF_LIMIT else ""
            )
            lines.append(f"{name}  {round(size / 1000)} kB{warning}")
    return lines


def missing_tools(cgx):
    """What the media need but cannot find: cgx, a display for its window, ImageMagick."""
    missing = []
    if not (os.path.isfile(cgx) and os.access(cgx, os.X_OK)):
        missing.append(f"cgx ({cgx}; set --cgx)")
    if problem := display_problem():
        missing.append(f"a display ({problem}; start XQuartz: open -a XQuartz)")
    if not shutil.which("magick"):
        missing.append("ImageMagick (magick)")
    return missing


def render_all(plots, accuracy_rows, cgx):
    """Writes every benchmark's media into plots. Every benchmark's refinement labels are
    checked first, so missing accuracy rows stop the run before anything is rendered."""
    labels = {benchmark: refinement_labels(benchmark, accuracy_rows) for benchmark in MEDIA}
    for benchmark in MEDIA:
        render_model_picture(benchmark, plots)
        render_deformation_gif(benchmark, plots, cgx)
        render_refinement_gif(benchmark, plots, labels[benchmark], cgx)
    render_roll_up_gif(plots, cgx)
    render_pictures(plots)


def render_pictures(plots):
    """The model pictures of the benchmarks in PICTURES (PyVista alone: no cgx, no display)."""
    for benchmark in PICTURES:
        render_model_picture(benchmark, plots)


def media_case(benchmark):
    """The C3D8 case of the model picture and deformation GIF (the benchmark's MEDIA or
    PICTURES level)."""
    return BENCHMARKS[benchmark].case("C3D8", (MEDIA | PICTURES)[benchmark].level)


def render_model_picture(benchmark, plots):
    """model_<benchmark>.png: PyVista mesh with BC markers and load arrows."""
    plan = model_picture.render_plan(media_case(benchmark).deck)
    plots.mkdir(parents=True, exist_ok=True)
    path = plots / f"model_{benchmark}.png"
    if benchmark in PICTURES:
        model_picture.render(plan, PICTURES[benchmark].view, path, PICTURES[benchmark].size)
    else:
        model_picture.render(plan, MEDIA[benchmark].view, path)


def render_deformation_gif(benchmark, plots, cgx):
    """deform_<benchmark>.gif: cgx frames of the growing deformed shape, von Mises."""
    media = MEDIA[benchmark]
    case = media_case(benchmark)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        _, frd, _ = accuracy.run_solver(CCX_RS, case, work)
        size = model_picture.model_size(model_picture.parse_deck(case.deck).nodes)
        factors = deformation_factors(_max_displacement(frd), size)
        script = deformation_script(media.cgx_camera, factors, _round_up(_max_von_mises(frd)))
        run_batch(cgx, script, work)
        label = deformation_label(_max_displacement(frd), size)
        frames = []
        for png in sorted(work.glob("frame_*.png")):
            frames.append(work / f"labelled_{png.name}")
            _label_frame(png, label, frames[-1])
        plots.mkdir(parents=True, exist_ok=True)
        assemble_gif(frames, plots / f"deform_{benchmark}.gif")


def deformation_label(max_displacement, model_size):
    """Frame label stating the peak displacement factor of deformation_factors."""
    peak = float(f"{DEFORM_PEAK * model_size / max_displacement:.3g}")
    factor = f"{peak:,.0f}" if peak >= 100 else f"{peak:g}"
    return f"deformation × {factor} (largest displacement {DEFORM_PEAK:.0%} of model size)"


def deformation_factors(max_displacement, model_size, frames=DEFORM_FRAMES):
    """Displacement scale factors of one loop: 0 -> peak -> back towards 0, the peak scaling the largest
    displacement to DEFORM_PEAK of the model size."""
    peak = DEFORM_PEAK * model_size / max_displacement
    return [peak * math.sin(math.pi * i / frames) if i else 0.0 for i in range(frames)]


def deformation_script(camera, factors, mises_max):
    """cgx batch script writing frame_<i>.png per displacement factor of the deformed shape,
    coloured by von Mises (dataset 2 entity 7 of a ccx-rs job.frd) on a fixed range.
    `anim tune` sets the factor absolutely; `scal d` multiplies the current one and treats 0
    as a reset to 1."""
    lines = ["read job.frd", "view elem", *camera, "ds 2 e 7", *fixed_range(mises_max)]
    lines.append("view disp")
    for i, factor in enumerate(factors):
        lines += [f"anim tune {factor:.6g}", f"hcpy png frame_{i:02d}"]
    return "\n".join(lines + ["quit"]) + "\n"


ROLL_UP = "cantilever_circle"
ROLL_UP_SECONDS = 4.0
# The arc rises to three quarters of the beam's length above it: seen from the top and
# shrunk, the whole roll-up stays in the window.
ROLL_UP_CAMERA = (*TOP, "zoom 0.65")


def render_roll_up_gif(plots, cgx):
    """deform_cantilever_circle.gif: the coarsest C3D20R mesh at the end of every step, at true
    scale and coloured by von Mises: the cantilever rolls up into a circle, pausing where a
    step holds it."""
    benchmark = BENCHMARKS[ROLL_UP]
    case = benchmark.case("C3D20R", 1)
    case.deck = with_file_output(case.deck)
    turns = roll_up_turns(case.deck, benchmark.STEPS)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        _, frd, _ = accuracy.run_solver(CCX_RS, case, work)
        mises_max = _round_up(_max_von_mises(frd, step=len(turns)))
        stresses = [n for n, block in enumerate(frd, 1) if block.title.endswith(" STRESS")]
        run_batch(cgx, roll_up_script(ROLL_UP_CAMERA, stresses, mises_max), work)
        frames = []
        for png, turn in zip(sorted(work.glob("frame_*.png")), [0.0, *turns], strict=True):
            frames.append(work / f"labelled_{png.name}")
            _label_frame(png, f"end face turned by {360 * turn:.0f}° (true scale)", frames[-1])
        plots.mkdir(parents=True, exist_ok=True)
        assemble_gif(frames, plots / f"deform_{ROLL_UP}.gif", seconds=ROLL_UP_SECONDS)


def with_file_output(deck):
    """The deck with U and S written to the .frd at the end of every step."""
    request = "*NODE FILE,FREQUENCY=1000\nU\n*EL FILE,FREQUENCY=1000\nS\n*END STEP"
    return deck.replace("*END STEP", request)


def roll_up_turns(deck, rotating_steps):
    """The part of the full circle reached at the end of every step of a cantilever_circle
    deck: a step that repeats the *BOUNDARY card of the one before holds the end face."""
    turns, turned, last = [], 0, None
    for step in deck.split("*STEP")[1:]:
        boundary = step.split("*BOUNDARY\n")[1].split("*")[0]
        turned += boundary != last
        last = boundary
        turns.append(turned / rotating_steps)
    return turns


def roll_up_script(camera, stress_datasets, mises_max):
    """cgx batch script writing frame_00.png of the undeformed mesh and frame_<i>.png of the
    deformed mesh at the end of step i at true scale, coloured by von Mises on a fixed range.
    stress_datasets are the numbers of the STRESS datasets of job.frd, one per step; cgx
    deforms the mesh by the displacements of the same step."""
    lines = ["read job.frd", "view elem", *camera, f"ds {stress_datasets[0]} e 7"]
    lines += [*fixed_range(mises_max), "view disp", "anim tune 0", "hcpy png frame_00"]
    lines.append("anim tune 1")
    for step, dataset in enumerate(stress_datasets, 1):
        lines += [f"ds {dataset} e 7", f"hcpy png frame_{step:02d}"]
    return "\n".join(lines + ["quit"]) + "\n"


def _max_displacement(frd):
    return max(math.hypot(*row[:3]) for row in frd_field(frd, "DISP").values())


def _max_von_mises(frd, step=1):
    return max(
        math.sqrt(
            0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (xy**2 + yz**2 + zx**2)
        )
        for xx, yy, zz, xy, yz, zx in frd_field(frd, "STRESS", step).values()
    )


def _round_up(value):
    """value rounded up to two significant digits, for readable colour-bar labels."""
    step = 10 ** (math.floor(math.log10(value)) - 1)
    return math.ceil(value / step) * step


def render_refinement_gif(benchmark, plots, labels, cgx):
    """refine_<benchmark>.gif: one cgx frame per level of the C3D8 series, labelled with
    labels[level] (refinement_labels), about REFINE_SECONDS each."""
    camera = MEDIA[benchmark].cgx_camera
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        solved = {}
        for level in labels:
            case = BENCHMARKS[benchmark].case("C3D8", level)
            _, frd, _ = accuracy.run_solver(CCX_RS, case, work / f"level_{level}")
            elements = len(model_picture.parse_deck(case.deck).elements)
            solved[level] = SolvedLevel(elements, _max_von_mises(frd))
        frames = []
        for i, (level, script) in enumerate(refinement_scripts(camera, solved).items()):
            run_batch(cgx, script, work / f"level_{level}", timeout=900)
            frames.append(work / f"frame_{i:02d}.png")
            _label_frame(work / f"level_{level}" / "frame.png", labels[level], frames[-1])
        plots.mkdir(parents=True, exist_ok=True)
        gif = plots / f"refine_{benchmark}.gif"
        assemble_gif(frames, gif, seconds=REFINE_SECONDS * len(frames))


def _label_frame(png, label, out):
    """Writes png with label in a white strip added below the cgx window."""
    subprocess.run(
        ["magick", str(png), "-background", "white", "-gravity", "south", "-splice", "0x40"]
        + ["-font", LABEL_FONT, "-pointsize", "22", "-fill", "black"]
        + ["-annotate", "+0+6", label, str(out)],
        check=True,
        capture_output=True,
    )


def refinement_labels(benchmark, accuracy_rows):
    """{level: frame label} of the benchmark's C3D8 series from the accuracy.csv rows (ccx-rs
    error). A benchmark with several quantities is labelled with the first one of its
    `quantities` dict. Raises ValueError when a level of the series has no row."""
    quantity = next(iter(BENCHMARKS[benchmark].quantities))
    rows = {
        int(row["level"]): row
        for row in accuracy_rows
        if (row["benchmark"], row["element"], row["quantity"]) == (benchmark, "C3D8", quantity)
    }
    levels = sorted(BENCHMARKS[benchmark].levels("C3D8"))
    if missing := [level for level in levels if level not in rows]:
        raise ValueError(
            f"refine_{benchmark}.gif: no C3D8 {quantity} accuracy rows for {benchmark} "
            f"levels {missing}; run report.py with --rerun accuracy first"
        )
    return {
        level: f"level {level} · {rows[level]['dof']} DOF · {quantity} error "
        f"{100 * float(rows[level]['error_ccx_rs']):+.3g}%"
        for level in levels
    }


def refinement_scripts(camera, solved):
    """{level: cgx batch script} writing frame.png of the undeformed level coloured by von Mises,
    the range fixed from the finest level so the colours compare across frames. Element
    edges are drawn up to EDGE_LIMIT elements; above that they hide the colours."""
    mises_max = _round_up(solved[max(solved)].mises_max)
    scripts = {}
    for level, result in solved.items():
        edges = ["view elem"] if result.elements <= EDGE_LIMIT else []
        lines = ["read job.frd", *edges, *camera, "ds 2 e 7", *fixed_range(mises_max)]
        scripts[level] = "\n".join(lines + ["hcpy png frame", "quit"]) + "\n"
    return scripts
