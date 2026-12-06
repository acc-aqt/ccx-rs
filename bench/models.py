"""Benchmark media harness: a model picture, a deformation GIF and a refinement GIF per benchmark.

Each benchmark in MEDIA gets model_<benchmark>.png (PyVista, off-screen), deform_<benchmark>.gif
and refine_<benchmark>.gif (cgx 2.24 frames assembled by ImageMagick) in the report's plots
folder. Every benchmark of the registry is either in MEDIA or in SKIPPED with a reason.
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
from benchmarks import BENCHMARKS
from cgx import assemble_gif, fixed_range, run_batch

CGX_GUIDE = "https://github.com/acc-aqt/calculix-models/blob/main/docs/cgx-macos/README.md"
ISOMETRIC = ("rot y", "rot r 30", "rot u 25", "frame")
TOP = ("rot z", "frame")
CCX_RS = accuracy.REPO / "target/release/ccx-rs"
DEFORM_FRAMES = 24
DEFORM_PEAK = 0.1  # largest displacement at the peak frame, as a fraction of the model size
EDGE_LIMIT = 20000  # refinement frames draw element edges up to this many elements
REFINE_SECONDS = 1.0  # per refinement frame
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
    "lame": Media(8, "xy", TOP),
    "rotating_bar": Media(4, "isometric", ISOMETRIC),
    "rotating_disk": Media(8, "xy", TOP),
    "nafems_le1": Media(4, "xy", TOP),
    "nafems_le10": Media(4, "isometric", ISOMETRIC),
}

SKIPPED = {
    "cantilever_sections": "same model as cantilever (one extra print request)",
}


def media_files(benchmark):
    """{file name: caption} of a benchmark's media, in the order the report shows them."""
    return {
        f"model_{benchmark}.png": f"model of {benchmark}",
        f"deform_{benchmark}.gif": f"deformation of {benchmark}",
        f"refine_{benchmark}.gif": f"mesh refinement of {benchmark}",
    }


def missing_tools(cgx):
    """What the media need but cannot find: cgx, a display for its window, ImageMagick.
    DISPLAY defaults to :0 (XQuartz)."""
    os.environ.setdefault("DISPLAY", ":0")
    missing = []
    if not (os.path.isfile(cgx) and os.access(cgx, os.X_OK)):
        missing.append(f"cgx ({cgx}; set --cgx)")
    if not os.environ["DISPLAY"]:
        missing.append("a display (DISPLAY is empty; start XQuartz: open -a XQuartz)")
    if not shutil.which("magick"):
        missing.append("ImageMagick (magick)")
    return missing


def render_all(plots, accuracy_rows, cgx):
    """Writes every benchmark's media into plots."""
    for benchmark in MEDIA:
        render_model_picture(benchmark, plots)
        render_deformation_gif(benchmark, plots, cgx)
        render_refinement_gif(benchmark, plots, accuracy_rows, cgx)


def render_model_picture(benchmark, plots):
    """model_<benchmark>.png: PyVista mesh with BC markers and load arrows. Returns the caption
    (element type, level, nodes, elements, DOF, body loads)."""
    import model_picture
    from benchmarks import BENCHMARKS

    media = MEDIA[benchmark]
    case = BENCHMARKS[benchmark].case("C3D8", media.level)
    return model_picture.render_case(
        case, media.view, os.path.join(plots, f"model_{benchmark}.png")
    )


def render_deformation_gif(benchmark, plots, cgx):
    """deform_<benchmark>.gif: cgx frames of the growing deformed shape, von Mises."""
    media = MEDIA[benchmark]
    case = BENCHMARKS[benchmark].case("C3D8", media.level)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        _, frd = accuracy.run_solver(CCX_RS, case, work)
        factors = deformation_factors(_max_displacement(frd), _model_size(case.deck))
        script = deformation_script(media.cgx_camera, factors, _round_up(_max_von_mises(frd)))
        run_batch(cgx, script, work)
        plots.mkdir(parents=True, exist_ok=True)
        assemble_gif(sorted(work.glob("frame_*.png")), plots / f"deform_{benchmark}.gif")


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


def _model_size(deck):
    """Largest bounding-box extent of the deck's *NODE coordinates."""
    coordinates, in_nodes = [], False
    for line in deck.splitlines():
        if line.startswith("*"):
            in_nodes = line.split(",")[0].strip().upper() == "*NODE"
        elif in_nodes and line.strip():
            coordinates.append([float(v) for v in line.split(",")[1:4]])
    return max(max(c) - min(c) for c in zip(*coordinates, strict=True))


def _element_count(deck):
    """Number of element lines in the deck's *ELEMENT cards."""
    count, in_elements = 0, False
    for line in deck.splitlines():
        if line.startswith("*"):
            in_elements = line.split(",")[0].strip().upper() == "*ELEMENT"
        elif in_elements and line.strip():
            count += 1
    return count


def _rows(frd, field):
    return next(b.rows for b in frd if b.title.endswith(f" {field}"))


def _max_displacement(frd):
    return max(math.hypot(*row[:3]) for row in _rows(frd, "DISP"))


def _max_von_mises(frd):
    return max(
        math.sqrt(
            0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (xy**2 + yz**2 + zx**2)
        )
        for xx, yy, zz, xy, yz, zx in _rows(frd, "STRESS")
    )


def _round_up(value):
    """value rounded up to two significant digits, for readable colour-bar labels."""
    step = 10 ** (math.floor(math.log10(value)) - 1)
    return math.ceil(value / step) * step


def render_refinement_gif(benchmark, plots, accuracy_rows, cgx):
    """refine_<benchmark>.gif: one labelled cgx frame per level of the C3D8 series, about
    REFINE_SECONDS each."""
    labels = refinement_labels(benchmark, accuracy_rows)
    camera = MEDIA[benchmark].cgx_camera
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        solved = {}
        for level in labels:
            case = BENCHMARKS[benchmark].case("C3D8", level)
            _, frd = accuracy.run_solver(CCX_RS, case, work / f"level_{level}")
            solved[level] = SolvedLevel(_element_count(case.deck), _max_von_mises(frd))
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
