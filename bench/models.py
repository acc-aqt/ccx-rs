"""Benchmark media harness: a model picture, a deformation GIF and a refinement GIF per benchmark.

Each benchmark in MEDIA gets model_<benchmark>.png (PyVista, off-screen), deform_<benchmark>.gif
and refine_<benchmark>.gif (cgx 2.24 frames assembled by ImageMagick) in the report's plots
folder. Every benchmark of the registry is either in MEDIA or in SKIPPED with a reason.
Run through `python3 bench/report.py --rerun accuracy,models` (see the report script header).
"""

import os
import shutil
from dataclasses import dataclass

CGX_GUIDE = "https://github.com/acc-aqt/calculix-models/blob/main/docs/cgx-macos/README.md"
ISOMETRIC = ("rot y", "rot r 30", "rot u 25", "frame")
TOP = ("rot z", "frame")


@dataclass(frozen=True)
class Media:
    level: int  # the C3D8 level of the model picture and deformation GIF (second-coarsest)
    view: str  # PyVista view direction: "isometric" or "xy" (looking along z)
    cgx_camera: tuple  # cgx camera lines (rot / frame / zoom)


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
    raise NotImplementedError("deformation GIF: issue #103")


def render_refinement_gif(benchmark, plots, accuracy_rows, cgx):
    """refine_<benchmark>.gif: one labelled cgx frame per level of the C3D8 series."""
    raise NotImplementedError("refinement GIF: issue #104")
