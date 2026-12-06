"""Benchmark media harness: a model picture, a deformation GIF and a refinement GIF per benchmark.

Each benchmark in MEDIA gets model_<benchmark>.png (PyVista, off-screen), deform_<benchmark>.gif
and refine_<benchmark>.gif (cgx 2.24 frames assembled by ImageMagick) in the report's plots
folder. Every benchmark of the registry is either in MEDIA or in SKIPPED with a reason.
Run through `python3 bench/report.py --rerun accuracy,models` (see the report script header).
"""

from dataclasses import dataclass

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
