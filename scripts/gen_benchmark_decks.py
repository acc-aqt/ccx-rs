"""Generate the coarse analytical-benchmark decks used by `cargo test` (#16):
tests/decks/<benchmark>_<type>_n<level>.inp (#16, #17 Lame, #18 NAFEMS), from bench/benchmarks.py.

Usage: python3 scripts/gen_benchmark_decks.py tests/decks   (then scripts/regenerate_references.py)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
from benchmarks import BENCHMARKS

DECKS = [
    ("cantilever", "C3D8", 2),
    ("cantilever", "C3D8", 4),
    ("cantilever", "C3D20R", 2),
    ("cantilever", "C3D10", 1),
    ("cantilever_sections", "C3D8", 4),
    ("cantilever_sections", "C3D20R", 2),
    ("concentric_cylinders", "C3D20", 4),
    ("concentric_cylinders_outer_slave", "C3D20", 4),
    ("coupled_cantilever", "C3D20R", 2),
    ("coupled_cantilever", "C3D8", 4),
    ("coupling_end_moment", "C3D20R", 2),
    ("coupling_end_moment", "C3D8", 4),
    ("distributing_end_moment", "C3D20R", 2),
    ("distributing_end_moment", "C3D8", 4),
    ("elastica_cantilever", "C3D20R", 2),
    ("gravity_bar", "C3D20", 1),
    ("gravity_bar", "C3D15", 1),
    ("hertz", "C3D20", 4),
    ("inflated_cylinder", "C3D20", 4),
    ("kirsch", "C3D20", 4),
    ("lame", "C3D20", 4),
    ("lame", "C3D8", 4),
    ("lame", "C3D8", 8),
    ("lame_sphere", "C3D20", 2),
    ("limited_bar", "C3D8", 2),
    ("limited_bar", "C3D6", 1),
    ("linked_bar", "C3D8", 2),
    ("linked_bar", "C3D10", 1),
    ("mean_rotation_bending", "C3D20R", 2),
    ("mean_rotation_bending", "C3D8", 4),
    ("mean_rotation_roll", "C3D20R", 2),
    ("mean_rotation_roll", "C3D10", 1),
    ("nafems_le1", "C3D20", 4),
    ("nafems_le1", "C3D8", 4),
    ("nafems_le10", "C3D20", 2),
    ("nafems_le10", "C3D10", 1),
    ("nafems_r0031_1", "C3D20", 1),
    ("rigid_end_moment", "C3D20R", 2),
    ("rigid_end_moment", "C3D8", 4),
    ("rigid_end_roll", "C3D20R", 2),
    ("rigid_end_roll", "C3D10", 1),
    ("rotating_bar", "C3D20", 2),
    ("rotating_disk", "C3D20", 4),
    ("rotating_disk", "C3D8", 4),
    ("rotating_disk", "C3D8", 8),
    ("rotating_disk", "C3D10", 2),
    ("tied_cylinders", "C3D20", 4),
    ("tied_cylinders", "C3D8", 4),
    ("torsion", "C3D20", 4),
]

if __name__ == "__main__":
    out = Path(sys.argv[1])
    for name, kind, level in DECKS:
        case = BENCHMARKS[name].case(kind, level)
        (out / f"{case.name}.inp").write_text(case.deck)
        print(f"  {case.name}.inp ({case.dof} DOF)")
