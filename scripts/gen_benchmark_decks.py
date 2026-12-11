"""Generate the coarse analytical-benchmark decks used by `cargo test` (#16):
tests/decks/<benchmark>_<type>_n<level>.inp (#16, #17 Lame, #18 NAFEMS, #156 distorted meshes and locking), from bench/benchmarks.py.

Usage: python3 scripts/gen_benchmark_decks.py tests/decks   (then scripts/regenerate_references.py)
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bench"))
import mesh as meshing
from benchmarks import BENCHMARKS, rigid_rotation

DECKS = [
    ("cantilever", "C3D8", 2),
    ("cantilever", "C3D8", 4),
    ("cantilever", "C3D20R", 2),
    ("cantilever", "C3D10", 1),
    ("cantilever_circle", "C3D20R", 1),
    ("cantilever_sections", "C3D8", 4),
    ("cantilever_sections", "C3D20R", 2),
    ("concentric_cylinders", "C3D20", 4),
    ("concentric_cylinders_outer_slave", "C3D20", 4),
    ("cooks_membrane", "C3D20", 4),
    ("cooks_membrane_plane_stress", "CPS8R", 4),
    ("coupled_cantilever", "C3D20R", 2),
    ("coupled_cantilever", "C3D8", 4),
    ("coupling_end_moment", "C3D20R", 2),
    ("coupling_end_moment", "C3D8", 4),
    ("creep_cylinder", "C3D20R", 4),
    ("creep_relaxation", "C3D8", 1),
    ("cyclic_bar_combined", "C3D8R", 1),
    ("cyclic_bar_kinematic", "C3D8", 1),
    ("distributing_end_moment", "C3D20R", 2),
    ("distributing_end_moment", "C3D8", 4),
    ("elastica_cantilever", "C3D20R", 2),
    ("gravity_bar", "C3D20", 1),
    ("gravity_bar", "C3D15", 1),
    ("hertz", "C3D20", 4),
    ("hyperelastic_neo_hooke", "C3D8", 1),
    ("hyperelastic_ogden", "C3D20", 1),
    ("hyperfoam", "C3D10", 1),
    ("inflated_cylinder", "C3D20", 4),
    ("kirsch", "C3D20", 4),
    ("lame", "C3D20", 4),
    ("lame", "C3D8", 4),
    ("lame", "C3D8", 8),
    ("lame_axisymmetric", "CAX4", 8),
    ("lame_axisymmetric", "CAX8R", 4),
    ("lame_sphere", "C3D20", 2),
    ("limited_bar", "C3D8", 2),
    ("limited_bar", "C3D6", 1),
    ("linked_bar", "C3D8", 2),
    ("linked_bar", "C3D10", 1),
    ("mean_rotation_bending", "C3D20R", 2),
    ("mean_rotation_bending", "C3D8", 4),
    ("mean_rotation_roll", "C3D20R", 2),
    ("mean_rotation_roll", "C3D10", 1),
    ("mh_curved_beam", "C3D20R", 1),
    ("mh_cylinder_nu4999", "C3D8", 1),
    ("mh_cylinder_nu4999", "C3D20R", 1),
    ("mh_straight_beam_rectangular", "C3D8I", 1),
    ("mh_straight_beam_trapezoidal", "C3D20", 1),
    ("mh_twisted_beam", "C3D20", 1),
    ("mohr_coulomb_compression", "C3D8", 1),
    ("nafems_le1", "C3D20", 4),
    ("nafems_le1", "C3D8", 4),
    ("nafems_le10", "C3D20", 2),
    ("nafems_le10", "C3D10", 1),
    ("nafems_le1_plane_stress", "CPS4", 4),
    ("nafems_le1_plane_stress", "CPS8", 4),
    ("nafems_r0031_1", "C3D20", 1),
    ("pinched_cylinder", "S4R", 8),
    ("pinched_cylinder", "S6", 4),
    ("plastic_sphere", "C3D20R", 4),
    ("rigid_end_moment", "C3D20R", 2),
    ("rigid_end_moment", "C3D8", 4),
    ("rigid_end_roll", "C3D20R", 2),
    ("rigid_end_roll", "C3D10", 1),
    ("rotating_bar", "C3D20", 2),
    ("rotating_disk", "C3D20", 4),
    ("rotating_disk", "C3D8", 4),
    ("rotating_disk", "C3D8", 8),
    ("rotating_disk", "C3D10", 2),
    ("scordelis_lo_roof", "S4", 8),
    ("scordelis_lo_roof", "S8R", 4),
    ("tied_cylinders", "C3D20", 4),
    ("tied_cylinders", "C3D8", 4),
    ("torsion", "C3D20", 4),
]

if __name__ == "__main__":
    out = Path(sys.argv[1])
    cases = [rigid_rotation(kind) for kind in meshing.ELEMENT_TYPES]
    for name, kind, level in DECKS:
        cases.append(BENCHMARKS[name].case(kind, level))
    for case in cases:
        (out / f"{case.name}.inp").write_text(case.deck)
        print(f"  {case.name}.inp ({case.dof} DOF)")
