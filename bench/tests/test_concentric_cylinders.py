"""The concentric-cylinder contact benchmarks (bench/benchmarks.py): closed form, the two
meshes at the interface, extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

INNER_SLAVE = BENCHMARKS["concentric_cylinders"]
OUTER_SLAVE = BENCHMARKS["concentric_cylinders_outer_slave"]


def test_exact_values_are_those_of_one_lame_cylinder_from_the_bore_to_the_outer_surface():
    # a = 1, b = 1.5, c = 2, p = 2000: A = p a^2 / (c^2 - a^2) = 2000 / 3, B = 4 A.
    # -sr(b) = B / b^2 - A = A (16/9 - 1); st(a) = A + B = 5 A;
    # u_r(c) = 1.3 / 210000 (0.4 A 2 + 4 A / 2) = 1.3 * 2.8 A / 210000.
    for benchmark in (INNER_SLAVE, OUTER_SLAVE):
        exact = benchmark.exact()
        assert exact["contact_pressure"] == pytest.approx(14000 / 27, rel=1e-12)
        assert exact["resultant_contact_pressure"] == exact["contact_pressure"]
        assert exact["bore_hoop_stress"] == pytest.approx(10000 / 3, rel=1e-12)
        assert exact["outer_radial_displacement"] == pytest.approx(0.0115555556, rel=1e-8)


def _surface(deck, name):
    start = deck.index(f"*SURFACE,NAME={name},TYPE=ELEMENT") + 1
    faces = []
    for line in deck[start:]:
        if line.startswith("*"):
            break
        faces.append(int(line.split(",")[0]))
    return faces


@pytest.mark.parametrize(
    ("benchmark", "inner", "outer"),
    [(INNER_SLAVE, "SLAVE", "MASTER"), (OUTER_SLAVE, "MASTER", "SLAVE")],
)
def test_the_meshes_do_not_match_at_the_interface_and_each_cylinder_is_the_slave_once(
    benchmark, inner, outer
):
    deck = benchmark.case("C3D8", 4).deck.splitlines()
    assert "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE" in deck
    assert "*FRICTION" not in deck
    # 4 x 16 elements in the inner cylinder, numbered before the 4 x 20 of the outer one
    inner_faces, outer_faces = _surface(deck, inner), _surface(deck, outer)
    assert len(inner_faces) == 16 and max(inner_faces) <= 64
    assert len(outer_faces) == 20 and min(outer_faces) > 64


def test_the_bore_carries_the_pressure_and_the_interface_starts_without_a_gap():
    deck = INNER_SLAVE.case("C3D8", 4).deck.splitlines()
    start = deck.index("*DLOAD") + 1
    loads = [line.split(",") for line in deck[start : start + 16]]
    assert all(float(load[2]) == 2000.0 for load in loads)
    assert not deck[start + 16].split(",")[0].isdigit()
    nodes = deck[2 : deck.index("*ELEMENT,TYPE=C3D8,ELSET=EALL")]
    radii = [math.hypot(*(float(v) for v in line.split(",")[1:3])) for line in nodes]
    # two layers of 17 nodes of the inner cylinder and of 21 of the outer one
    assert sum(abs(radius - 1.5) < 1e-9 for radius in radii) == 2 * (17 + 21)
    assert min(radii) == pytest.approx(1.0) and max(radii) == pytest.approx(2.0)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(INNER_SLAVE.levels(kind)) >= 3
    assert OUTER_SLAVE.levels(kind) == INNER_SLAVE.levels(kind)


def test_the_quantities_are_read_from_the_contact_output_the_bore_stress_and_the_rim():
    case = INNER_SLAVE.case("C3D8", 4)
    thickness = 0.5 / 4
    pressure, hoop, moved = 500.0, 3000.0, 0.01
    contact = Block(
        "contact stress (slave element+face,press,tang1,tang2) for all contact elements",
        ids=[(1, 4), (1, 4)],
        rows=[[pressure - 20.0, 0.0, 0.0], [pressure + 20.0, 0.0, 0.0]],
    )
    held = 480.0 * 1.5 * thickness
    on_x0 = Block("total force (fx,fy,fz) for set OUTERX0", ids=[()], rows=[[-held, 0.0, 3.0]])
    on_y0 = Block("total force (fx,fy,fz) for set OUTERY0", ids=[()], rows=[[0.0, -held, 3.0]])
    rim = Block("displacements (vx,vy,vz) for set RIM")
    for node, angle in case.probes["rim"].items():
        rim.ids.append((node,))
        rim.rows.append([moved * math.cos(angle), moved * math.sin(angle), 0.0])
    stress = Block("step 1 STRESS")
    for node, angle in case.probes["bore"].items():
        c, s = math.cos(angle), math.sin(angle)
        stress.ids.append((node,))
        stress.rows.append([hoop * s * s, hoop * c * c, 0.0, -hoop * c * s, 0.0, 0.0])
    values = INNER_SLAVE.extract(case, [contact, on_x0, on_y0, rim], [stress])
    assert values["contact_pressure"] == pytest.approx(pressure)
    assert values["resultant_contact_pressure"] == pytest.approx(480.0)
    assert values["bore_hoop_stress"] == pytest.approx(hoop)
    assert values["outer_radial_displacement"] == pytest.approx(moved)
