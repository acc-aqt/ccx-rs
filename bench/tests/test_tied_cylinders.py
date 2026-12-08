"""The tied-cylinder benchmark (bench/benchmarks.py): closed form, the tie card, extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

TIED = BENCHMARKS["tied_cylinders"]


def test_exact_values_are_those_of_one_lame_cylinder_from_the_bore_to_the_outer_surface():
    # a = 1, b = 1.5, c = 2, p = 2000: A = p a^2 / (c^2 - a^2) = 2000 / 3, B = 4 A.
    # st(a) = A + B = 5 A; sr(b) = A - B / b^2 = A (1 - 16/9);
    # u_r(c) = 1.3 / 210000 (0.4 A 2 + 4 A / 2) = 1.3 * 2.8 A / 210000.
    exact = TIED.exact()
    assert exact["bore_hoop_stress"] == pytest.approx(10000 / 3, rel=1e-12)
    assert exact["interface_radial_stress"] == pytest.approx(-14000 / 27, rel=1e-12)
    assert exact["outer_radial_displacement"] == pytest.approx(0.0115555556, rel=1e-8)


def _surface(deck, name):
    start = deck.index(f"*SURFACE,NAME={name},TYPE=ELEMENT") + 1
    faces = []
    for line in deck[start:]:
        if line.startswith("*"):
            break
        faces.append(int(line.split(",")[0]))
    return faces


def test_the_finer_outer_cylinder_is_tied_to_the_inner_one_and_there_is_no_contact():
    deck = TIED.case("C3D8", 4).deck.splitlines()
    tie = deck.index("*TIE,NAME=JOINT,POSITION TOLERANCE=0.00625")
    assert deck[tie + 1] == "SLAVE,MASTER"
    assert not any(line.startswith(("*CONTACT", "*SURFACE INTERACTION")) for line in deck)
    # 4 x 16 elements in the inner cylinder, numbered before the 4 x 20 of the outer one
    master, slave = _surface(deck, "MASTER"), _surface(deck, "SLAVE")
    assert len(master) == 16 and max(master) <= 64
    assert len(slave) == 20 and min(slave) > 64


def test_the_position_tolerance_covers_the_chords_of_the_linear_master_faces():
    # A slave node on r = b lies up to b (1 - cos(pi / 16n)) above the chord of a master face.
    for level in (4, 8, 16):
        deck = TIED.case("C3D8", level).deck.splitlines()
        card = next(line for line in deck if line.startswith("*TIE"))
        tolerance = float(card.split("POSITION TOLERANCE=")[1])
        assert tolerance > 1.5 * (1 - math.cos(math.pi / (16 * level)))
        assert tolerance < 0.5 / level


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(TIED.levels(kind)) >= 3


def test_the_quantities_are_read_from_the_stress_of_the_inner_cylinder_and_the_rim():
    case = TIED.case("C3D8", 4)
    hoop, radial, moved = 3000.0, -500.0, 0.01
    rim = Block("displacements (vx,vy,vz) for set RIM")
    for node, angle in case.probes["rim"].items():
        rim.ids.append((node,))
        rim.rows.append([moved * math.cos(angle), moved * math.sin(angle), 0.0])
    stress = Block("step 1 STRESS")
    for node, angle in case.probes["bore"].items():
        c, s = math.cos(angle), math.sin(angle)
        stress.ids.append((node,))
        stress.rows.append([hoop * s * s, hoop * c * c, 0.0, -hoop * c * s, 0.0, 0.0])
    for node, angle in case.probes["interface"].items():
        c, s = math.cos(angle), math.sin(angle)
        stress.ids.append((node,))
        stress.rows.append([radial * c * c, radial * s * s, 0.0, radial * c * s, 0.0, 0.0])
    # 17 nodes on each of the two z faces of the inner cylinder at r = b, none of the outer one
    assert len(case.probes["interface"]) == 34
    values = TIED.extract(case, [rim], [stress])
    assert values["bore_hoop_stress"] == pytest.approx(hoop)
    assert values["interface_radial_stress"] == pytest.approx(radial)
    assert values["outer_radial_displacement"] == pytest.approx(moved)
