"""The rolled-up benchmark (bench/benchmarks.py): the elastica, the cards, the extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

ROLL = BENCHMARKS["rigid_end_roll"]


def test_exact_values_are_those_of_a_quarter_circle():
    # An arc of length L = 10 turned by pi/2 has the radius 20 / pi and ends at (R, R).
    exact = ROLL.exact()
    radius = 20 / math.pi
    assert exact["end_deflection"] == pytest.approx(radius, rel=1e-12)
    assert exact["end_shortening"] == pytest.approx(radius - 10, rel=1e-12)
    # E I / R with I = 0.5^4 / 12.
    assert exact["end_moment"] == pytest.approx(210000 * 0.0625 / 12 / radius, rel=1e-12)


def test_the_rigid_end_face_is_turned_through_its_rotation_node_under_nlgeom():
    deck = ROLL.case("C3D20", 1).deck.splitlines()
    # 41 x 3 x 3 nodes less the 20 x 5 mid-face and centre nodes, then the two handles.
    reference, rotation = 249, 250
    assert f"*RIGID BODY,NSET=END,REF NODE={reference},ROT NODE={rotation}" in deck
    assert f"{reference},10,0,0" in deck
    step = deck.index("*STEP,NLGEOM,INC=100")
    assert deck.index(f"*RIGID BODY,NSET=END,REF NODE={reference},ROT NODE={rotation}") < step
    assert deck[step + 1 : step + 5] == [
        "*STATIC",
        "0.1,1.",
        "*BOUNDARY",
        f"{rotation},3,3,{math.pi / 2:.12g}",
    ]


def test_the_root_is_clamped_and_the_rotation_is_about_z_only():
    deck = ROLL.case("C3D20", 1).deck.splitlines()
    boundary = deck.index("*BOUNDARY")
    assert deck[boundary + 1 : boundary + 3] == ["ROOT,1,3", "250,1,2"]
    assert deck[boundary + 3].startswith("*")


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_only_quadratic_elements_have_a_series(kind):
    assert bool(ROLL.levels(kind)) == (kind in meshing.QUADRATIC)


def test_the_quantities_are_read_from_the_two_nodes_of_the_last_increment():
    case = ROLL.case("C3D20", 1)
    assert "*NODE PRINT,NSET=HANDLES,FREQUENCY=100" in case.deck.splitlines()
    moved = Block("displacements (vx,vy,vz) for set HANDLES")
    moved.ids += [(249,), (250,)]
    moved.rows += [[-3.6, 6.3, 0.0], [0.0, 0.0, 1.57]]
    reactions = Block("forces (fx,fy,fz) for set HANDLES")
    reactions.ids += [(249,), (250,)]
    reactions.rows += [[0.0, 0.0, 0.0], [0.0, 0.0, 171.0]]
    values = ROLL.extract(case, [moved, reactions], [])
    assert values["end_shortening"] == pytest.approx(-3.6)
    assert values["end_deflection"] == pytest.approx(6.3)
    assert values["end_moment"] == pytest.approx(171.0)
