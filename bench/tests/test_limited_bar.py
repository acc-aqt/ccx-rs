"""The limited-bar benchmark (bench/benchmarks.py): the closed form, the cards, the extraction."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

BAR = BENCHMARKS["limited_bar"]


def test_the_middle_half_stops_at_its_distance_and_the_quarters_outside_stretch_under_the_pull():
    exact = BAR.exact()
    # The middle half, 2 long, may stretch by 0.1; the two quarters outside are 2 together.
    stretch = 1 + (exact["end_displacement"] - 0.1) / 2
    assert 210000 * (stretch**2 - 1) / 2 * stretch == pytest.approx(30000, rel=1e-12)
    assert 0.1 < stretch - 1 < 0.13
    # Without lateral contraction the Cauchy stress is the force on the section as it was.
    assert exact["limited_stress"] == pytest.approx(210000 * (1.05**2 - 1) / 2 * 1.05, rel=1e-12)
    # The pull would stretch the middle half well beyond its distance.
    assert exact["limited_stress"] < 0.4 * 30000


def test_every_node_of_the_far_section_has_a_dist_mpc_to_the_node_opposite():
    deck = BAR.case("C3D8", 1).deck.splitlines()
    mesh = meshing.block("C3D8", (4, 2, 2), (4.0, 1.0, 1.0), origin=(0.0, -0.5, -0.5))
    far = sorted(mesh.nodes_where(lambda x, y, z: abs(x - 3) < 1e-9))
    cards = [index for index, line in enumerate(deck) if line == "*MPC"]
    assert len(cards) == len(far) == 9
    # 5 x 3 x 3 nodes, then one node per MPC with the distance 2 + 0.1 on it.
    limits = deck.index("*NODE,NSET=LIMITS")
    assert deck[limits + 1 : limits + 10] == [f"{46 + n},2.1,0,0" for n in range(9)]
    for n, (card, node) in enumerate(zip(cards, far, strict=True)):
        _, y, z = mesh.nodes[node]
        near = mesh.node_at((1, y, z))
        assert deck[card + 1] == f"DIST,{node},{node},{node},{near},{near},{near},{46 + n}"
    assert cards[-1] < deck.index("*STEP,INC=100")


def test_the_end_face_is_pulled_in_ten_fixed_increments_of_a_step_without_nlgeom():
    case = BAR.case("C3D8", 1)
    deck = case.deck.splitlines()
    step = deck.index("*STEP,INC=100")
    assert deck[step + 1 : step + 6] == [
        "*STATIC,DIRECT",
        "0.1,1.",
        "*BOUNDARY",
        "LIMITS,1,1,0.",
        "*DLOAD",
    ]
    # The four faces of the end, each with the traction as a pressure of the other sign.
    loads = deck[step + 6 : step + 10]
    assert all(load.endswith(",-30000") for load in loads)
    assert deck[step + 10].startswith("*NODE PRINT")
    # No load acts on a node with an MPC: ccx takes the internal force there as its force.
    assert "*CLOAD" not in deck


def test_the_bar_has_no_lateral_contraction_and_is_held_at_its_root_and_on_its_axis():
    deck = BAR.case("C3D8", 1).deck.splitlines()
    assert deck[deck.index("*ELASTIC") + 1] == "210000,0"
    mesh = meshing.block("C3D8", (4, 2, 2), (4.0, 1.0, 1.0), origin=(0.0, -0.5, -0.5))
    root, beside = mesh.node_at((0, 0, 0)), mesh.node_at((0, 0.5, 0))
    boundary = deck.index("*BOUNDARY")
    assert deck[boundary + 1 : boundary + 5] == ["FIXX,1,1", f"{root},2,3", f"{beside},3,3", "*MPC"]


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_only_the_element_types_with_linear_shape_functions_have_a_series(kind):
    # On a quadratic face the nodes do not all take a share of one sign of the stress.
    assert bool(BAR.levels(kind)) == (kind not in meshing.QUADRATIC)
    for level in BAR.levels(kind):
        assert BAR.case(kind, level).deck


def test_the_quantities_are_read_from_the_end_face_and_the_points_of_the_middle_half():
    case = BAR.case("C3D8", 1)
    deck = case.deck.splitlines()
    assert "*NODE PRINT,NSET=END,FREQUENCY=100" in deck
    assert "*EL PRINT,ELSET=MIDDLE,FREQUENCY=100" in deck
    # The elements between x = 1 and x = 3: two of the four layers of four.
    middle = deck.index("*ELSET,ELSET=MIDDLE")
    assert len(deck[middle + 1].split(",")) == 8
    moved = Block("displacements (vx,vy,vz) for set END")
    moved.ids += [(5,), (10,)]
    moved.rows += [[0.3, 0.0, 0.0], [0.5, 0.0, 0.0]]
    stresses = Block("stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set MIDDLE")
    stresses.ids += [(5, 1), (5, 2)]
    stresses.rows += [[11000.0, 0, 0, 0, 0, 0], [12000.0, 0, 0, 0, 0, 0]]
    values = BAR.extract(case, [moved, stresses], [])
    assert values["end_displacement"] == pytest.approx(0.4)
    assert values["limited_stress"] == pytest.approx(11500.0)
