"""The linked-bar benchmark (bench/benchmarks.py): the closed form, the cards, the extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

BAR = BENCHMARKS["linked_bar"]


def test_the_stretch_solves_the_cubic_of_the_st_venant_kirchhoff_bar():
    exact = BAR.exact()
    stretch = 1 + exact["bar_stretch"] / 4
    # The force on the unit section is the second Piola-Kirchhoff stress times the stretch.
    assert 210000 * (stretch**2 - 1) / 2 * stretch == pytest.approx(24000, rel=1e-12)
    assert 0.09 < stretch - 1 < 0.11
    # The section contracts by the Green strain -nu (l^2 - 1) / 2 across.
    across = math.sqrt(1 - 0.3 * (stretch**2 - 1))
    assert exact["bar_stress"] == pytest.approx(24000 / across**2, rel=1e-12)


def test_the_anchor_stays_at_the_length_of_the_link_from_the_bar_end():
    exact = BAR.exact()
    # The link is sqrt(2^2 + 0.5^2) long; the anchor ends 0.5 + 0.5 off the axis of the bar.
    along = 2 + exact["anchor_displacement"] - exact["bar_stretch"]
    assert math.hypot(along, 1.0) == pytest.approx(math.sqrt(4.25), rel=1e-12)
    # The link does not turn so far that its ends are farther apart across than along.
    assert along > 1.0


def node_at(deck, point):
    mesh = meshing.block("C3D8", (4, 2, 2), (4.0, 1.0, 1.0), origin=(0.0, -0.5, -0.5))
    return mesh.node_at(point)


def test_the_end_face_is_kept_plane_and_its_centre_linked_to_the_anchor_before_the_step():
    deck = BAR.case("C3D8", 1).deck.splitlines()
    # 5 x 3 x 3 nodes, then the anchor.
    assert "46,6,0,0.5" in deck
    # The centre is one of the three nodes of the plane, so that no MPC depends on its DOFs.
    centre = node_at(deck, (4, 0, 0))
    plane = [centre, node_at(deck, (4, 0.5, -0.5)), node_at(deck, (4, 0.5, 0.5))]
    card = deck.index("*MPC")
    assert deck[card + 1] == "PLANE," + ",".join(map(str, plane)) + ","
    others = [int(node) for node in deck[card + 2].split(",")]
    assert len(others) == 6 and not set(others) & set(plane)
    assert deck[card + 3 : card + 5] == ["*MPC", f"BEAM,46,{centre}"]
    assert card < deck.index("*STEP,INC=100")


def test_the_anchor_is_pulled_and_moved_across_in_a_step_without_nlgeom():
    deck = BAR.case("C3D8", 1).deck.splitlines()
    step = deck.index("*STEP,INC=100")
    assert deck[step + 1 : step + 7] == [
        "*STATIC",
        "0.25,1.",
        "*BOUNDARY",
        "46,3,3,0.5",
        "*CLOAD",
        "46,1,24000",
    ]


def test_the_bar_is_held_along_at_its_root_and_across_on_its_axis():
    deck = BAR.case("C3D8", 1).deck.splitlines()
    root, beside, centre = (node_at(deck, point) for point in ((0, 0, 0), (0, 0.5, 0), (4, 0, 0)))
    boundary = deck.index("*BOUNDARY")
    assert deck[boundary + 1 : boundary + 6] == [
        "FIXX,1,1",
        f"{root},2,3",
        f"{beside},3,3",
        f"{centre},2,3",
        "46,2,2",
    ]
    assert deck[boundary + 6].startswith("*")


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series_with_a_node_at_the_centre_of_the_end_face(kind):
    for level in BAR.levels(kind):
        assert BAR.case(kind, level).deck


def test_the_quantities_are_read_from_the_bar_end_the_anchor_and_the_integration_points():
    case = BAR.case("C3D8", 1)
    deck = case.deck.splitlines()
    assert "*NODE PRINT,NSET=HANDLES,FREQUENCY=100" in deck
    assert "*EL PRINT,ELSET=EALL,FREQUENCY=100" in deck
    moved = Block("displacements (vx,vy,vz) for set HANDLES")
    moved.ids += [(23,), (46,)]
    moved.rows += [[0.4, 0.0, 0.0], [0.2, 0.0, 0.5]]
    stresses = Block("stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set EALL")
    stresses.ids += [(1, 1), (1, 2)]
    stresses.rows += [[25000.0, 0, 0, 0, 0, 0], [26000.0, 0, 0, 0, 0, 0]]
    values = BAR.extract(case, [moved, stresses], [])
    assert values["bar_stretch"] == pytest.approx(0.4)
    assert values["anchor_displacement"] == pytest.approx(0.2)
    assert values["bar_stress"] == pytest.approx(25500.0)
