"""The mean-rotation benchmark (bench/benchmarks.py): closed form, the MPC card, extraction."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

MEAN_ROTATION = BENCHMARKS["mean_rotation_bending"]
RIGID = BENCHMARKS["rigid_end_moment"]


def test_the_exact_rotation_is_the_curvature_of_pure_bending_times_the_distance():
    # M = 100, E = 210000, I = 1/12: M / (E I) = 1 / 175; the section lies at x = 2.
    assert MEAN_ROTATION.exact() == {"section_rotation": pytest.approx(2 / 175, rel=1e-12)}


def _mpc_nodes(deck):
    start = deck.index("*MPC") + 1
    assert deck[start].startswith("MEANROT,")
    fields = []
    for line in deck[start:]:
        if line.startswith("*"):
            break
        fields += [field for field in line.split(",") if field]
    return [int(field) for field in fields[1:]]


def test_the_mpc_lists_each_section_node_off_the_axis_three_times_and_then_the_axis_node():
    case = MEAN_ROTATION.case("C3D8", 2)
    deck = case.deck.splitlines()
    # 11 x 3 x 3 nodes in the mesh, the two nodes of the rigid body, then the axis node
    axis = 102
    assert deck[deck.index("*NODE,NSET=AXIS") + 1] == f"{axis},0,0,1"
    nodes = _mpc_nodes(deck)
    assert nodes[-1] == axis
    triples = [nodes[i : i + 3] for i in range(0, len(nodes) - 1, 3)]
    assert all(triple == [triple[0]] * 3 for triple in triples)
    section = [triple[0] for triple in triples]
    # 3 x 3 nodes at x = 2, without the three on y = 0
    assert len(section) == len(set(section)) == 6
    mesh = meshing.block("C3D8", (10, 2, 2), (5.0, 1.0, 1.0), origin=(0.0, -0.5, 0.0))
    for node in section:
        x, y, _ = mesh.nodes[node]
        assert x == pytest.approx(2.0)
        assert abs(y) == pytest.approx(0.5)
    assert deck.index("*MPC") < deck.index("*STEP")
    assert all(len(line) <= 132 for line in deck)


def test_the_model_is_that_of_the_rigid_end_benchmark_plus_the_mpc_and_its_print():
    ours = MEAN_ROTATION.case("C3D20R", 1).deck.splitlines()[1:]
    theirs = RIGID.case("C3D20R", 1).deck.splitlines()[1:]
    remaining = iter(ours)
    assert all(line in remaining for line in theirs), "a line of the rigid end deck is missing"
    cards = [line for line in ours if line.startswith("*")]
    for card in [line for line in theirs if line.startswith("*")]:
        cards.remove(card)
    assert cards == ["*NODE,NSET=AXIS", "*MPC", "*NODE PRINT,NSET=AXIS"]


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(MEAN_ROTATION.levels(kind)) >= 3


def test_the_rotation_is_read_from_dof_1_of_the_axis_node():
    case = MEAN_ROTATION.case("C3D8", 2)
    axis = Block("displacements (vx,vy,vz) for set AXIS")
    axis.ids += [(102,)]
    axis.rows += [[0.011, 0.0, 0.0]]
    assert MEAN_ROTATION.extract(case, [axis], []) == {"section_rotation": pytest.approx(0.011)}
