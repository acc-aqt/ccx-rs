"""The rolled-up mean-rotation benchmark (bench/benchmarks.py): angle, the MPC card, extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

MEAN_ROTATION = BENCHMARKS["mean_rotation_roll"]
ROLL = BENCHMARKS["rigid_end_roll"]


def test_the_exact_rotation_of_the_middle_section_of_a_quarter_circle_is_an_eighth_turn():
    assert MEAN_ROTATION.exact() == {"section_rotation": pytest.approx(math.pi / 4, rel=1e-12)}


def _mpc_nodes(deck):
    start = deck.index("*MPC") + 1
    assert deck[start].startswith("MEANROT,")
    fields = []
    for line in deck[start:]:
        if line.startswith("*"):
            break
        fields += [field for field in line.split(",") if field]
    return [int(field) for field in fields[1:]]


def test_the_mpc_lists_each_node_of_the_middle_section_off_the_axis_and_then_the_axis_node():
    case = MEAN_ROTATION.case("C3D20", 1)
    deck = case.deck.splitlines()
    # 248 nodes in the mesh, the two nodes of the rigid body, then the axis node
    axis = 251
    assert deck[deck.index("*NODE,NSET=AXIS") + 1] == f"{axis},0,0,1"
    nodes = _mpc_nodes(deck)
    assert nodes[-1] == axis
    triples = [nodes[i : i + 3] for i in range(0, len(nodes) - 1, 3)]
    assert all(triple == [triple[0]] * 3 for triple in triples)
    section = [triple[0] for triple in triples]
    # The 8 nodes of an element face, without the two on y = 0
    assert len(section) == len(set(section)) == 6
    mesh = meshing.block("C3D20", (20, 1, 1), (10.0, 0.5, 0.5), origin=(0.0, -0.25, -0.25))
    for node in section:
        x, y, _ = mesh.nodes[node]
        assert x == pytest.approx(5.0)
        assert abs(y) == pytest.approx(0.25)
    assert deck.index("*MPC") < deck.index("*STEP,NLGEOM,INC=100")
    assert all(len(line) <= 132 for line in deck)


def test_the_model_is_that_of_the_rolled_up_benchmark_plus_the_mpc_and_its_print():
    ours = MEAN_ROTATION.case("C3D20R", 2).deck.splitlines()[1:]
    theirs = ROLL.case("C3D20R", 2).deck.splitlines()[1:]
    remaining = iter(ours)
    assert all(line in remaining for line in theirs), "a line of the rolled-up deck is missing"
    cards = [line for line in ours if line.startswith("*")]
    for card in [line for line in theirs if line.startswith("*")]:
        cards.remove(card)
    assert cards == ["*NODE,NSET=AXIS", "*MPC", "*NODE PRINT,NSET=AXIS,FREQUENCY=100"]


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_only_quadratic_elements_have_a_series(kind):
    assert bool(MEAN_ROTATION.levels(kind)) == (kind in meshing.QUADRATIC)


def test_the_rotation_is_read_from_dof_1_of_the_axis_node():
    case = MEAN_ROTATION.case("C3D20", 1)
    axis = Block("displacements (vx,vy,vz) for set AXIS")
    axis.ids += [(251,)]
    axis.rows += [[0.78, 0.0, 0.0]]
    assert MEAN_ROTATION.extract(case, [axis], []) == {"section_rotation": pytest.approx(0.78)}
