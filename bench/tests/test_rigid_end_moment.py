"""The rigid-end benchmark (bench/benchmarks.py): closed form, the rigid body card, extraction."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

RIGID = BENCHMARKS["rigid_end_moment"]


def test_exact_values_are_those_of_pure_bending():
    # M = 100, L = 5, E = 210000, I = 1/12, c = 1/2: M / (E I) = 1 / 175.
    exact = RIGID.exact()
    assert exact["end_rotation"] == pytest.approx(5 / 175, rel=1e-12)
    assert exact["end_deflection"] == pytest.approx(12.5 / 175, rel=1e-12)
    assert exact["fibre_stress"] == pytest.approx(-600.0, rel=1e-12)


def _set(deck, name):
    start = deck.index(f"*NSET,NSET={name}") + 1
    nodes = []
    for line in deck[start:]:
        if line.startswith("*"):
            break
        nodes += [int(field) for field in line.split(",") if field]
    return nodes


def test_the_end_face_is_a_rigid_body_loaded_through_its_rotation_node():
    case = RIGID.case("C3D8", 2)
    deck = case.deck.splitlines()
    # 11 x 3 x 3 nodes in the mesh, then the reference node and the rotation node
    reference, rotation = 100, 101
    assert f"*RIGID BODY,NSET=END,REF NODE={reference},ROT NODE={rotation}" in deck
    assert f"{reference},5,0,0.5" in deck
    assert len(_set(deck, "END")) == 9
    load = deck.index("*CLOAD")
    assert deck[load + 1] == f"{rotation},3,100"
    assert not deck[load + 2][0].isdigit()
    assert deck.index("*RIGID BODY,NSET=END,REF NODE=100,ROT NODE=101") < deck.index("*STEP")


def test_the_root_is_clamped_and_nothing_else_is_held():
    deck = RIGID.case("C3D20", 1).deck.splitlines()
    boundary = deck.index("*BOUNDARY")
    assert deck[boundary + 1] == "ROOT,1,3"
    assert deck[boundary + 2].startswith("*")
    assert deck.count("*BOUNDARY") == 1


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(RIGID.levels(kind)) >= 3


def test_the_quantities_are_read_from_the_two_nodes_and_the_stress_of_the_top_fibre():
    case = RIGID.case("C3D8", 2)
    handles = Block("displacements (vx,vy,vz) for set HANDLES")
    handles.ids += [(100,), (101,)]
    handles.rows += [[0.0, 0.07, 0.0], [0.0, 0.0, 0.03]]
    stress = Block("step 1 STRESS")
    for node in case.probes["top_root"]:
        stress.ids.append((node,))
        stress.rows.append([-590.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    assert len(case.probes["top_root"]) == 3
    values = RIGID.extract(case, [handles], [stress])
    assert values["end_rotation"] == pytest.approx(0.03)
    assert values["end_deflection"] == pytest.approx(0.07)
    assert values["fibre_stress"] == pytest.approx(-590.0)
