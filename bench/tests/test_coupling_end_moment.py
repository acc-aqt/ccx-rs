"""The kinematic-coupling benchmark (bench/benchmarks.py): closed form, the cards, extraction."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

COUPLED = BENCHMARKS["coupling_end_moment"]


def test_exact_values_are_those_of_pure_bending():
    # M = 100, L = 5, E = 210000, I = 1/12, c = 1/2: M / (E I) = 1 / 175.
    exact = COUPLED.exact()
    assert exact["end_rotation"] == pytest.approx(5 / 175, rel=1e-12)
    assert exact["end_deflection"] == pytest.approx(12.5 / 175, rel=1e-12)
    assert exact["fibre_stress"] == pytest.approx(-600.0, rel=1e-12)


def test_the_end_face_follows_the_reference_node_along_the_beam_only():
    case = COUPLED.case("C3D8", 2)
    deck = case.deck.splitlines()
    # 11 x 3 x 3 nodes in the mesh, then the reference node at the centre of the end face
    reference = 100
    assert f"{reference},5,0,0.5" in deck
    coupling = deck.index(f"*COUPLING,REF NODE={reference},SURFACE=END,CONSTRAINT NAME=PLANE")
    assert deck[coupling + 1 : coupling + 3] == ["*KINEMATIC", "1"]
    assert coupling < deck.index("*STEP")
    surface = deck.index("*SURFACE,NAME=END")
    faces = deck[surface + 1 : deck.index("*MATERIAL,NAME=MAT")]
    assert len(faces) == 4 and all(",S" in face for face in faces)


def test_the_moment_acts_on_dof_6_of_the_reference_node():
    deck = COUPLED.case("C3D8", 2).deck.splitlines()
    load = deck.index("*CLOAD")
    assert deck[load + 1] == "100,6,100"
    assert not deck[load + 2][0].isdigit()


def test_the_root_stays_plane_and_free_to_contract():
    case = COUPLED.case("C3D20", 1)
    deck = case.deck.splitlines()
    boundary = deck.index("*BOUNDARY")
    # The rotation of the reference node about the beam axis moves no node of the face.
    (coupling,) = [line for line in deck if line.startswith("*COUPLING")]
    reference = coupling.split("REF NODE=")[1].split(",")[0]
    assert deck[boundary + 1 : boundary + 4] == ["ROOT,1,1", "AXIS,2,3", f"{reference},4,4"]
    assert deck[boundary + 4].startswith("*")
    assert deck.count("*BOUNDARY") == 1
    # The two ends of the neutral axis of the root: the exact state has them at rest.
    axis = deck[deck.index("*NSET,NSET=AXIS") + 1]
    assert len(axis.split(",")) == 2


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(COUPLED.levels(kind)) >= 3


def test_the_quantities_are_read_from_the_end_face_and_the_top_fibre_of_the_root():
    case = COUPLED.case("C3D8", 2)
    displacement = Block("step 1 DISP")
    for node in case.probes["top_end"]:
        displacement.ids.append((node,))
        displacement.rows.append([-0.015, 0.07, 0.0])
    displacement.ids.append((case.probes["axis_end"],))
    displacement.rows.append([0.0, 0.07, 0.0])
    stress = Block("step 1 STRESS")
    for node in case.probes["top_root"]:
        stress.ids.append((node,))
        stress.rows.append([-590.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    assert len(case.probes["top_root"]) == 3
    values = COUPLED.extract(case, [], [displacement, stress])
    assert values["end_rotation"] == pytest.approx(0.03)
    assert values["end_deflection"] == pytest.approx(0.07)
    assert values["fibre_stress"] == pytest.approx(-590.0)
