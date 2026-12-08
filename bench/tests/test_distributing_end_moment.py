"""The distributing-coupling benchmark (bench/benchmarks.py): closed form and the cards."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

DISTRIBUTED = BENCHMARKS["distributing_end_moment"]


def test_exact_values_are_those_of_pure_bending():
    # M = 100, L = 5, E = 210000, I = 1/12, c = 1/2: M / (E I) = 1 / 175.
    # The cross section x = 3 turns by 3 M / (E I) and sinks by 9/2 M / (E I).
    exact = DISTRIBUTED.exact()
    assert exact["section_rotation"] == pytest.approx(3 / 175, rel=1e-12)
    assert exact["section_deflection"] == pytest.approx(4.5 / 175, rel=1e-12)
    assert exact["fibre_stress"] == pytest.approx(-600.0, rel=1e-12)


def test_the_moment_on_the_reference_node_is_distributed_over_the_end_face():
    deck = DISTRIBUTED.case("C3D8", 2).deck.splitlines()
    # 11 x 3 x 3 nodes in the mesh, then the reference node at the centre of the end face
    reference = 100
    assert f"{reference},5,0,0.5" in deck
    coupling = deck.index(f"*COUPLING,REF NODE={reference},SURFACE=END,CONSTRAINT NAME=SPREAD")
    assert deck[coupling + 1 : coupling + 3] == ["*DISTRIBUTING", "6,6"]
    assert coupling < deck.index("*STEP")
    assert "*KINEMATIC" not in deck
    load = deck.index("*CLOAD")
    assert deck[load + 1] == "100,6,100"
    assert not deck[load + 2][0].isdigit()


def test_nothing_holds_the_reference_node():
    deck = DISTRIBUTED.case("C3D20", 1).deck.splitlines()
    boundary = deck.index("*BOUNDARY")
    assert deck[boundary + 1 : boundary + 3] == ["ROOT,1,1", "AXIS,2,3"]
    assert deck[boundary + 3].startswith("*")
    assert deck.count("*BOUNDARY") == 1


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(DISTRIBUTED.levels(kind)) >= 3


def test_the_quantities_are_read_away_from_the_loaded_end():
    case = DISTRIBUTED.case("C3D8", 2)
    displacement = Block("step 1 DISP")
    for node in case.probes["top_section"]:
        displacement.ids.append((node,))
        displacement.rows.append([-0.008, 0.02, 0.0])
    displacement.ids.append((case.probes["axis_section"],))
    displacement.rows.append([0.0, 0.025, 0.0])
    stress = Block("step 1 STRESS")
    for node in case.probes["top_root"]:
        stress.ids.append((node,))
        stress.rows.append([-590.0, 1.0, 2.0, 3.0, 4.0, 5.0])
    assert len(case.probes["top_section"]) == 3
    values = DISTRIBUTED.extract(case, [], [displacement, stress])
    assert values["section_rotation"] == pytest.approx(0.016)
    assert values["section_deflection"] == pytest.approx(0.025)
    assert values["fibre_stress"] == pytest.approx(-590.0)
