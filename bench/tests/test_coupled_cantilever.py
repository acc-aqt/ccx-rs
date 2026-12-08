"""The coupled-cantilever benchmark (bench/benchmarks.py): the coupling cards, extraction."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

COUPLED = BENCHMARKS["coupled_cantilever"]
PLAIN = BENCHMARKS["cantilever"]


def _card(deck, keyword):
    start = deck.index(keyword) + 1
    end = next(i for i in range(start, len(deck)) if deck[i].startswith("*"))
    return [line.split(",") for line in deck[start:end]]


def test_exact_values_are_those_of_the_cantilever():
    assert COUPLED.exact() == PLAIN.exact()


@pytest.mark.parametrize("kind", ["C3D8", "C3D20R", "C3D10"])
def test_the_weights_are_the_nodal_loads_of_the_cantilever_over_the_end_shear(kind):
    level = COUPLED.levels(kind)[0]
    loads = _card(PLAIN.case(kind, level).deck.splitlines(), "*CLOAD")
    weights = _card(
        COUPLED.case(kind, level).deck.splitlines(), "*DISTRIBUTING COUPLING,ELSET=EREF"
    )
    assert [node for node, _ in weights] == [node for node, _, _ in loads]
    for (_, weight), (_, _, load) in zip(weights, loads, strict=True):
        assert float(weight) == pytest.approx(float(load) / COUPLED.P, rel=1e-10)
    assert sum(float(weight) for _, weight in weights) == pytest.approx(1.0, rel=1e-10)


def test_the_end_shear_is_one_force_on_the_node_of_the_coupling_element():
    # 10 x 2 x 2 cells of C3D8: 11 x 3 x 3 = 99 nodes and 40 elements.
    deck = COUPLED.case("C3D8", 2).deck.splitlines()
    assert _card(deck, "*NODE,NSET=REF") == [["100", "6", "0", "0.5"]]
    assert _card(deck, "*ELEMENT,TYPE=DCOUP3D,ELSET=EREF") == [["41", "100"]]
    assert _card(deck, "*CLOAD") == [["100", "2", "100"]]
    assert deck.index("*DISTRIBUTING COUPLING,ELSET=EREF") < deck.index("*STEP")


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(COUPLED.levels(kind)) >= 3


def test_the_deflection_is_read_from_the_reference_node_and_the_stress_from_the_root():
    case = COUPLED.case("C3D8", 2)
    reference = Block("displacements (vx,vy,vz) for set REF")
    reference.ids.append((100,))
    reference.rows.append([0.001, 0.02, 0.0])
    stress = Block("step 1 STRESS")
    for node in case.probes["top_root"]:
        stress.ids.append((node,))
        stress.rows.append([-3000.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    values = COUPLED.extract(case, [reference], [stress])
    assert values == {"tip_deflection": 0.02, "root_stress": -3000.0}
