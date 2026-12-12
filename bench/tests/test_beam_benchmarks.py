"""The cantilever with beam elements (bench/benchmarks.py): the beam of the Timoshenko
cantilever, held at the root node and loaded at the tip node."""

import accuracy
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

BEAM = BENCHMARKS["cantilever_beam"]


def card(deck, header):
    """The data lines of the first card whose header line starts with `header`."""
    lines = deck.splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith(header)) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def test_every_beam_type_runs_and_is_reported_without_a_criterion():
    assert BEAM.element_types == ["B31", "B31R", "B32", "B32R"]
    assert set(BEAM.element_types) <= set(accuracy.ALL_TYPES)
    assert (BEAM.finest_limit, BEAM.rate_criterion) == (None, False)


def test_the_reference_is_the_timoshenko_tip_deflection_of_the_solid_cantilever():
    assert BEAM.exact() == {"tip_deflection": BENCHMARKS["cantilever"].exact()["tip_deflection"]}


@pytest.mark.parametrize(("kind", "nodes_per_element"), [("B31", 2), ("B32R", 3)])
def test_the_beam_has_five_elements_per_level_along_its_length(kind, nodes_per_element):
    case = BEAM.case(kind, 2)
    elements = card(case.deck, "*ELEMENT")
    assert len(elements) == 10
    assert all(len(line.split(",")) == 1 + nodes_per_element for line in elements)
    nodes = card(case.deck, "*NODE,")
    (tip,) = card(case.deck, "*NSET,NSET=TIP")
    assert nodes[-1] == f"{tip},5,0,0"
    assert card(case.deck, "*BOUNDARY") == ["1,1,6"]
    assert card(case.deck, "*CLOAD") == [f"{tip},2,100"]
    assert card(case.deck, "*BEAM SECTION") == ["1,1", "0.,0.,1."]
    assert case.h == 0.5


def test_the_tip_deflection_is_read_along_y():
    case = BEAM.case("B32", 1)
    block = Block("displacements (vx,vy,vz) for set TIP", ids=[11], rows=[[1e-3, 0.25, -2e-4]])
    assert BEAM.extract(case, [block], None) == {"tip_deflection": 0.25}
