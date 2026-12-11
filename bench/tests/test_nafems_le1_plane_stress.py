"""NAFEMS LE1 with plane stress elements (bench/benchmarks.py): mesh, supports, load, output."""

import accuracy
import mesh as meshing
import pytest
from benchmarks import BENCHMARKS

LE1 = BENCHMARKS["nafems_le1_plane_stress"]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def nodes_of(deck):
    rows = [line.split(",") for line in card(deck, "*NODE,NSET=NALL")]
    return {int(n): tuple(map(float, xyz)) for n, *xyz in rows}


def elements_of(deck, kind):
    rows = card(deck, f"*ELEMENT,TYPE={kind},ELSET=EALL")
    return {int(e): [int(n) for n in nodes] for e, *nodes in (row.split(",") for row in rows)}


def test_only_plane_stress_elements_run_and_no_other_benchmark_runs_them():
    running = {name for name, b in BENCHMARKS.items() if "CPS8" in b.element_types}
    assert running == {LE1.name}
    assert LE1.element_types == meshing.PLANE_STRESS_TYPES


def test_the_target_is_that_of_the_solid_benchmark():
    assert LE1.exact() == BENCHMARKS["nafems_le1"].exact() == {"syy_at_D": 92.7}


@pytest.mark.parametrize("kind", meshing.PLANE_STRESS_TYPES)
def test_elements_lie_in_the_plane_and_run_counterclockwise(kind):
    deck = LE1.case(kind, 2).deck
    nodes = nodes_of(deck)
    assert all(z == 0 for _, _, z in nodes.values())
    vertices = 3 if kind in ("CPS3", "CPS6") else 4
    per_cell = 2 if vertices == 3 else 1
    elements = elements_of(deck, kind)
    assert len(elements) == 2 * 4 * per_cell
    for element in elements.values():
        assert len(element) == vertices * (2 if kind in meshing.QUADRATIC else 1)
        corners = [nodes[n] for n in element[:vertices]]
        following = corners[1:] + corners[:1]
        area = sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(corners, following, strict=True))
        assert area > 0


@pytest.mark.parametrize("kind", meshing.PLANE_STRESS_TYPES)
def test_the_loaded_edges_are_those_on_the_outer_ellipse(kind):
    deck = LE1.case(kind, 2).deck
    nodes, elements = nodes_of(deck), elements_of(deck, kind)
    loads = [line.split(",") for line in card(deck, "*DLOAD")]
    assert len(loads) == 4
    vertices = 3 if kind in ("CPS3", "CPS6") else 4
    loaded = set()
    for element, label, magnitude in loads:
        assert float(magnitude) == -10.0
        edge, corners = int(label[1:]), elements[int(element)][:vertices]
        for n in (corners[edge - 1], corners[edge % vertices]):
            assert LE1.on_outer(*nodes[n])
            loaded.add(n)
    assert len(loaded) == 5


def test_supports_section_and_output_request():
    deck = LE1.case("CPS4", 2).deck
    assert {line.split(",")[1] for line in card(deck, "*BOUNDARY")} == {"1", "2"}
    assert card(deck, "*SOLID SECTION,ELSET=EALL,MATERIAL=MAT") == ["0.1"]
    # ccx-rs does not write the stress error estimate of structural elements
    assert card(deck, "*EL FILE") == ["S,NOE"]


def test_by_default_every_benchmark_runs_its_own_element_types():
    kinds = set(accuracy.ALL_TYPES)
    assert all(kinds >= set(b.element_types) for b in BENCHMARKS.values())
