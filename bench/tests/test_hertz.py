"""The Hertz contact benchmark (bench/benchmarks.py): closed form, two-body mesh, extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

HERTZ = BENCHMARKS["hertz"]


def test_exact_values_are_those_of_hertz_for_a_sphere_on_a_flat_of_the_same_steel():
    # E* = E / (2 (1 - nu^2)) = 210000 / 1.82; a^3 = 3 F R / (4 E*) with F = 15, R = 10;
    # p0 = 2 E* a / (pi R).
    exact = HERTZ.exact()
    assert exact["contact_radius"] == pytest.approx(0.0991596, rel=1e-6)
    assert exact["peak_pressure"] == pytest.approx(728.3882, rel=1e-6)


def test_joined_meshes_keep_both_bodies_with_distinct_node_and_element_numbers():
    first = meshing.block("C3D8", (1, 1, 1), (1.0, 1.0, 1.0))
    second = meshing.block("C3D8", (2, 1, 1), (1.0, 1.0, 1.0), origin=(0.0, 0.0, 5.0))
    joined, node_offset, element_offset = meshing.join(first, second)
    assert (node_offset, element_offset) == (8, 1)
    assert len(joined.nodes) == 8 + 12
    assert joined.nodes[8 + 1] == second.nodes[1]
    assert joined.elements[0] == first.elements[0]
    assert joined.elements[1] == [n + 8 for n in second.elements[0]]


def test_the_two_bodies_are_pressed_together_by_the_hertz_force_through_one_contact_pair():
    case = HERTZ.case("C3D8", 4)
    deck = case.deck.splitlines()
    assert "*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE" in deck
    assert deck[deck.index("*CONTACT PAIR,INTERACTION=SI,TYPE=SURFACE TO SURFACE") + 1] == (
        "SLAVE,MASTER"
    )
    # quarter model: the pressure on the top face carries a quarter of the force
    start = deck.index("*DLOAD") + 1
    pressures = [float(line.split(",")[2]) for line in deck[start : start + 16]]
    assert len(pressures) == 16
    assert pressures[0] * HERTZ.SIDE**2 == pytest.approx(HERTZ.FORCE / 4)
    assert case.dof == 2 * 3 * 5**3


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_a_series(kind):
    assert len(HERTZ.levels(kind)) >= 2


def test_radius_and_peak_pressure_are_read_from_the_normal_stress_on_the_slave_surface():
    case = HERTZ.case("C3D8", 8)
    a, p0 = 0.08, 500.0
    rows, ids = [], []
    for node, radius in case.probes["radius"].items():
        pressure = p0 * math.sqrt(max(0.0, 1 - (radius / a) ** 2))
        ids.append((node,))
        rows.append([0.0, 0.0, -pressure, 0.0, 0.0, 0.0])
    values = HERTZ.extract(case, [], [Block("step 1 STRESS", ids=ids, rows=rows)])
    assert values["peak_pressure"] == pytest.approx(p0)
    assert values["contact_radius"] == pytest.approx(a, rel=1e-9)
