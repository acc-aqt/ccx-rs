"""The shell benchmarks (bench/benchmarks.py): the Scordelis-Lo roof and the pinched cylinder.
Geometry, loads and reference values as MacNeal and Harder give them, and the supports on the
symmetry planes."""

import math

import accuracy
import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

ROOF = BENCHMARKS["scordelis_lo_roof"]
CYLINDER = BENCHMARKS["pinched_cylinder"]
BOTH = [ROOF, CYLINDER]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def fixed(benchmark, kind, level, where):
    """The DOFs fixed at the one node for which where(x, y, z) holds."""
    m = benchmark.mesh(kind, level)
    (node,) = m.nodes_where(where)
    rows = [line.split(",") for line in card(benchmark.case(kind, level).deck, "*BOUNDARY")]
    return [int(dof) for n, dof in rows if int(n) == node]


def near(x, y, z):
    return lambda a, b, c: math.dist((a, b, c), (x, y, z)) < 1e-6


@pytest.mark.parametrize("benchmark", BOTH, ids=lambda b: b.name)
def test_every_shell_type_runs_and_is_reported_without_a_criterion(benchmark):
    assert set(benchmark.element_types) == {"S3", "S4", "S4R", "S6", "S8", "S8R"}
    assert set(benchmark.element_types) <= set(accuracy.ALL_TYPES)
    assert (benchmark.finest_limit, benchmark.rate_criterion) == (None, False)
    assert {len(benchmark.levels(kind)) for kind in benchmark.element_types} <= {4, 5}


def test_reference_values_are_those_of_macneal_and_harder():
    assert ROOF.exact() == {"edge_deflection": 0.3024}
    assert CYLINDER.exact() == {"load_deflection": 1.8248e-5}


@pytest.mark.parametrize("kind", meshing.SHELL_TYPES)
@pytest.mark.parametrize(
    "benchmark, radius, half_length, angle", [(ROOF, 25, 25, 40), (CYLINDER, 300, 300, 90)]
)
def test_mesh_covers_the_arc_from_the_crown_and_half_the_length(
    benchmark, radius, half_length, angle, kind
):
    m = benchmark.mesh(kind, 4)
    points = list(m.nodes.values())
    assert all(math.hypot(x, z) == pytest.approx(radius) for x, _, z in points)
    angles = [math.degrees(math.atan2(x, z)) for x, _, z in points]
    assert (min(angles), max(angles)) == pytest.approx((0, angle))
    assert (min(y for _, y, _ in points), max(y for _, y, _ in points)) == (0, half_length)


@pytest.mark.parametrize("kind", ["S3", "S4", "S4R"])
def test_flat_elements_meet_at_less_than_the_20_degrees_of_a_knot(kind):
    for benchmark in BOTH:
        assert math.degrees(benchmark.ANGLE) / min(benchmark.levels(kind)) < 20


@pytest.mark.parametrize("kind", meshing.SHELL_TYPES)
def test_roof_carries_its_weight_of_90_per_unit_area(kind):
    deck = ROOF.case(kind, 8).deck
    loads = [line.split(",") for line in card(deck, "*CLOAD")]
    assert {dof for _, dof, _ in loads} == {"3"}
    area = 25 * 25 * math.radians(40)
    assert sum(float(f) for *_, f in loads) == pytest.approx(-90 * area, rel=1e-3)
    assert card(deck, "*SHELL SECTION,ELSET=EALL,MATERIAL=MAT") == ["0.25"]
    assert card(deck, "*ELASTIC") == ["432000000,0"]


def test_roof_is_held_by_the_diaphragm_and_symmetry_and_free_on_the_straight_edge():
    edge = (25 * math.sin(math.radians(40)), 25 * math.cos(math.radians(40)))
    assert fixed(ROOF, "S4", 4, near(0, 12.5, 25)) == [1, 5]  # crown
    assert fixed(ROOF, "S4", 4, near(edge[0], 12.5, edge[1])) == []
    assert fixed(ROOF, "S4", 4, near(edge[0], 25, edge[1])) == [1, 3]  # diaphragm
    assert fixed(ROOF, "S4", 4, near(edge[0], 0, edge[1])) == [2, 4]  # middle of the length


@pytest.mark.parametrize("kind", meshing.SHELL_TYPES)
def test_cylinder_octant_carries_a_quarter_of_the_unit_force_at_the_crown(kind):
    m = CYLINDER.mesh(kind, 8)
    deck = CYLINDER.case(kind, 8).deck
    (line,) = card(deck, "*CLOAD")
    node, dof, force = line.split(",")
    assert m.nodes[int(node)] == pytest.approx((0, 0, 300))
    assert (dof, float(force)) == ("3", -0.25)
    assert card(deck, "*NSET,NSET=PROBE") == [node]
    assert card(deck, "*SHELL SECTION,ELSET=EALL,MATERIAL=MAT") == ["3"]


def test_cylinder_rotations_on_the_symmetry_planes_are_in_the_shell():
    # A rotation about the normal has no effect in ccx: at the crown that is DOF 6, at the
    # side DOF 4.
    assert fixed(CYLINDER, "S4", 8, near(0, 0, 300)) == [1, 2, 4, 5]
    assert fixed(CYLINDER, "S4", 8, near(300, 0, 0)) == [2, 3, 5, 6]
    assert fixed(CYLINDER, "S4", 8, near(300, 150, 0)) == [3, 5]
    diagonal = 300 * math.sqrt(0.5)
    (one_rotation,) = {d for d in fixed(CYLINDER, "S4", 8, near(diagonal, 0, diagonal)) if d > 3}
    assert one_rotation in (4, 6)


@pytest.mark.parametrize("benchmark", BOTH, ids=lambda b: b.name)
def test_deflection_is_downward_and_positive(benchmark):
    title = "displacements (vx,vy,vz) for set PROBE"
    dat = [Block(title, [(1,)], [[0.5, 0.0, -2.0]])]
    assert list(benchmark.extract(None, dat, None).values()) == [2.0]


def test_a_shell_node_counts_six_degrees_of_freedom():
    assert CYLINDER.mesh("S4", 8).dof == 6 * 81
