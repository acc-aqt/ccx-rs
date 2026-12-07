"""The NAFEMS R0031/1 laminated strip benchmark (bench/benchmarks.py): targets, plies, load."""

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS

STRIP = BENCHMARKS["nafems_r0031_1"]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def ids(deck, header):
    return [int(field) for line in card(deck, header) for field in line.split(",")]


def test_targets_are_the_published_values():
    assert STRIP.exact() == {"sxx_e": 683.9, "szx_shear_span": -4.1, "uz_e": -1.06}


def test_published_targets_follow_from_compound_beam_theory():
    # Per unit width: bending stiffness D = sum of E_x (z1^3 - z0^3) / 3 about the mid-plane,
    # moment at mid span q L / 4 with q = 10 N/mm and L = 30 mm, shear force q / 2.
    e0, e90 = 100000.0, 5000.0
    plies = [(0.4, 0.5, e0), (0.3, 0.4, e90), (0.2, 0.3, e0), (0.0, 0.2, e90)]  # upper half
    stiffness = 2 * sum(e * (z1**3 - z0**3) / 3 for z0, z1, e in plies)
    assert e0 * (10 * 30 / 4) * 0.5 / stiffness == pytest.approx(683.9, abs=0.05)
    # shear stress at the interface: shear force times the first moment of the outer ply
    assert -5 * e0 * (0.5**2 - 0.4**2) / 2 / stiffness == pytest.approx(-4.1, abs=0.005)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_every_element_type_has_three_levels(kind):
    expected = [1, 2, 4] if kind in meshing.QUADRATIC else [2, 4, 8]
    assert STRIP.levels(kind) == expected


@pytest.mark.parametrize(("kind", "per_cell"), [("C3D20", 1), ("C3D10", 6), ("C3D15", 2)])
def test_plies_alternate_from_the_bottom_with_a_thick_middle_ply(kind, per_cell):
    deck = STRIP.case(kind, 1).deck
    per_layer = 10 * 1 * per_cell  # level 1: 10 x 1 cells per 0.1 mm layer
    layers_0 = {(e - 1) // per_layer for e in ids(deck, "*ELSET,ELSET=PLY0")}
    layers_90 = {(e - 1) // per_layer for e in ids(deck, "*ELSET,ELSET=PLY90")}
    assert layers_0 == {0, 2, 7, 9}
    assert layers_90 == {1, 3, 4, 5, 6, 8}
    assert len(ids(deck, "*ELSET,ELSET=PLY0")) == 4 * per_layer


def test_one_orthotropic_material_in_two_orientations():
    deck = STRIP.case("C3D20", 1).deck
    assert card(deck, "*ELASTIC,TYPE=ENGINEERING CONSTANTS") == [
        "100000,5000,5000,0.4,0.3,0.3,3000,2000,",
        "2000",
    ]
    assert card(deck, "*ORIENTATION,NAME=FIBRE_X") == ["1,0,0,0,1,0"]
    assert card(deck, "*ORIENTATION,NAME=FIBRE_Y") == ["0,1,0,-1,0,0"]
    assert "*SOLID SECTION,ELSET=PLY0,MATERIAL=PLY,ORIENTATION=FIBRE_X" in deck
    assert "*SOLID SECTION,ELSET=PLY90,MATERIAL=PLY,ORIENTATION=FIBRE_Y" in deck


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_quarter_model_carries_a_quarter_of_the_line_load(kind):
    case = STRIP.case(kind, 2)
    m = meshing.block(kind, (20, 2, 20), (25.0, 5.0, 1.0))
    loads = [line.split(",") for line in card(case.deck, "*CLOAD")]
    assert all(dof == "3" for _, dof, _ in loads)
    assert sum(float(value) for _, _, value in loads) == pytest.approx(-25.0)
    for node, _, _ in loads:
        x, _, z = m.nodes[int(node)]
        assert (x, z) == pytest.approx((25.0, 1.0))


def test_quadratic_line_load_has_simpson_weights():
    # one C3D20 edge of 5 mm under 5 N/mm: 1/6, 4/6, 1/6 of 25 N
    loads = sorted(
        -float(line.split(",")[2]) for line in card(STRIP.case("C3D20", 1).deck, "*CLOAD")
    )
    assert loads == pytest.approx([25 / 6, 25 / 6, 100 / 6])


def test_supported_on_the_bottom_line_at_x_10_with_two_symmetry_planes():
    case = STRIP.case("C3D8", 2)
    m = meshing.block("C3D8", (20, 2, 20), (25.0, 5.0, 1.0))
    fixed = {1: [], 2: [], 3: []}
    for line in card(case.deck, "*BOUNDARY"):
        node, dof, _, value = line.split(",")
        assert float(value) == 0.0
        fixed[int(dof)].append(m.nodes[int(node)])
    assert len(fixed[1]) == 3 * 21 and all(x == pytest.approx(25.0) for x, _, _ in fixed[1])
    assert len(fixed[2]) == 21 * 21 and all(y == pytest.approx(5.0) for _, y, _ in fixed[2])
    assert len(fixed[3]) == 3
    assert all((x, z) == pytest.approx((10.0, 0.0)) for x, _, z in fixed[3])


def test_probes_are_the_nodes_at_e_and_at_mid_shear_span_on_the_first_interface():
    case = STRIP.case("C3D10", 1)
    m = meshing.block("C3D10", (10, 1, 10), (25.0, 5.0, 1.0))
    assert m.nodes[case.probes["E"]] == pytest.approx((25.0, 5.0, 0.0))
    assert m.nodes[case.probes["shear"]] == pytest.approx((17.5, 5.0, 0.1))
