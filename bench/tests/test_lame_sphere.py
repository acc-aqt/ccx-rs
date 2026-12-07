"""The thick sphere under internal pressure (bench/benchmarks.py): closed form, the mapped
sector, its symmetry constraints and the extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS, sphere_sector
from outputs import Block

SPHERE = BENCHMARKS["lame_sphere"]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def nset(deck, name):
    return [int(field) for line in card(deck, f"*NSET,NSET={name}") for field in line.split(",")]


def test_exact_values_are_the_lame_solution_at_the_bore():
    # a = 1, b = 2, p = 100: p a^3 / (b^3 - a^3) = 100 / 7.
    # sr(a) = 100/7 (1 - 8) = -p; st(a) = 100/7 (1 + 8/2) = 500/7;
    # u(a) = 100/7 (0.4 + 1.3 * 8/2) / 210000 = 80 / 210000.
    exact = SPHERE.exact()
    assert exact["bore_radial_stress"] == pytest.approx(-100.0, rel=1e-12)
    assert exact["bore_hoop_stress"] == pytest.approx(500 / 7, rel=1e-12)
    assert exact["bore_radial_displacement"] == pytest.approx(80 / 210000, rel=1e-12)


def test_displacement_is_the_hoop_strain_of_the_stress_field_times_the_radius():
    # u = r eps_theta = r (st (1 - nu) - nu sr) / E at any radius, here on the outer surface,
    # where sr = 0 and st = 100/7 * 1.5
    hoop = 100 / 7 * 1.5
    assert SPHERE.radial_displacement(2.0) == pytest.approx(2.0 * hoop * 0.7 / 210000, rel=1e-12)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_levels_are_those_of_a_three_dimensional_series(kind):
    expected = [2, 4, 8, 16] if kind in meshing.QUADRATIC else [4, 8, 16, 32]
    assert SPHERE.levels(kind) == expected


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_sector_is_one_twentyfourth_of_the_hollow_sphere_between_four_planes(kind):
    m = sphere_sector(kind, 2, 1.0, 2.0)
    for x, y, z in m.nodes.values():
        assert 1.0 - 1e-12 <= math.sqrt(x * x + y * y + z * z) <= 2.0 + 1e-12
        assert -1e-12 <= x <= z + 1e-12
        assert -1e-12 <= y <= z + 1e-12
    cells = 2**3 * {"hex": 1, "tet": 6, "wedge": 2}[meshing.FAMILY[kind]]
    assert len(m.elements) == cells


@pytest.mark.parametrize("kind", ["C3D8", "C3D4", "C3D6"])
def test_elements_keep_a_positive_volume_under_the_mapping(kind):
    m = sphere_sector(kind, 2, 1.0, 2.0)
    for element in m.elements:
        p = [m.nodes[n] for n in element]
        apex = {"hex": 4, "tet": 3, "wedge": 3}[meshing.FAMILY[kind]]
        assert meshing._signed_volume([p[0], p[1], p[2], p[apex]]) > 0


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_side_faces_are_held_by_boundaries_on_the_coordinate_planes_and_equations_on_the_oblique(
    kind,
):
    case = SPHERE.case(kind, 2)
    m = sphere_sector(kind, 2, 1.0, 2.0)
    assert card(case.deck, "*BOUNDARY") == ["XSYM,1,1", "YSYM,2,2"]
    assert all(abs(m.nodes[n][0]) < 1e-12 for n in nset(case.deck, "XSYM"))
    assert all(abs(m.nodes[n][1]) < 1e-12 for n in nset(case.deck, "YSYM"))

    lines = card(case.deck, "*EQUATION")
    assert lines[0::2] == ["2"] * (len(lines) // 2)
    coupled = {1: set(), 2: set()}
    for line in lines[1::2]:
        node, dof, first, other, other_dof, second = line.split(",")
        assert (node, other_dof, float(first), float(second)) == (other, "3", 1.0, -1.0)
        coupled[int(dof)].add(int(node))
    on_xz = {n for n, (x, _, z) in m.nodes.items() if abs(x - z) < 1e-12}
    on_yz = {n for n, (_, y, z) in m.nodes.items() if abs(y - z) < 1e-12}
    assert coupled == {1: on_xz, 2: on_yz}
    assert on_xz and on_yz


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_pressure_acts_on_every_bore_face_and_nowhere_else(kind):
    case = SPHERE.case(kind, 2)
    m = sphere_sector(kind, 2, 1.0, 2.0)
    table = {"hex": meshing.HEX_FACES, "tet": meshing.TET_FACES, "wedge": meshing.WEDGE_FACES}
    loaded = card(case.deck, "*DLOAD")
    for line in loaded:
        element, label, pressure = line.split(",")
        assert float(pressure) == 100.0
        local = table[meshing.FAMILY[kind]][int(label[1:]) - 1]
        corners = [m.elements[int(element) - 1][i] for i in local[: len(local) // 2]]
        assert all(math.hypot(*m.nodes[n]) == pytest.approx(1.0) for n in corners)
    # 2 x 2 cells on the bore: one quadrilateral each, or two triangles for tetrahedra
    assert len(loaded) == 4 * (2 if meshing.FAMILY[kind] == "tet" else 1)


def test_extract_reads_the_exact_field_back_as_the_exact_values():
    case = SPHERE.case("C3D8", 2)
    bore = case.probes["normals"]
    exact = SPHERE.exact()
    u, sr, st = (
        exact["bore_radial_displacement"],
        exact["bore_radial_stress"],
        exact["bore_hoop_stress"],
    )
    disp = Block("displacements (vx,vy,vz) for set BORE")
    stress = Block("step 1 STRESS")
    for n, normal in sorted(bore.items()):
        disp.ids.append((n,))
        disp.rows.append([u * c for c in normal])
        # s = st I + (sr - st) n n^T
        tensor = [
            [st * (i == j) + (sr - st) * normal[i] * normal[j] for j in range(3)] for i in range(3)
        ]
        stress.ids.append((n,))
        stress.rows.append(
            [tensor[0][0], tensor[1][1], tensor[2][2], tensor[0][1], tensor[1][2], tensor[2][0]]
        )
    values = SPHERE.extract(case, [disp], [stress])
    assert values == pytest.approx(exact, rel=1e-12)
