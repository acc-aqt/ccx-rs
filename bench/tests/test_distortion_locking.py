"""The distorted-mesh and locking cases (bench/benchmarks.py): the MacNeal-Harder beams and
thick cylinder and Cook's membrane. Reference values as printed in the papers, the meshes of
their figures, unit loads and the extraction."""

import math

import accuracy
import mesh as meshing
import pytest
from benchmarks import BENCHMARKS
from outputs import Block

STRAIGHT = {
    shape: BENCHMARKS[f"mh_straight_beam_{shape}"]
    for shape in ("rectangular", "trapezoidal", "parallelogram")
}
CURVED = BENCHMARKS["mh_curved_beam"]
TWISTED = BENCHMARKS["mh_twisted_beam"]
CYLINDERS = {
    0.49: BENCHMARKS["mh_cylinder_nu49"],
    0.499: BENCHMARKS["mh_cylinder_nu499"],
    0.4999: BENCHMARKS["mh_cylinder_nu4999"],
}
COOK = BENCHMARKS["cooks_membrane"]
COOK_PLANE_STRESS = BENCHMARKS["cooks_membrane_plane_stress"]
MACNEAL_HARDER = [*STRAIGHT.values(), CURVED, TWISTED, *CYLINDERS.values()]
REPORTED_ONLY = [*MACNEAL_HARDER, COOK, COOK_PLANE_STRESS]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def nset(deck, name):
    return [int(field) for line in card(deck, f"*NSET,NSET={name}") for field in line.split(",")]


def step_loads(deck):
    """Per step, the resultant (fx, fy, fz) of its *CLOAD card."""
    resultants = []
    for step in deck.split("*STEP\n")[1:]:
        total = [0.0, 0.0, 0.0]
        for line in card(step, "*CLOAD,OP=NEW"):
            _, dof, value = line.split(",")
            total[int(dof) - 1] += float(value)
        resultants.append(total)
    return resultants


def corner_nodes(mesh):
    """Coordinates of the corner nodes of a hexahedral mesh."""
    return {mesh.nodes[n] for element in mesh.elements for n in element[:8]}


@pytest.mark.parametrize("benchmark", REPORTED_ONLY, ids=lambda b: b.name)
def test_the_ratio_to_the_reference_is_reported_without_a_criterion(benchmark):
    assert benchmark.finest_limit is None
    assert benchmark.rate_criterion is False


@pytest.mark.parametrize("benchmark", MACNEAL_HARDER, ids=lambda b: b.name)
@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_macneal_harder_cases_run_on_the_one_mesh_of_the_paper(benchmark, kind):
    singular = kind == "C3D20R" and benchmark in STRAIGHT.values()
    assert benchmark.levels(kind) == ([] if singular else [1])


@pytest.mark.parametrize("shape", STRAIGHT)
def test_straight_beam_references_are_table_3_of_macneal_and_harder(shape):
    assert STRAIGHT[shape].exact() == {
        "extension": 3.0e-5,
        "in_plane_shear": 0.1081,
        "out_of_plane_shear": 0.4321,
    }


def test_straight_beam_references_follow_from_beam_theory():
    # L = 6, section 0.2 x 0.1, E = 1e7: P L / (E A) and P L^3 / (3 E I) without the shear part
    exact = STRAIGHT["rectangular"].exact()
    assert exact["extension"] == pytest.approx(6 / (1e7 * 0.02), rel=1e-12)
    assert exact["in_plane_shear"] == pytest.approx(216 / (3e7 * 0.1 * 0.2**3 / 12), rel=2e-3)
    assert exact["out_of_plane_shear"] == pytest.approx(216 / (3e7 * 0.2 * 0.1**3 / 12), rel=2e-3)


@pytest.mark.parametrize(
    "shape, top_shift",
    [
        ("rectangular", [0.0, 0.0, 0.0, 0.0, 0.0]),
        ("trapezoidal", [-0.1, 0.1, -0.1, 0.1, -0.1]),
        ("parallelogram", [0.1, 0.1, 0.1, 0.1, 0.1]),
    ],
)
def test_straight_beam_inner_element_boundaries_lean_by_45_degrees(shape, top_shift):
    # depth 0.2: an edge at 45 degrees moves the top fibre by 0.1 and the bottom one by -0.1
    corners = corner_nodes(STRAIGHT[shape].mesh("C3D8"))
    top = sorted({x for x, y, _ in corners if y == pytest.approx(0.1)})
    bottom = sorted({x for x, y, _ in corners if y == pytest.approx(-0.1)})
    stations = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    assert top == pytest.approx(
        [s + d for s, d in zip(stations, [0.0, *top_shift, 0.0], strict=True)]
    )
    assert bottom == pytest.approx(
        [s - d for s, d in zip(stations, [0.0, *top_shift, 0.0], strict=True)]
    )


@pytest.mark.parametrize("shape", STRAIGHT)
def test_straight_beam_has_six_cells_of_equal_volume_with_straight_edges(shape):
    m = STRAIGHT[shape].mesh("C3D20")
    assert len(m.elements) == 6
    for element in m.elements:
        xyz = [m.nodes[n] for n in element]
        # mean length of the cell = its volume / (0.2 * 0.1)
        assert sum(p[0] for p in xyz[1:3] + xyz[5:7]) / 4 - sum(
            p[0] for p in [xyz[0], xyz[3], xyz[4], xyz[7]]
        ) / 4 == pytest.approx(1.0)
        for midside, (a, b) in zip(xyz[8:], meshing.HEX20_EDGES, strict=True):
            assert midside == pytest.approx(
                [(p + q) / 2 for p, q in zip(xyz[a], xyz[b], strict=True)]
            )


@pytest.mark.parametrize("shape", STRAIGHT)
@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_straight_beam_has_one_step_per_unit_tip_load(shape, kind):
    case = STRAIGHT[shape].case(kind, 1)
    assert step_loads(case.deck) == [
        pytest.approx([1.0, 0.0, 0.0], abs=1e-9),
        pytest.approx([0.0, 1.0, 0.0], abs=1e-9),
        pytest.approx([0.0, 0.0, 1.0], abs=1e-9),
    ]
    assert "*BOUNDARY\nROOT,1,3\n" in case.deck


def test_tip_displacement_is_the_one_the_unit_load_works_on():
    # two tip nodes carrying 0.25 and 0.75 of each unit load: the displacement is their mean
    # weighted by the load, per step in the direction of that step's load
    beam = STRAIGHT["rectangular"]
    case = beam.case("C3D8", 1)
    case.probes["loads"] = {
        "extension": {7: (0.25, 0.0, 0.0), 9: (0.75, 0.0, 0.0)},
        "in_plane_shear": {7: (0.0, 0.25, 0.0), 9: (0.0, 0.75, 0.0)},
        "out_of_plane_shear": {7: (0.0, 0.0, 0.25), 9: (0.0, 0.0, 0.75)},
    }
    title = "displacements (vx,vy,vz) for set TIP"
    dat = [
        Block(title, ids=[(7,), (9,)], rows=[[4.0, 9.0, 9.0], [8.0, 9.0, 9.0]]),
        Block(title, ids=[(7,), (9,)], rows=[[9.0, 1.0, 9.0], [9.0, 2.0, 9.0]]),
        Block(title, ids=[(7,), (9,)], rows=[[9.0, 9.0, -4.0], [9.0, 9.0, 0.0]]),
    ]
    assert beam.extract(case, dat, None) == pytest.approx(
        {"extension": 7.0, "in_plane_shear": 1.75, "out_of_plane_shear": -1.0}
    )


def test_curved_beam_references_are_table_3_of_macneal_and_harder():
    assert CURVED.exact() == {"in_plane_shear": 0.08734, "out_of_plane_shear": 0.5022}


def test_curved_beam_in_plane_reference_is_close_to_the_thin_ring_formula():
    # quarter ring of mean radius 4.22 under a radial tip load: pi P R^3 / (4 E I)
    thin = math.pi * 4.22**3 / (4 * 1e7 * 0.1 * 0.2**3 / 12)
    assert CURVED.exact()["in_plane_shear"] == pytest.approx(thin, rel=0.02)


@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_curved_beam_is_a_quarter_ring_of_six_cells(kind):
    m = CURVED.mesh(kind)
    for x, y, z in m.nodes.values():
        assert 4.12 * math.cos(math.pi / 24) - 1e-12 <= math.hypot(x, y) <= 4.32 + 1e-12
        assert x >= -1e-12 and y >= -1e-12
        assert -1e-12 <= z <= 0.1 + 1e-12
    cells = 6 * {"hex": 1, "tet": 6, "wedge": 2}[meshing.FAMILY[kind]]
    assert len(m.elements) == cells


@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_curved_beam_is_fixed_at_one_end_and_loaded_radially_and_across_at_the_other(kind):
    case = CURVED.case(kind, 1)
    m = CURVED.mesh(kind)
    assert all(m.nodes[n][1] == pytest.approx(0.0, abs=1e-12) for n in nset(case.deck, "ROOT"))
    assert all(m.nodes[n][0] == pytest.approx(0.0, abs=1e-12) for n in nset(case.deck, "TIP"))
    # the tip section lies in the plane x = 0: radial there is y
    assert step_loads(case.deck) == [
        pytest.approx([0.0, 1.0, 0.0], abs=1e-9),
        pytest.approx([0.0, 0.0, 1.0], abs=1e-9),
    ]


def test_twisted_beam_references_are_table_3_of_macneal_and_harder():
    assert TWISTED.exact() == {"in_plane_shear": 0.005424, "out_of_plane_shear": 0.001754}


def test_twisted_beam_references_follow_from_the_theory_of_a_pretwisted_beam():
    # A load of fixed direction bends the section at x about both of its axes; with the angle
    # t = pi x / 2L of the section, the tip moves along the load by
    #   L^3 (c / E I_first + s / E I_second),  c = int (1 - u)^2 cos^2(pi u / 2) du = 1/6 + 1/pi^2,
    #   s = 1/3 - c,
    # where I_first is the second moment the load bends about at the root. The in-plane load
    # (along the width of the tip section) bends the root about its weak axis.
    weak, strong = 1.1 * 0.32**3 / 12, 0.32 * 1.1**3 / 12
    c = 1 / 6 + 1 / math.pi**2
    s = 1 / 3 - c
    exact = TWISTED.exact()
    assert exact["in_plane_shear"] == pytest.approx(
        12**3 / 29e6 * (c / weak + s / strong), rel=5e-3
    )
    assert exact["out_of_plane_shear"] == pytest.approx(
        12**3 / 29e6 * (c / strong + s / weak), rel=5e-3
    )


def test_twisted_beam_section_turns_by_90_degrees_from_root_to_tip():
    m = TWISTED.mesh("C3D8")
    assert len(m.elements) == 12 * 2

    def extent(x, axis):
        values = [p[axis] for p in m.nodes.values() if p[0] == pytest.approx(x)]
        return max(values) - min(values)

    assert (extent(0.0, 1), extent(0.0, 2)) == pytest.approx((1.1, 0.32))
    assert (extent(12.0, 1), extent(12.0, 2)) == pytest.approx((0.32, 1.1))


@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_twisted_beam_in_plane_load_is_along_the_width_of_the_tip_section(kind):
    case = TWISTED.case(kind, 1)
    assert step_loads(case.deck) == [
        pytest.approx([0.0, 0.0, 1.0], abs=1e-9),
        pytest.approx([0.0, 1.0, 0.0], abs=1e-9),
    ]


@pytest.mark.parametrize(
    "nu, printed", [(0.49, 5.0399e-3), (0.499, 5.0602e-3), (0.4999, 5.0623e-3)]
)
def test_cylinder_reference_is_the_lame_bore_displacement_printed_in_table_5(nu, printed):
    exact = CYLINDERS[nu].exact()
    assert list(exact) == ["bore_radial_displacement"]
    assert exact["bore_radial_displacement"] == pytest.approx(printed, rel=1e-4)
    # u(a) = (1 + nu) p a ((1 - 2 nu) a^2 + b^2) / (E (b^2 - a^2)), a = 3, b = 9, p = 1, E = 1000
    assert exact["bore_radial_displacement"] == pytest.approx(
        (1 + nu) * 3 * ((1 - 2 * nu) * 9 + 81) / (1000 * 72), rel=1e-12
    )


@pytest.mark.parametrize("nu", CYLINDERS)
def test_cylinder_mesh_is_figure_10_repeated_over_the_quarter(nu):
    m, thickness = CYLINDERS[nu].mesh("C3D8", 1)
    assert thickness == 1.0
    assert len(m.elements) == 5 * 9
    radii = sorted({round(math.hypot(x, y), 9) for x, y, _ in m.nodes.values()})
    assert radii == [3.0, 3.5, 4.2, 5.2, 6.75, 9.0]
    angles = sorted({round(math.degrees(math.atan2(y, x)), 9) for x, y, _ in m.nodes.values()})
    assert angles == pytest.approx([10.0 * i for i in range(10)])


@pytest.mark.parametrize("nu", CYLINDERS)
def test_cylinder_deck_has_the_material_and_unit_pressure_of_the_paper(nu):
    deck = CYLINDERS[nu].case("C3D20", 1).deck
    assert card(deck, "*ELASTIC") == [f"1000,{nu:g}"]
    assert all(line.endswith(",1") for line in card(deck, "*DLOAD"))
    assert "*BOUNDARY\nYSYM,2,2\nXSYM,1,1\nZFACES,3,3\n" in deck


def test_lame_series_keeps_its_mesh():
    m, thickness = BENCHMARKS["lame"].mesh("C3D8", 4)
    assert (len(m.elements), thickness) == (4 * 8, 0.25)


def test_cook_reference_is_the_converged_plane_stress_deflection():
    assert COOK.exact() == {"tip_deflection": 23.96}


@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_cook_runs_the_meshes_of_the_literature(kind):
    assert COOK.levels(kind) == [2, 4, 8, 16, 32]


def test_cook_mesh_is_the_tapered_panel_with_n_by_n_cells_in_half_the_thickness():
    m = COOK.mesh("C3D8", 2)
    assert len(m.elements) == 4
    plan = {(round(x, 9), round(y, 9)) for x, y, _ in m.nodes.values()}
    assert {(0.0, 0.0), (48.0, 44.0), (48.0, 60.0), (0.0, 44.0)} <= plan
    assert (24.0, 37.0) in plan  # centre of the panel: mean of the four corners
    assert {z for _, _, z in m.nodes.values()} == {0.0, 0.5}


@pytest.mark.parametrize("kind", meshing.LOCKING_TYPES)
def test_cook_is_clamped_in_plane_on_x_0_and_sheared_by_half_the_unit_load(kind):
    # half the thickness of 1 above the mid-plane z = 0, which is held along z
    case = COOK.case(kind, 2)
    m = COOK.mesh(kind, 2)
    assert "*BOUNDARY\nCLAMP,1,2\nMIDPLANE,3,3\n" in case.deck
    assert all(m.nodes[n][0] == 0.0 for n in nset(case.deck, "CLAMP"))
    assert all(m.nodes[n][2] == 0.0 for n in nset(case.deck, "MIDPLANE"))
    total = sum(float(line.split(",")[2]) for line in card(case.deck, "*CLOAD"))
    assert all(line.split(",")[1] == "2" for line in card(case.deck, "*CLOAD"))
    assert total == pytest.approx(0.5, rel=1e-9)


def test_cook_deflection_is_the_mean_over_the_nodes_at_the_middle_of_the_loaded_edge():
    case = COOK.case("C3D8", 2)
    m = COOK.mesh("C3D8", 2)
    probes = nset(case.deck, "C")
    assert sorted(m.nodes[n] for n in probes) == [(48.0, 52.0, 0.0), (48.0, 52.0, 0.5)]
    dat = [
        Block(
            "displacements (vx,vy,vz) for set C",
            ids=[(n,) for n in probes],
            rows=[[1.0, 20.0, 0.0], [1.0, 24.0, 0.1]],
        )
    ]
    assert COOK.extract(case, dat, None) == {"tip_deflection": 22.0}


def test_the_locking_cases_alone_run_c3d8i():
    running = {name for name, b in BENCHMARKS.items() if "C3D8I" in b.element_types}
    assert running == {b.name for b in [*MACNEAL_HARDER, COOK]}


@pytest.mark.parametrize("kind", meshing.PLANE_STRESS_TYPES)
def test_plane_stress_cook_is_the_panel_at_z_0_under_the_whole_unit_load(kind):
    m = COOK_PLANE_STRESS.mesh(kind, 2)
    solid = COOK.mesh("C3D20", 2)
    mid_plane = {xyz for xyz in solid.nodes.values() if xyz[2] == 0.0}
    deck = COOK_PLANE_STRESS.case(kind, 2).deck
    assert all(z == 0.0 for _, _, z in m.nodes.values())
    if kind in ("CPS8", "CPS8R"):
        assert set(m.nodes.values()) == mid_plane
    assert card(deck, "*SOLID SECTION,ELSET=EALL,MATERIAL=MAT") == ["1"]
    assert card(deck, "*BOUNDARY") == ["CLAMP,1,2"]
    assert all(m.nodes[n][0] == 0.0 for n in nset(deck, "CLAMP"))
    assert [m.nodes[n] for n in nset(deck, "C")] == [(48.0, 52.0, 0.0)]


@pytest.mark.parametrize("kind", meshing.PLANE_STRESS_TYPES)
def test_plane_stress_cook_has_the_nodal_loads_of_a_uniform_shear(kind):
    m = COOK_PLANE_STRESS.mesh(kind, 2)
    loads = [line.split(",") for line in card(COOK_PLANE_STRESS.case(kind, 2).deck, "*CLOAD")]
    by_height = {m.nodes[int(n)][1]: float(value) for n, _, value in loads}
    assert all(m.nodes[int(n)][0] == 48.0 and dof == "2" for n, dof, _ in loads)
    # two edges of length 8 on x = 48, 44 <= y <= 60
    shares = (1 / 6, 4 / 6, 2 / 6, 4 / 6, 1 / 6) if kind in meshing.QUADRATIC else (1 / 2, 1, 1 / 2)
    expected = {44 + 16 * i / (len(shares) - 1): s / 2 for i, s in enumerate(shares)}
    assert by_height == pytest.approx(expected)


def summary_row(benchmark, errors):
    rows = [
        {
            "benchmark": benchmark,
            "element": "C3D8",
            "level": level,
            "h": 1.0 / level,
            "dof": 100 * level,
            "quantity": next(iter(BENCHMARKS[benchmark].quantities)),
            "error_ccx_rs": error,
            "error_ccx": error,
            "gate_ratio": "0",
            "outputs_agree": True,
        }
        for level, error in enumerate(errors, 1)
    ]
    return accuracy.summarize(rows)[0]


def test_a_case_without_criteria_is_not_judged_by_its_error():
    row = summary_row("mh_straight_beam_trapezoidal", [-0.9])
    assert (row["rate_ok"], row["finest_ok"], row["finest_limit"]) == (True, True, "")
    assert row["observed_rate"] == "-"  # one mesh: no rate, and not "exact"


def test_one_level_within_print_precision_is_still_called_exact():
    assert summary_row("mh_straight_beam_rectangular", [1e-9])["observed_rate"] == "exact"
    assert summary_row("gravity_bar", [1e-3, 1e-9])["observed_rate"] == "exact"


def test_a_case_with_a_limit_is_still_judged_by_it():
    row = summary_row("cantilever", [-0.5, -0.2])
    assert (row["finest_ok"], row["finest_limit"]) == (False, 0.01)
