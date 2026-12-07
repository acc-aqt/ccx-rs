"""The plate with a hole and the twisted square bar (bench/benchmarks.py): closed forms checked
against independent derivations, loads, boundary conditions and extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS, _quarter_annulus
from outputs import Block

KIRSCH = BENCHMARKS["kirsch"]
TORSION = BENCHMARKS["torsion"]
G = 210000.0 / 2.6


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def test_kirsch_exact_values_are_three_times_and_minus_the_applied_stress():
    # u_r(a, 0) = S a (kappa + 1) 3 / (8 G), kappa = 3 - 4 nu = 1.8
    exact = KIRSCH.exact()
    assert exact["hoop_stress_at_90"] == pytest.approx(300.0, rel=1e-12)
    assert exact["hoop_stress_at_0"] == pytest.approx(-100.0, rel=1e-12)
    assert exact["radial_displacement_at_0"] == pytest.approx(100 * 2.8 * 3 / (8 * G), rel=1e-12)


def test_kirsch_stress_is_uniaxial_far_from_the_hole_and_leaves_the_hole_free():
    for theta in (0.0, 0.4, 1.2):
        sr, st, srt = KIRSCH.polar_stress(1e6, theta)
        c, s = math.cos(theta), math.sin(theta)
        assert sr * c * c + st * s * s - 2 * srt * c * s == pytest.approx(100.0, rel=1e-9)  # sxx
        assert sr * s * s + st * c * c + 2 * srt * c * s == pytest.approx(0.0, abs=1e-7)  # syy
        sr, _, srt = KIRSCH.polar_stress(1.0, theta)
        assert (sr, srt) == pytest.approx((0.0, 0.0), abs=1e-12)


@pytest.mark.parametrize(("r", "theta"), [(1.0, 0.3), (1.7, 1.1), (3.9, 0.6)])
def test_kirsch_displacements_have_the_plane_strain_strains_of_the_stress_field(r, theta):
    u, h = KIRSCH.polar_displacement, 1e-6
    sr, st, srt = KIRSCH.polar_stress(r, theta)
    du_dr = [(p - m) / (2 * h) for p, m in zip(u(r + h, theta), u(r - h, theta), strict=True)]
    du_dt = [(p - m) / (2 * h) for p, m in zip(u(r, theta + h), u(r, theta - h), strict=True)]
    ur, ut = u(r, theta)
    assert du_dr[0] == pytest.approx((sr - 0.3 * (sr + st)) / (2 * G), abs=1e-11)
    assert ur / r + du_dt[1] / r == pytest.approx((st - 0.3 * (sr + st)) / (2 * G), abs=1e-11)
    assert du_dt[0] / r + du_dr[1] - ut / r == pytest.approx(srt / G, abs=1e-11)


def test_kirsch_symmetry_planes_stay_plane():
    for r in (1.0, 2.5, 4.0):
        assert KIRSCH.polar_displacement(r, 0.0)[1] == 0.0
        assert KIRSCH.polar_displacement(r, math.pi / 2)[1] == pytest.approx(0.0, abs=1e-18)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_kirsch_outer_forces_balance_the_stress_on_the_symmetry_planes(kind):
    # x: the integral of sxx = st(r, 90 deg) over x = 0, from a = 1 to b = 4,
    #    S/2 (b - a + 1 - 1/b) + S/2 (b - a + 1 - 1/b^3) = 187.5 + 199.21875 per unit thickness;
    # y: that of syy = st(r, 0) over y = 0, S/2 (1 - 1/b) - S/2 (1 - 1/b^3) = -11.71875.
    level = 8
    case = KIRSCH.case(kind, level)
    m, thickness = _quarter_annulus(kind, level, 1.0, 4.0, graded=True)
    total = {1: 0.0, 2: 0.0}
    for line in card(case.deck, "*CLOAD"):
        node, dof, value = line.split(",")
        x, y, _ = m.nodes[int(node)]
        assert math.hypot(x, y) == pytest.approx(4.0)
        assert abs((x, y)[int(dof) - 1]) > 1e-9  # none on a held direction
        total[int(dof)] += float(value)
    # a force on a held direction is left out of the deck: the totals lack what the nodes on
    # the symmetry planes would carry, a share that falls with the level
    tolerance = 0.02 if kind in meshing.QUADRATIC else 0.05
    assert total[1] / thickness == pytest.approx(386.71875, rel=tolerance)
    assert total[2] / thickness == pytest.approx(-11.71875, abs=386.7 * tolerance)


def test_kirsch_radial_cells_grow_in_proportion_to_the_radius():
    m, thickness = _quarter_annulus("C3D8", 4, 1.0, 4.0, graded=True)
    radii = sorted({round(math.hypot(x, y), 9) for x, y, _ in m.nodes.values()})
    assert radii == pytest.approx([4 ** (i / 4) for i in range(5)])
    assert thickness == pytest.approx(0.75)


def test_kirsch_is_held_on_both_symmetry_planes_and_in_plane_strain_and_probes_the_hole():
    case = KIRSCH.case("C3D20", 4)
    m, _ = _quarter_annulus("C3D20", 4, 1.0, 4.0, graded=True)
    assert card(case.deck, "*BOUNDARY") == ["YSYM,2,2", "XSYM,1,1", "ZFACES,3,3"]
    assert m.nodes[case.probes["at_0"]] == pytest.approx((1.0, 0.0, 0.0))
    assert m.nodes[case.probes["at_90"]] == pytest.approx((0.0, 1.0, 0.0))
    assert card(case.deck, "*NSET,NSET=HOLE0") == [str(case.probes["at_0"])]


def test_kirsch_extract_reads_sxx_at_90_degrees_and_syy_and_ux_at_0():
    case = KIRSCH.case("C3D8", 4)
    disp = Block("displacements (vx,vy,vz) for set HOLE0", [(case.probes["at_0"],)], [[1.5, 0, 0]])
    stress = Block(
        "step 1 STRESS",
        [(case.probes["at_0"],), (case.probes["at_90"],)],
        [[1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [7.0, 8.0, 9.0, 10.0, 11.0, 12.0]],
    )
    assert KIRSCH.extract(case, [disp], [stress]) == {
        "hoop_stress_at_90": 7.0,
        "hoop_stress_at_0": 2.0,
        "radial_displacement_at_0": 1.5,
    }


def test_torsion_constants_are_those_of_the_square_section():
    # Timoshenko and Goodier tabulate k1 = 0.1406 and k = 0.675 for b/a = 1.
    exact = TORSION.exact()
    assert exact["torque"] / (G * 1e-3) == pytest.approx(0.1406, abs=5e-5)
    assert exact["max_shear_stress"] / (G * 1e-3) == pytest.approx(0.675, abs=5e-4)
    assert exact["torque"] / (G * 1e-3) == pytest.approx(0.140577, abs=5e-7)
    assert exact["max_shear_stress"] / (G * 1e-3) == pytest.approx(0.675314, abs=5e-7)


def test_torsion_constant_follows_from_the_double_sine_series_of_the_stress_function():
    # Prandtl's function of the unit square as a double sine series gives
    # J = 256/pi^6 sum over odd m, n of 1 / (m^2 n^2 (m^2 + n^2)).
    odd = range(1, 400, 2)
    series = 256 / math.pi**6 * sum(1 / (m * m * n * n * (m * m + n * n)) for m in odd for n in odd)
    assert TORSION.exact()["torque"] / (G * 1e-3) == pytest.approx(series, rel=1e-7)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_torsion_end_faces_get_the_saint_venant_rotation_and_warp_freely(kind):
    level = 4
    case = TORSION.case(kind, level)
    m = meshing.block(kind, (level, level, 1), (1.0, 1.0, 0.25), origin=(-0.5, -0.5, 0.0))
    lines = card(case.deck, "*BOUNDARY")
    assert lines[0] == "BOTTOM,1,2,0."
    centre, dof, _, value = lines[1].split(",")
    assert m.nodes[int(centre)] == pytest.approx((0.0, 0.0, 0.0))
    assert (dof, float(value)) == ("3", 0.0)
    prescribed = {}
    for line in lines[2:]:
        node, dof, _, value = line.split(",")
        prescribed[(int(node), int(dof))] = float(value)
    top = [n for n, (_, _, z) in m.nodes.items() if abs(z - 0.25) < 1e-12]
    assert set(prescribed) == {(n, dof) for n in top for dof in (1, 2)}
    for n in top:
        x, y, z = m.nodes[n]
        assert prescribed[(n, 1)] == pytest.approx(-1e-3 * z * y, abs=1e-15)
        assert prescribed[(n, 2)] == pytest.approx(1e-3 * z * x, abs=1e-15)


def test_torsion_extract_sums_the_moment_of_the_reactions_about_the_bar_axis():
    case = TORSION.case("C3D8", 4)
    top = case.probes["top"]
    forces = Block("forces (fx,fy,fz) for set TOP")
    for n, (x, y) in sorted(top.items()):
        forces.ids.append((n,))
        forces.rows.append([-2.0 * y, 2.0 * x, 5.0])  # a rotation field; fz does not count
    stress = Block("step 1 STRESS", [(case.probes["side"],)], [[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
    values = TORSION.extract(case, [forces], [stress])
    assert values["torque"] == pytest.approx(2.0 * sum(x * x + y * y for x, y in top.values()))
    assert values["max_shear_stress"] == 5.0
    assert meshing.block("C3D8", (4, 4, 1), (1.0, 1.0, 0.25), origin=(-0.5, -0.5, 0.0)).nodes[
        case.probes["side"]
    ] == pytest.approx((0.5, 0.0, 0.0))
