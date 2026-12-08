"""The benchmarks of the material laws (bench/benchmarks.py): each closed form against an
independent derivation, and the cards of the decks."""

import math

import mesh as meshing
import numpy as np
import pytest
from benchmarks import BENCHMARKS, LAST_INCREMENT, STRESS_BLOCK
from outputs import Block

SPHERE = BENCHMARKS["plastic_sphere"]
KINEMATIC = BENCHMARKS["cyclic_bar_kinematic"]
COMBINED = BENCHMARKS["cyclic_bar_combined"]
RELAXATION = BENCHMARKS["creep_relaxation"]
CYLINDER = BENCHMARKS["creep_cylinder"]
RUBBERS = [
    BENCHMARKS[name] for name in ("hyperelastic_neo_hooke", "hyperelastic_ogden", "hyperfoam")
]
SOIL = BENCHMARKS["mohr_coulomb_compression"]


def card(deck, header):
    """The data lines of the first card whose header line is `header`."""
    lines = deck.splitlines()
    start = lines.index(header) + 1
    end = next(i for i in range(start, len(lines)) if lines[i].startswith("*"))
    return lines[start:end]


def with_attributes(benchmark, **attributes):
    """A copy of the benchmark with other parameters."""
    return type("Variant", (type(benchmark),), attributes)()


def test_plastic_sphere_values_are_hills_solution_for_a_front_at_1_6():
    # a = 1, b = 2, c = 1.6, Y = 300: p = 600 (ln 1.6 + (1 - 0.512)/3) = 379.602,
    # u(b) = 0.7 * 300 * 4.096 / (210000 * 4), st(b) = 300 * 0.512, st(a) = Y - p.
    assert SPHERE.P == pytest.approx(379.602178, rel=1e-8)
    exact = SPHERE.exact()
    assert exact["outer_radial_displacement"] == pytest.approx(1.024e-3, rel=1e-12)
    assert exact["outer_hoop_stress"] == pytest.approx(153.6, rel=1e-12)
    assert exact["bore_hoop_stress"] == pytest.approx(-79.602178, rel=1e-8)


def test_plastic_sphere_pressure_lies_between_first_yield_and_collapse():
    first_yield = with_attributes(SPHERE, C=1.0).P
    collapse = with_attributes(SPHERE, C=2.0).P
    assert first_yield == pytest.approx(2 * 300 / 3 * (1 - 1 / 8), rel=1e-12)
    assert collapse == pytest.approx(2 * 300 * math.log(2), rel=1e-12)
    assert first_yield < SPHERE.P < collapse


def test_plastic_sphere_at_first_yield_is_the_lame_sphere_under_that_pressure():
    at_yield = with_attributes(SPHERE, C=1.0)
    lame = with_attributes(BENCHMARKS["lame_sphere"], P=at_yield.P)
    exact = at_yield.exact()
    assert exact["bore_hoop_stress"] == pytest.approx(lame.exact()["bore_hoop_stress"], rel=1e-12)
    assert exact["outer_radial_displacement"] == pytest.approx(
        lame.radial_displacement(2.0), rel=1e-12
    )
    # st(b) of Lame: C (1 + 1/2) with C = p a^3 / (b^3 - a^3)
    assert exact["outer_hoop_stress"] == pytest.approx(at_yield.P / 7 * 1.5, rel=1e-12)


def test_plastic_sphere_deck_is_the_lame_sphere_with_a_yield_stress_and_increments():
    plastic = SPHERE.case("C3D8", 4).deck.splitlines()
    lame = BENCHMARKS["lame_sphere"].case("C3D8", 4).deck.splitlines()
    assert card("\n".join(plastic), "*PLASTIC") == ["300,0."]
    assert card("\n".join(plastic), "*STEP,INC=1000") == []
    assert card("\n".join(plastic), "*STATIC") == ["0.1,1."]
    assert f"*EL FILE,{LAST_INCREMENT}" in plastic
    # nodes, elements, sets, supports and equations are those of the elastic sphere
    assert (
        plastic[1 : plastic.index("*PLASTIC")]
        == lame[1 : lame.index("*SOLID SECTION,ELSET=EALL,MATERIAL=MAT")]
    )
    pressures = {line.split(",")[2] for line in card("\n".join(plastic), "*DLOAD")}
    assert pressures == {f"{SPHERE.P:.12g}"}


def test_plastic_sphere_extract_reads_the_outer_surface_and_the_bore():
    case = SPHERE.case("C3D8", 4)
    disp, stress = Block("step 1 DISP"), Block("step 1 STRESS")
    surfaces = ((case.probes["outer"], 2.0e-3, 150.0), (case.probes["normals"], 5.0e-3, -80.0))
    for normals, u, st in surfaces:
        for n, normal in normals.items():
            disp.ids.append((n,))
            disp.rows.append([u * c for c in normal])
            # radial stress -10, hoop stress st: s = st I + (-10 - st) n n^T
            t = [
                [st * (i == j) + (-10 - st) * normal[i] * normal[j] for j in range(3)]
                for i in range(3)
            ]
            stress.ids.append((n,))
            stress.rows.append([t[0][0], t[1][1], t[2][2], t[0][1], t[1][2], t[2][0]])
    values = SPHERE.extract(case, [], [disp, stress])
    assert values == pytest.approx(
        {
            "outer_radial_displacement": 2.0e-3,
            "outer_hoop_stress": 150.0,
            "bore_hoop_stress": -80.0,
        },
        rel=1e-12,
    )


def integrate_cycle(bar, steps=200_000):
    """The stress at the end of each half cycle by explicit small steps of the rate equations
    of linear kinematic and isotropic hardening (elastic predictor, return to the surface)."""
    E, Hk, Hi = bar.E, bar.KINEMATIC_SLOPE, bar.ISOTROPIC_SLOPE
    stress = strain = plastic = accumulated = 0.0
    out = []
    for target in bar.strains():
        step = (target - strain) / steps
        for _ in range(steps):
            trial = stress + E * step
            over = abs(trial - Hk * plastic) - (bar.YIELD + Hi * accumulated)
            if over > 0:
                flow = over / (E + Hk + Hi)
                sign = math.copysign(1.0, trial - Hk * plastic)
                plastic += sign * flow
                accumulated += flow
                trial -= sign * E * flow
            stress = trial
        strain = target
        out.append(stress)
    return out


def test_kinematic_bar_yields_back_after_twice_the_yield_stress():
    # Et = E Hk / (E + Hk) = 210000 * 20000 / 230000; s = 200 + Et (0.003 - 200/210000)
    first = 200 + 210000 * 20000 / 230000 * (0.003 - 200 / 210000)
    exact = KINEMATIC.exact()
    assert exact["stress_at_first_reversal"] == pytest.approx(first, rel=1e-12)
    assert exact["stress_at_second_reversal"] == pytest.approx(-first, rel=1e-12)
    assert exact["stress_at_end"] == pytest.approx(first, rel=1e-12)


def test_isotropic_part_grows_the_stress_from_reversal_to_reversal():
    first, second, end = COMBINED.exact().values()
    assert first < -second < end


@pytest.mark.parametrize("bar", [KINEMATIC, COMBINED])
def test_cyclic_bar_closed_form_is_the_integral_of_the_rate_equations(bar):
    assert list(bar.exact().values()) == pytest.approx(integrate_cycle(bar), rel=1e-5)


def test_cyclic_bar_decks_prescribe_the_logarithmic_strain_in_three_nlgeom_steps():
    deck = KINEMATIC.case("C3D8", 1).deck
    assert deck.count("*STEP,NLGEOM,INC=1000") == 3
    moves = [line for line in deck.splitlines() if line.startswith("X1,1,1,")]
    assert [math.log1p(float(line.split(",")[3])) for line in moves] == pytest.approx(
        [0.003, -0.003, 0.003], rel=1e-10
    )
    assert card(deck, "*PLASTIC,HARDENING=KINEMATIC") == ["200,0.", "20200,1."]
    assert "*CYCLIC HARDENING" not in deck
    assert card(COMBINED.case("C3D8", 1).deck, "*CYCLIC HARDENING") == ["200,0.", "10200,1."]


def test_cyclic_bar_extract_takes_the_mean_stress_of_each_step():
    dat = [
        Block(STRESS_BLOCK, rows=[[s, 0, 0, 0, 0, 0], [s + 2, 0, 0, 0, 0, 0]])
        for s in (10, -20, 30)
    ]
    assert list(KINEMATIC.extract(None, dat, []).values()) == [11, -19, 31]


def test_relaxed_stress_is_the_integral_of_the_norton_law_at_fixed_strain():
    E, A, n = RELAXATION.E, RELAXATION.A, RELAXATION.N
    stress, steps = E * RELAXATION.STRAIN, 20_000
    h = RELAXATION.TIME / steps

    def rate(s):
        return -E * A * s**n

    for _ in range(steps):
        k1 = rate(stress)
        k2 = rate(stress + h / 2 * k1)
        k3 = rate(stress + h / 2 * k2)
        k4 = rate(stress + h * k3)
        stress += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    assert RELAXATION.exact()["relaxed_stress"] == pytest.approx(stress, rel=1e-10)
    assert stress == pytest.approx(0.49 * 210, rel=1e-3)


def test_relaxation_deck_is_one_visco_step_with_the_strain_applied_at_its_start():
    deck = RELAXATION.case("C3D8", 1).deck
    assert card(deck, "*CREEP") == ["1e-14,5,0."]
    assert card(deck, "*VISCO,CETOL=1e-08") == ["1e-06,1"]
    assert "X1,1,1,0.001" in deck.splitlines()
    assert "NLGEOM" not in deck


def test_creeping_cylinder_with_exponent_one_has_the_lame_stresses():
    linear = with_attributes(CYLINDER, N=1.0)
    lame = BENCHMARKS["lame"].exact()
    assert linear.exact()["bore_hoop_stress"] == pytest.approx(lame["bore_hoop_stress"], rel=1e-12)
    # Lame: st(b) = 2 A with A = p a^2 / (b^2 - a^2)
    assert linear.exact()["outer_hoop_stress"] == pytest.approx(2 * 100 / 3, rel=1e-12)


def test_creeping_cylinder_hoop_stress_carries_the_pressure_on_the_bore():
    # Equilibrium of half the cylinder: the hoop force of the wall balances p a.
    radii = np.linspace(CYLINDER.A_IN, CYLINDER.B_OUT, 20001)
    hoop = np.array([CYLINDER.stresses(r)[1] for r in radii])
    force = float(np.sum((hoop[1:] + hoop[:-1]) / 2 * np.diff(radii)))
    assert force == pytest.approx(CYLINDER.P * CYLINDER.A_IN, rel=1e-8)


def test_creep_redistributes_the_hoop_stress_from_the_bore_to_the_outer_surface():
    exact = CYLINDER.exact()
    assert exact["bore_hoop_stress"] == pytest.approx(65.1925, rel=1e-5)
    assert exact["outer_hoop_stress"] == pytest.approx(125.1925, rel=1e-5)
    assert exact["bore_stress_difference"] == pytest.approx(165.1925, rel=1e-5)


def test_creeping_cylinder_stresses_are_in_radial_equilibrium_and_meet_the_loads():
    # d sr / dr = (st - sr) / r, sr(a) = -p, sr(b) = 0
    assert CYLINDER.stresses(1.0)[0] == pytest.approx(-100.0, rel=1e-12)
    assert CYLINDER.stresses(2.0)[0] == pytest.approx(0.0, abs=1e-12)
    for r in (1.0, 1.3, 1.7, 2.0):
        h = 1e-6
        slope = (CYLINDER.stresses(r + h)[0] - CYLINDER.stresses(r - h)[0]) / (2 * h)
        sr, st = CYLINDER.stresses(r)
        assert slope == pytest.approx((st - sr) / r, rel=1e-7)


def test_creeping_cylinder_deck_is_the_lame_cylinder_in_a_visco_step():
    deck = CYLINDER.case("C3D20", 2).deck
    lame = BENCHMARKS["lame"].case("C3D20", 2).deck
    assert card(deck, "*CREEP") == ["1e-14,5,0."]
    assert card(deck, "*DLOAD") == card(lame, "*DLOAD")
    assert card(deck, "*BOUNDARY") == card(lame, "*BOUNDARY")
    assert "*STATIC" not in deck and "*STEP,INC=100000" in deck
    assert f"*NODE FILE,{LAST_INCREMENT}" in deck


def energy(rubber, stretches):
    """The strain energy of ccx's rubber.f in the principal stretches."""
    j = math.prod(stretches)
    if rubber.name == "hyperelastic_neo_hooke":
        first = sum(s * s for s in stretches) * j ** (-2 / 3)
        return rubber.C10 * (first - 3) + (j - 1) ** 2 / rubber.D1
    if rubber.name == "hyperelastic_ogden":
        powers = sum((s * j ** (-1 / 3)) ** rubber.ALPHA for s in stretches)
        return 2 * rubber.MU / rubber.ALPHA**2 * (powers - 3) + (j - 1) ** 2 / rubber.D1
    total = 0.0
    for mu, alpha, nu in rubber.TERMS:
        beta = nu / (1 - 2 * nu)
        powers = sum(s**alpha for s in stretches)
        total += 2 * mu / alpha**2 * (powers - 3 + (j ** (-alpha * beta) - 1) / beta)
    return total


def stresses_from_energy(rubber, stretches, h=1e-6):
    """Principal Cauchy stresses l_i / J dU/dl_i by central differences."""
    out = []
    for i in range(3):
        up, down = list(stretches), list(stretches)
        up[i] += h
        down[i] -= h
        slope = (energy(rubber, up) - energy(rubber, down)) / (2 * h)
        out.append(stretches[i] / math.prod(stretches) * slope)
    return out


@pytest.mark.parametrize("rubber", RUBBERS)
@pytest.mark.parametrize("stretches", [(1.3, 0.9, 1.1), (0.8, 1.0, 1.0), (1.0, 1.0, 1.0)])
def test_principal_stresses_are_the_derivatives_of_the_strain_energy(rubber, stretches):
    assert rubber.principal_stresses(stretches) == pytest.approx(
        stresses_from_energy(rubber, stretches), abs=1e-8
    )


@pytest.mark.parametrize("rubber", RUBBERS)
def test_simple_shear_stresses_are_the_principal_stresses_turned_into_the_axes_of_b(rubber):
    g = rubber.SHEAR
    b = np.array([[1 + g * g, g, 0.0], [g, 1.0, 0.0], [0.0, 0.0, 1.0]])
    squares, axes = np.linalg.eigh(b)
    principal = stresses_from_energy(rubber, [math.sqrt(s) for s in squares])
    sigma = sum(s * np.outer(axes[:, i], axes[:, i]) for i, s in enumerate(principal))
    exact = rubber.exact()
    assert exact["shear_stress"] == pytest.approx(sigma[0, 1], abs=1e-8)
    assert exact["shear_normal_stress"] == pytest.approx(sigma[0, 0], abs=1e-8)


@pytest.mark.parametrize("rubber", RUBBERS)
def test_confined_and_uniaxial_stresses_follow_from_the_strain_energy(rubber):
    exact = rubber.exact()
    confined = stresses_from_energy(rubber, [rubber.CONFINED_STRETCH, 1.0, 1.0])
    assert exact["confined_axial_stress"] == pytest.approx(confined[0], abs=1e-8)
    assert exact["confined_lateral_stress"] == pytest.approx(confined[1], abs=1e-8)
    lateral = rubber.lateral_stretch(rubber.UNIAXIAL_STRETCH)
    uniaxial = stresses_from_energy(rubber, [rubber.UNIAXIAL_STRETCH, lateral, lateral])
    assert uniaxial[1] == pytest.approx(0.0, abs=1e-8)
    assert exact["uniaxial_stress"] == pytest.approx(uniaxial[0], abs=1e-8)


def test_neo_hooke_in_simple_shear_has_the_textbook_stresses():
    # J = 1: s = 2 C10 dev(b); sxy = 2 C10 g, sxx = 2 C10 (g^2 - g^2/3)
    exact = RUBBERS[0].exact()
    assert exact["shear_stress"] == pytest.approx(2 * 0.5 * 0.4, rel=1e-12)
    assert exact["shear_normal_stress"] == pytest.approx(4 / 3 * 0.5 * 0.16, rel=1e-12)


def test_foam_contracts_less_across_the_pull_than_rubber():
    neo_hooke, _, foam = RUBBERS
    assert neo_hooke.lateral_stretch(1.25) < foam.lateral_stretch(1.25) < 1.0


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_three_cubes_are_sheared_confined_and_pulled(kind):
    rubber = RUBBERS[0]
    case = rubber.case(kind, 2)
    cube = meshing.block(kind, (2, 2, 2), (1.0, 1.0, 1.0))
    assert case.dof == 3 * 3 * len(cube.nodes)
    assert all(len(nodes) == len(cube.nodes) for nodes in case.probes.values())
    xyz = dict(zip(range(1, len(cube.nodes) + 1), cube.nodes.values(), strict=True))
    step = case.deck[case.deck.index("*STEP") :]
    moved = {}
    for line in card(step, "*BOUNDARY"):
        node, first, last, value = line.split(",")
        moved[node] = float(value)
        assert (first, last) == ("1", "1")
    # every node of cube 1 but its centre is moved along x by g y
    sheared = {n: g for n, g in moved.items() if n.isdigit()}
    interior = len(cube.nodes_where(lambda *p: all(1e-9 < c < 1 - 1e-9 for c in p)))
    assert len(sheared) == len(cube.nodes) - interior
    assert all(g == pytest.approx(0.4 * xyz[int(n)][1]) for n, g in sheared.items())
    assert moved["CX1"] == pytest.approx(-0.2)
    assert moved["UX1"] == pytest.approx(0.25)
    assert card(case.deck, "*BOUNDARY") == [
        "SHEARED,2,3",
        "CX0,1,1",
        "CY,2,2",
        "CZ,3,3",
        "UX0,1,1",
        "UY0,2,2",
        "UZ0,3,3",
    ]


def test_rubber_decks_name_their_law():
    assert card(RUBBERS[0].case("C3D8", 1).deck, "*HYPERELASTIC,NEO HOOKE") == ["0.5,0.2"]
    assert card(RUBBERS[1].case("C3D8", 1).deck, "*HYPERELASTIC,OGDEN,N=1") == ["1,3,0.2"]
    assert card(RUBBERS[2].case("C3D8", 1).deck, "*HYPERFOAM,N=2") == ["1,2,0.3,4,0.1,0.2"]


def test_rubber_extract_reads_each_cube():
    rubber = RUBBERS[0]
    case = rubber.case("C3D8", 1)
    stress = Block("step 1 STRESS")
    for offset, key in enumerate(("sheared", "confined", "uniaxial")):
        for n in case.probes[key]:
            stress.ids.append((n,))
            stress.rows.append([10 * offset + c for c in range(1, 7)])
    assert rubber.extract(case, [], [stress]) == {
        "shear_stress": 4,
        "shear_normal_stress": 1,
        "confined_axial_stress": 11,
        "confined_lateral_stress": 12,
        "uniaxial_stress": 21,
    }


def test_failure_stress_lies_on_the_mohr_coulomb_envelope():
    # Mohr's circle through s1 and s3 touches tau = c + s tan(phi):
    # (s1 - s3)/2 = (s1 + s3)/2 sin(phi) + c cos(phi), compression positive.
    s1, s3 = -SOIL.exact()["failure_axial_stress"], SOIL.CONFINING_STRESS
    phi = math.radians(SOIL.FRICTION_ANGLE)
    assert (s1 - s3) / 2 == pytest.approx(
        (s1 + s3) / 2 * math.sin(phi) + SOIL.COHESION * math.cos(phi), rel=1e-12
    )
    assert s1 == pytest.approx(300 + 20 * math.sqrt(3), rel=1e-12)


def test_lateral_strain_is_elastic_plus_the_dilation_of_the_plastic_shortening():
    # Plane strain, compression positive stresses s1 (x), s3 (y), nu (s1 + s3) (z).
    s1, s3, nu, E = 300 + 20 * math.sqrt(3), 100.0, 0.3, 50000.0
    sz = nu * (s1 + s3)
    elastic_x = -(s1 - nu * (s3 + sz)) / E
    elastic_y = -(s3 - nu * (s1 + sz)) / E
    plastic_x = -0.02 - elastic_x
    sine = math.sin(math.radians(10.0))
    # flow rule m s_y - s_x in tension-positive stresses: d ey = m d gamma, d ex = -d gamma
    plastic_y = -(1 + sine) / (1 - sine) * plastic_x
    assert SOIL.exact()["lateral_displacement"] == pytest.approx(elastic_y + plastic_y, rel=1e-12)


def test_without_dilation_the_plastic_flow_keeps_the_volume():
    no_dilation = with_attributes(SOIL, DILATION_ANGLE=0.0)
    s1, s3, nu, E = 300 + 20 * math.sqrt(3), 100.0, 0.3, 50000.0
    elastic_volume = -(1 - 2 * nu) * (1 + nu) * (s1 + s3) / E
    widening = no_dilation.exact()["lateral_displacement"]
    assert widening - 0.02 == pytest.approx(elastic_volume, rel=1e-12)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_soil_cube_is_confined_then_compressed_between_rigid_walls(kind):
    case = SOIL.case(kind, 2)
    deck = case.deck
    assert card(deck, "*MOHR COULOMB") == ["30,10"]
    assert card(deck, "*MOHR COULOMB HARDENING") == ["10,0.", "10,1."]
    assert card(deck, "*BOUNDARY") == ["X0,1,1", "Y0,2,2", "Z0,3,3", "Z1,3,3"]
    cube = meshing.block(kind, (2, 2, 2), (1.0, 1.0, 1.0))
    table = {"hex": meshing.HEX_FACES, "tet": meshing.TET_FACES, "wedge": meshing.WEDGE_FACES}
    loaded = card(deck, "*DLOAD")
    on_x = on_y = 0
    for line in loaded:
        element, label, pressure = line.split(",")
        assert float(pressure) == 100.0
        local = table[meshing.FAMILY[kind]][int(label[1:]) - 1]
        corners = [cube.nodes[cube.elements[int(element) - 1][i]] for i in local[: len(local) // 2]]
        on_x += all(abs(p[0] - 1) < 1e-9 for p in corners)
        on_y += all(abs(p[1] - 1) < 1e-9 for p in corners)
    assert on_x == on_y == len(loaded) // 2 > 0
    second = deck.split("*END STEP")[1].splitlines()
    assert second[second.index("*BOUNDARY") + 1 :] == ["X1,1,1,-0.02"]
    assert "NLGEOM" not in deck


@pytest.mark.parametrize("benchmark", [KINEMATIC, COMBINED, RELAXATION, *RUBBERS, SOIL])
def test_homogeneous_states_run_on_one_cell_and_on_eight(benchmark):
    for kind in meshing.ELEMENT_TYPES:
        expected = [2] if kind == "C3D20R" else [1, 2]
        assert benchmark.levels(kind) == expected


def test_material_law_benchmarks_judge_the_finest_mesh_only():
    laws = [SPHERE, KINEMATIC, COMBINED, RELAXATION, CYLINDER, *RUBBERS, SOIL]
    assert all(not law.rate_criterion for law in laws)
