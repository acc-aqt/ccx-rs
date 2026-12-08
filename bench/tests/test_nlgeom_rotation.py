"""The NLGEOM rotation cases (bench/benchmarks.py): the block in rigid-body rotation and the
cantilever bent into a circle. Closed forms checked against independent derivations, the
prescribed displacements and the extraction."""

import math

import mesh as meshing
import pytest
from benchmarks import BENCHMARKS, RIGID_ROTATION_AXIS, rigid_rotation, rotate_about_axis
from outputs import Block

CIRCLE = BENCHMARKS["cantilever_circle"]
LENGTH, EI = 10.0, 210000.0 * 0.1**4 / 12


def steps(deck):
    """The lines of each step of `deck`."""
    return [part.splitlines() for part in deck.split("*STEP,NLGEOM\n")[1:]]


def boundary(step):
    """{(node, dof): value} of the *BOUNDARY card of a step."""
    start = step.index("*BOUNDARY") + 1
    end = next(i for i in range(start, len(step)) if step[i].startswith("*"))
    values = {}
    for line in step[start:end]:
        node, dof, _, value = line.split(",")
        values[(int(node), int(dof))] = float(value)
    return values


def test_rotation_keeps_lengths_and_the_axis_and_turns_by_the_angle():
    p, q = (0.3, -1.2, 0.7), (2.0, 0.5, -0.4)
    for angle in (0.4, math.pi, 4.0):
        rp, rq = (rotate_about_axis(v, RIGID_ROTATION_AXIS, angle) for v in (p, q))
        assert math.dist(rp, rq) == pytest.approx(math.dist(p, q), rel=1e-14)
        along = rotate_about_axis(RIGID_ROTATION_AXIS, RIGID_ROTATION_AXIS, angle)
        assert along == pytest.approx(RIGID_ROTATION_AXIS, rel=1e-14)
    # a quarter turn about z takes x to y
    assert rotate_about_axis((1.0, 0.0, 0.0), (0.0, 0.0, 1.0), math.pi / 2) == pytest.approx(
        (0.0, 1.0, 0.0), abs=1e-15
    )
    assert math.hypot(*RIGID_ROTATION_AXIS) == pytest.approx(1.0, rel=1e-15)


@pytest.mark.parametrize("kind", meshing.ELEMENT_TYPES)
def test_rigid_rotation_turns_the_held_face_by_ten_degrees_a_step_and_then_holds_it(kind):
    case = rigid_rotation(kind)
    m = meshing.block(kind, (2, 2, 2), (2.0, 1.0, 1.0))
    held = {n for n, (x, _, _) in m.nodes.items() if abs(x) < 1e-12}
    parts = steps(case.deck)
    assert len(parts) == 25
    for number, step in enumerate(parts, 1):
        values = boundary(step)
        assert {node for node, _ in values} == held
        angle = math.radians(10.0 * min(number, 24))
        for n in held:
            to = rotate_about_axis(m.nodes[n], RIGID_ROTATION_AXIS, angle)
            moved = [values[(n, dof)] for dof in (1, 2, 3)]
            assert moved == pytest.approx(
                [t - x for t, x in zip(to, m.nodes[n], strict=True)], abs=1e-11
            )
    assert boundary(parts[24]) == boundary(parts[23])


def test_circle_arc_has_unit_speed_and_the_curvature_of_the_moment():
    # Bernoulli-Euler: M = E I kappa. A curve with tangent angle kappa s from the origin.
    kappa, h = 0.37, 1e-4
    for s in (0.5, 3.0, 9.0):
        before, at, after = (CIRCLE.arc(t, kappa) for t in (s - h, s, s + h))
        tangent = [(a - b) / (2 * h) for a, b in zip(after, before, strict=True)]
        assert tangent == pytest.approx([math.cos(kappa * s), math.sin(kappa * s)], abs=1e-8)
        bend = [(a - 2 * c + b) / h**2 for a, c, b in zip(after, at, before, strict=True)]
        assert math.hypot(*bend) == pytest.approx(kappa, rel=1e-6)
    assert CIRCLE.arc(0.0, kappa) == (0.0, 0.0)


def test_circle_exact_values_are_those_of_a_quarter_a_half_and_a_full_circle():
    exact = CIRCLE.exact()
    # the full circle has the circumference L: radius L / (2 pi), M = 2 pi E I / L
    assert exact["moment_full"] == pytest.approx(2 * math.pi * EI / LENGTH, rel=1e-12)
    assert exact["moment_half"] == pytest.approx(exact["moment_full"] / 2, rel=1e-12)
    assert exact["moment_quarter"] == pytest.approx(exact["moment_full"] / 4, rel=1e-12)
    # mid span is opposite the root on the full circle: one diameter away
    assert exact["mid_deflection_full"] == pytest.approx(LENGTH / math.pi, rel=1e-12)
    # on the half circle (radius L / pi) it is a quarter of a turn from the root
    assert exact["mid_deflection_half"] == pytest.approx(LENGTH / math.pi, rel=1e-12)
    # on the quarter circle (radius 2 L / pi) it is 45 degrees from the root
    radius = 2 * LENGTH / math.pi
    assert exact["mid_deflection_quarter"] == pytest.approx(
        radius * (1 - math.sqrt(0.5)), rel=1e-12
    )


def test_circle_runs_the_quadratic_elements_only():
    assert [CIRCLE.levels(kind) for kind in ("C3D8", "C3D8R", "C3D4", "C3D6")] == [[]] * 4
    assert [CIRCLE.levels(kind) for kind in ("C3D20", "C3D20R", "C3D15")] == [[1, 2, 4]] * 3
    assert CIRCLE.levels("C3D10") == [2, 4]


@pytest.mark.parametrize("kind", ["C3D20", "C3D20R", "C3D10", "C3D15"])
def test_circle_end_face_is_turned_to_its_place_on_the_arc_and_held_where_measured(kind):
    case = CIRCLE.case(kind, 2)
    m = meshing.block(kind, (40, 2, 2), (10.0, 0.1, 0.1), origin=(0.0, -0.05, -0.05))
    end = {n for n, (x, _, _) in m.nodes.items() if abs(x - 10.0) < 1e-12}
    assert "*BOUNDARY\nROOT,1,3\n" in case.deck
    parts = steps(case.deck)
    # 24 steps of 15 degrees; the quarter, the half and the full circle are each held once
    assert len(parts) == 27
    assert case.probes["measured"] == {"quarter": 6, "half": 13, "full": 26}
    assert all({node for node, _ in boundary(step)} == end for step in parts)
    for held in (6, 13, 26):
        assert boundary(parts[held]) == boundary(parts[held - 1])
    half, full = boundary(parts[13]), boundary(parts[26])
    for n in end:
        _, y, _ = m.nodes[n]
        # half circle: the face is at the top of a circle of diameter 2 L / pi, upside down
        assert [half[(n, dof)] for dof in (1, 2, 3)] == pytest.approx(
            [-10.0, 20.0 / math.pi - 2 * y, 0.0], abs=1e-10
        )
        # full circle: the face is back on the root
        assert [full[(n, dof)] for dof in (1, 2, 3)] == pytest.approx([-10.0, 0.0, 0.0], abs=1e-10)


def test_circle_extract_takes_the_moment_of_the_root_reactions_and_the_mid_span_deflection():
    case = CIRCLE.case("C3D20R", 1)
    root, mid = case.probes["root"], case.probes["mid"]
    dat = []
    for step in range(27):
        forces = Block("forces (fx,fy,fz) for set ROOT")
        for n, y in sorted(root.items()):
            forces.ids.append((n,))
            forces.rows.append([(step + 1) * y, 7.0, 0.0])  # bending stress; fy does not count
        moved = Block("displacements (vx,vy,vz) for set MID", [(n,) for n in mid])
        moved.rows = [[1.0, 0.5 * step + i, 0.0] for i in range(len(mid))]
        dat += [moved, forces]
    values = CIRCLE.extract(case, dat, [])
    second_moment = sum(y * y for y in root.values())
    mean = (len(mid) - 1) / 2
    for name, step in (("quarter", 6), ("half", 13), ("full", 26)):
        assert values[f"moment_{name}"] == pytest.approx((step + 1) * second_moment)
        assert values[f"mid_deflection_{name}"] == pytest.approx(0.5 * step + mean)
