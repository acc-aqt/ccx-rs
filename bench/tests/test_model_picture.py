"""Model picture render plan (bench/model_picture.py): BC colour classes and lumped nodal loads
parsed from the benchmark decks, checked without rendering."""

import numpy as np
import pytest
from benchmarks import BENCHMARKS
from model_picture import BC_COLOURS, caption, model_size, parse_deck, render_plan


def plan_of(benchmark, level=2):
    return render_plan(BENCHMARKS[benchmark].case("C3D8", level).deck)


def test_cantilever_tip_loads_point_along_y_and_sum_to_p():
    plan = plan_of("cantilever")
    forces = np.array(list(plan.loads.values()))
    assert np.all(forces[:, 1] > 0)
    assert np.allclose(forces[:, [0, 2]], 0)
    assert forces[:, 1].sum() == pytest.approx(100.0)
    assert all(plan.points[n][0] == pytest.approx(5.0) for n in plan.loads)


def test_gravity_bar_grav_loads_point_down_x_and_sum_to_rho_g_v():
    plan = plan_of("gravity_bar")
    total = sum(plan.loads.values())
    assert total == pytest.approx([-7.85e-3 * 9810.0 * 4.0, 0, 0])
    assert len(plan.loads) == len(plan.points)


def test_lame_bore_pressure_pushes_radially_outward():
    plan = plan_of("lame")
    assert plan.loads
    for n, force in plan.loads.items():
        x, y, _ = plan.points[n]
        assert np.hypot(x, y) == pytest.approx(1.0)
        radial = np.array([x, y, 0.0]) / np.hypot(x, y)
        # a face's normal is radial at its centre: off by half a face angle (11.25 deg) at the ends
        assert np.dot(force, radial) / np.linalg.norm(force) > np.cos(np.radians(12))


def test_nafems_le1_negative_pressure_pulls_the_outer_edge_outward():
    plan = plan_of("nafems_le1")
    for n, force in plan.loads.items():
        x, y, _ = plan.points[n]
        assert (x / 3.25) ** 2 + (y / 2.75) ** 2 == pytest.approx(1.0)
        assert np.dot(force, [x, y, 0.0]) > 0


@pytest.mark.parametrize("benchmark", ["rotating_bar", "rotating_disk"])
def test_centrif_arrows_point_away_from_the_z_axis_and_grow_linearly_with_r(benchmark):
    plan = plan_of(benchmark)
    for n, force in plan.loads.items():
        x, y, _ = plan.points[n]
        assert force == pytest.approx([7.85e-3 * 1.0e4 * x, 7.85e-3 * 1.0e4 * y, 0.0])
    assert len(plan.loads) == len(plan.points)


def test_unknown_load_or_element_types_raise_a_clear_error():
    deck = BENCHMARKS["gravity_bar"].case("C3D8", 2).deck
    with pytest.raises(ValueError, match="NEWTON"):
        render_plan(deck.replace("EALL,GRAV,", "EALL,NEWTON,"))
    with pytest.raises(ValueError, match="C3D20R"):
        render_plan(BENCHMARKS["gravity_bar"].case("C3D20R", 2).deck)


def test_bc_classes_follow_the_constrained_dofs():
    # nafems_le1 level 2: 3 x 5 x 2 nodes; ux = 0 on x = 0, uy = 0 on y = 0, uz = 0 on z = 0
    plan = plan_of("nafems_le1")
    counts = {label: len(nodes) for label, nodes in plan.bc_classes.items()}
    assert counts == {"x": 3, "y": 3, "z": 9, "xz": 3, "yz": 3}
    assert all(plan.points[n][0] < 1e-9 for n in plan.bc_classes["x"])
    assert all(plan.points[n][1] == 0 for n in plan.bc_classes["y"])


def test_nodes_of_an_equation_are_marked_as_coupled():
    # lame_sphere level 2: 3 x 3 x 3 nodes; the faces x = z and y = z carry 9 nodes each and
    # share the 3 of the edge x = y = z
    plan = plan_of("lame_sphere")
    assert len(plan.equation_nodes) == 9 + 9 - 3
    for n in plan.equation_nodes:
        x, y, z = plan.points[n]
        assert x == pytest.approx(z) or y == pytest.approx(z)
    assert plan_of("lame").equation_nodes == []


def test_equation_terms_continue_over_data_lines():
    deck = parse_deck("*EQUATION\n4\n12,3,0.5,100,3,-1.,11,1,0.25\n9,3,0.5\n2\n7,1,1.,8,1,-1.\n")
    assert deck.equation_nodes == [7, 8, 9, 11, 12, 100]


def test_cantilever_root_is_fully_clamped():
    plan = plan_of("cantilever")
    assert set(plan.bc_classes) == {"xyz"}
    assert len(plan.bc_classes["xyz"]) == 3 * 3
    assert all(plan.points[n][0] == 0 for n in plan.bc_classes["xyz"])


def test_lame_boundary_sets_expand_to_their_nodes():
    # one element layer: every x = 0 or y = 0 node also lies on a z face
    plan = plan_of("lame")
    assert {label: len(nodes) for label, nodes in plan.bc_classes.items()} == {
        "z": len(plan.bc_classes["z"]),
        "xz": 2 * 3,
        "yz": 2 * 3,
    }
    assert all(plan.points[n][0] < 1e-9 for n in plan.bc_classes["xz"])
    assert all(abs(plan.points[n][1]) < 1e-9 for n in plan.bc_classes["yz"])


def test_caption_names_the_mesh_and_the_body_loads_in_words():
    gravity = BENCHMARKS["gravity_bar"].case("C3D8", 2)  # 9 x 3 x 3 nodes, 8 x 2 x 2 elements
    assert (
        caption(gravity) == "C3D8, level 2, 81 nodes, 32 elements, 243 DOF; gravity 9810 along -x"
    )
    rotating = BENCHMARKS["rotating_disk"].case("C3D8", 2)
    assert caption(rotating).endswith("; rotation omega^2 = 10000 about the z axis")
    assert caption(BENCHMARKS["lame"].case("C3D8", 2)).endswith("DOF")


def test_load_direction_is_set_only_when_all_loads_are_parallel():
    # an isometric picture turns this direction down the page
    assert plan_of("cantilever").load_direction == pytest.approx([0, 1, 0])
    assert plan_of("gravity_bar").load_direction == pytest.approx([-1, 0, 0])
    assert plan_of("nafems_le10").load_direction == pytest.approx([0, 0, -1])
    assert plan_of("rotating_bar").load_direction is None


def test_rotational_boundary_dofs_raise_a_clear_error_naming_the_node_and_dofs():
    deck = BENCHMARKS["cantilever"].case("C3D8", 2).deck  # node 1 is clamped in DOFs 1-3
    with pytest.raises(ValueError, match=r"node 1 .*DOFs \[1, 2, 3, 4, 5, 6\]"):
        render_plan(deck.replace("*BOUNDARY\n", "*BOUNDARY\n1,4,6\n", 1))


def test_bc_colours_follow_the_direction_scheme():
    assert [BC_COLOURS[label][0] for label in ("x", "y", "z", "xyz")] == [
        "red",
        "green",
        "blue",
        "magenta",
    ]


def test_model_size_is_the_largest_bounding_box_extent_of_the_deck_nodes():
    deck = parse_deck(BENCHMARKS["cantilever"].case("C3D8", 2).deck)  # 5 x 1 x 1 beam
    assert model_size(deck.nodes) == pytest.approx(5.0)


def test_a_deck_that_replaces_its_cload_in_every_step_has_one_load_set_per_step():
    plan = render_plan(BENCHMARKS["mh_straight_beam_trapezoidal"].case("C3D8", 1).deck)
    assert [sum(step.values()) for step in plan.load_steps] == [
        pytest.approx([1, 0, 0], abs=1e-9),
        pytest.approx([0, 1, 0], abs=1e-9),
        pytest.approx([0, 0, 1], abs=1e-9),
    ]
    assert plan.load_direction is None
    assert set(plan.bc_classes) == {"xyz"}


def test_a_deck_with_one_load_has_no_load_steps():
    assert plan_of("cantilever").load_steps == []
    assert render_plan(BENCHMARKS["cooks_membrane"].case("C3D8", 2).deck).load_steps == []
