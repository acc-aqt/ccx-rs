"""Benchmark media harness (bench/models.py): the media table covers the benchmark registry."""

import models
import pytest
from benchmarks import BENCHMARKS


def test_every_benchmark_has_media_a_picture_or_a_skip_reason():
    for name in BENCHMARKS:
        kinds = [name in table for table in (models.MEDIA, models.PICTURES, models.SKIPPED)]
        assert sum(kinds) == 1, name
    assert set(models.MEDIA) | set(models.PICTURES) | set(models.SKIPPED) <= set(BENCHMARKS)
    assert all(reason for reason in models.SKIPPED.values())


def test_media_level_is_the_second_coarsest_c3d8_level():
    for name, media in models.MEDIA.items():
        assert media.level == sorted(BENCHMARKS[name].levels("C3D8"))[1], name


@pytest.mark.parametrize(
    "benchmark", ["nafems_le1", "lame", "rotating_disk", "kirsch", "creep_cylinder"]
)
def test_plates_and_rings_are_viewed_from_the_top_in_both_cameras(benchmark):
    media = models.MEDIA[benchmark]
    assert media.view == "xy"  # PyVista, looking along -z
    assert media.cgx_camera[0] == "rot z"


@pytest.mark.parametrize(
    "benchmark",
    [
        "cantilever",
        "gravity_bar",
        "rotating_bar",
        "nafems_le10",
        "torsion",
        "lame_sphere",
        "plastic_sphere",
    ],
)
def test_solids_are_viewed_isometrically_in_both_cameras(benchmark):
    media = models.MEDIA[benchmark]
    assert media.view == "isometric"
    assert media.cgx_camera[0] != "rot z"


def test_media_case_is_the_c3d8_deck_of_the_media_level():
    case = models.media_case("lame")
    assert case.level == 8
    assert case.deck == BENCHMARKS["lame"].case("C3D8", 8).deck


def test_deformation_factors_grow_from_zero_to_a_tenth_of_the_model_size_and_back():
    # largest displacement 0.002 on a 10 long model: 10% of the size is 1.0, so the peak is 500
    factors = models.deformation_factors(max_displacement=0.002, model_size=10.0, frames=24)
    assert len(factors) == 24
    assert factors[0] == 0.0
    assert max(factors) == pytest.approx(500.0)
    assert factors.index(max(factors)) == 12
    assert factors[1:12] == sorted(factors[1:12])
    assert factors[12:] == sorted(factors[12:], reverse=True)


def test_deformation_label_states_the_peak_factor_and_what_it_scales_to():
    assert (
        models.deformation_label(max_displacement=0.002, model_size=10.0)
        == "deformation × 500 (largest displacement 10% of model size)"
    )
    # three significant digits with thousands separators, never 8.13e+04
    assert models.deformation_label(1.23e-5, 10.0).startswith("deformation × 81,300 (")
    assert models.deformation_label(4.0e-7, 10.0).startswith("deformation × 2,500,000 (")
    assert models.deformation_label(0.4, 10.0).startswith("deformation × 2.5 (")


def test_deformation_script_frames_the_von_mises_plot_with_the_benchmark_camera_and_quits():
    camera = models.MEDIA["lame"].cgx_camera
    script = models.deformation_script(camera, [0.0, 250.0, 500.0], mises_max=3000.0)
    lines = script.splitlines()
    assert lines[0] == "read job.frd"
    assert "ds 2 e 7" in lines  # von Mises of the STRESS dataset
    assert ["rot z", "frame"] == lines[lines.index("rot z") : lines.index("rot z") + 2]
    assert "min 0 i l" in lines and "max 3000 i l" in lines  # range fixed for every frame
    # absolute displacement factors: `scal d` multiplies the current one and resets on 0
    assert [line for line in lines if line.startswith(("anim tune", "scal d", "hcpy"))] == [
        "anim tune 0",
        "hcpy png frame_00",
        "anim tune 250",
        "hcpy png frame_01",
        "anim tune 500",
        "hcpy png frame_02",
    ]
    assert lines[-1] == "quit"
    assert "movi" not in script


def _accuracy_row(benchmark, level, dof, quantity, error, element="C3D8"):
    """One row of accuracy.csv as report.py reads it (csv.DictReader: every value a string)."""
    return {
        "benchmark": benchmark,
        "element": element,
        "level": str(level),
        "dof": str(dof),
        "quantity": quantity,
        "error_ccx_rs": repr(error),
    }


CANTILEVER_ROWS = [
    _accuracy_row("cantilever", 2, 297, "root_stress", 0.15557666666666667),
    _accuracy_row("cantilever", 2, 297, "tip_deflection", -0.11050439453125004),
    _accuracy_row("cantilever", 4, 1575, "tip_deflection", 0.030217949218749932),
    _accuracy_row("cantilever", 8, 9963, "tip_deflection", -0.007737695312500003),
    _accuracy_row("cantilever", 16, 70227, "tip_deflection", -0.0019462890625001304),
    _accuracy_row("cantilever", 2, 297, "tip_deflection", 0.5, element="C3D20"),
    _accuracy_row("gravity_bar", 2, 243, "tip_displacement", -0.0027),
]


def test_refinement_labels_carry_level_dof_and_the_first_quantity_error_per_c3d8_level():
    labels = models.refinement_labels("cantilever", CANTILEVER_ROWS)
    assert labels == {
        2: "level 2 · 297 DOF · tip_deflection error -11.1%",
        4: "level 4 · 1575 DOF · tip_deflection error +3.02%",
        8: "level 8 · 9963 DOF · tip_deflection error -0.774%",
        16: "level 16 · 70227 DOF · tip_deflection error -0.195%",
    }


def test_refinement_scripts_draw_element_edges_up_to_about_20k_elements():
    solved = {
        4: models.SolvedLevel(elements=320, mises_max=2834.0),
        16: models.SolvedLevel(elements=20000, mises_max=2975.0),
        32: models.SolvedLevel(elements=20001, mises_max=2990.0),
    }
    scripts = models.refinement_scripts(models.ISOMETRIC, solved)
    assert {level: "view elem" in s.splitlines() for level, s in scripts.items()} == {
        4: True,
        16: True,
        32: False,
    }


def test_refinement_scripts_fix_the_colour_range_from_the_finest_level_and_quit():
    # the coarse level peaks higher; every frame still uses the finest level's 2975 -> 3000
    solved = {
        2: models.SolvedLevel(elements=40, mises_max=3400.0),
        8: models.SolvedLevel(elements=2560, mises_max=2975.0),
    }
    for script in models.refinement_scripts(models.TOP, solved).values():
        lines = script.splitlines()
        assert lines[0] == "read job.frd"
        assert "ds 2 e 7" in lines
        assert ["rot z", "frame"] == lines[lines.index("rot z") : lines.index("rot z") + 2]
        assert "min 0 i l" in lines and "max 3000 i l" in lines
        assert "view disp" not in lines  # undeformed
        assert lines[-2:] == ["hcpy png frame", "quit"]


def test_refinement_labels_of_a_benchmark_without_accuracy_rows_name_it_and_the_rerun():
    with pytest.raises(ValueError, match=r"rotating_disk.*--rerun accuracy"):
        models.refinement_labels("rotating_disk", CANTILEVER_ROWS)


def test_render_all_checks_every_benchmarks_accuracy_rows_before_rendering_anything(tmp_path):
    plots = tmp_path / "plots"
    with pytest.raises(ValueError, match=r"gravity_bar.*--rerun accuracy"):
        models.render_all(plots, CANTILEVER_ROWS, cgx=tmp_path / "no-cgx")
    assert not plots.exists() or not any(plots.iterdir())


def test_refinement_labels_of_an_incomplete_series_name_the_missing_levels():
    with pytest.raises(ValueError, match=r"gravity_bar.*\[4, 8, 16\].*--rerun accuracy"):
        models.refinement_labels("gravity_bar", CANTILEVER_ROWS)


@pytest.fixture
def x_tools(tmp_path, monkeypatch):
    """A cgx stand-in and an empty X11 bin folder; returns a function that installs a fake
    xdpyinfo exiting 1 for `-display <dead>` and 0 otherwise."""
    cgx = tmp_path / "cgx"
    cgx.write_text("#!/bin/sh\n")
    cgx.chmod(0o755)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    monkeypatch.setenv("PATH", f"{bin_dir}:/usr/bin:/bin")
    monkeypatch.setattr("cgx.X11_BIN", str(tmp_path / "no-x11"))

    def install_xdpyinfo(dead):
        script = bin_dir / "xdpyinfo"
        script.write_text(f'#!/bin/sh\n[ "$1 $2" = "-display {dead}" ] && exit 1\nexit 0\n')
        script.chmod(0o755)

    return cgx, install_xdpyinfo


def display_entries(missing):
    return [entry for entry in missing if "display" in entry]


def test_missing_tools_names_a_display_no_x_server_answers_on(x_tools, monkeypatch):
    cgx, install_xdpyinfo = x_tools
    install_xdpyinfo(dead=":99")
    monkeypatch.setenv("DISPLAY", ":99")
    [entry] = display_entries(models.missing_tools(cgx))
    assert ":99" in entry and "open -a XQuartz" in entry


def test_missing_tools_accepts_a_display_an_x_server_answers_on(x_tools, monkeypatch):
    cgx, install_xdpyinfo = x_tools
    install_xdpyinfo(dead=":99")
    monkeypatch.setenv("DISPLAY", ":0")
    assert display_entries(models.missing_tools(cgx)) == []


def test_missing_tools_without_xdpyinfo_only_checks_that_display_is_set(x_tools, monkeypatch):
    cgx, _ = x_tools
    monkeypatch.setenv("DISPLAY", ":99")
    assert display_entries(models.missing_tools(cgx)) == []
    monkeypatch.setenv("DISPLAY", "")
    assert "DISPLAY is empty" in display_entries(models.missing_tools(cgx))[0]


def test_size_lines_list_each_media_file_and_warn_about_gifs_over_1_mb(tmp_path):
    (tmp_path / "model_cantilever.png").write_bytes(b"x" * 250_000)
    (tmp_path / "deform_cantilever.gif").write_bytes(b"x" * 1_500_000)
    (tmp_path / "refine_cantilever.gif").write_bytes(b"x" * 800_000)
    lines = models.size_lines(tmp_path, ["cantilever"])
    assert lines == [
        "model_cantilever.png  250 kB",
        "deform_cantilever.gif  1500 kB  warning: GIF over 1 MB",
        "refine_cantilever.gif  800 kB",
    ]


def test_roll_up_turns_count_the_rotating_steps_and_repeat_where_a_step_holds():
    deck = BENCHMARKS["cantilever_circle"].case("C3D20R", 1).deck
    turns = models.roll_up_turns(deck, rotating_steps=24)
    assert len(turns) == 27
    assert turns[:7] == pytest.approx([1 / 24, 2 / 24, 3 / 24, 4 / 24, 5 / 24, 0.25, 0.25])
    assert turns[12:14] == [0.5, 0.5]
    assert turns[-2:] == [1.0, 1.0]
    assert turns == sorted(turns)


def test_roll_up_deck_writes_displacements_and_stresses_at_the_end_of_every_step():
    deck = models.with_file_output("*STEP\n*STATIC\n*END STEP\n*STEP\n*STATIC\n*END STEP\n")
    step = "*STEP\n*STATIC\n*NODE FILE,FREQUENCY=1000\nU\n*EL FILE,FREQUENCY=1000\nS\n*END STEP\n"
    assert deck == 2 * step


def test_roll_up_script_shows_every_step_at_true_scale_on_one_colour_range():
    lines = models.roll_up_script(("rot z", "frame"), [2, 5, 8], mises_max=6600.0).splitlines()
    assert lines[0] == "read job.frd" and lines[-1] == "quit"
    assert "min 0 i l" in lines and "max 6600 i l" in lines
    start = lines.index("view disp")
    assert lines[start + 1 : -1] == [
        "anim tune 0",
        "hcpy png frame_00",
        "anim tune 1",
        "ds 2 e 7",
        "hcpy png frame_01",
        "ds 5 e 7",
        "hcpy png frame_02",
        "ds 8 e 7",
        "hcpy png frame_03",
    ]


def test_reported_series_get_a_model_picture_only():
    # no criteria: a deformation scaled to the model size would hide how stiff the mesh is
    reported = {name for name, b in BENCHMARKS.items() if b.finest_limit is None}
    # as mh_cylinder_nu49 and cooks_membrane
    same_model = {"mh_cylinder_nu499", "mh_cylinder_nu4999", "cooks_membrane_plane_stress"}
    structural = {"pinched_cylinder", "scordelis_lo_roof", "cantilever_beam"}
    assert set(models.PICTURES) == reported - same_model - structural
    assert same_model | structural <= set(models.SKIPPED)
    for name, picture in models.PICTURES.items():
        assert picture.level in BENCHMARKS[name].levels("C3D8"), name
        assert models.media_files(name) == {f"model_{name}.png": f"model of {name}"}


def test_picture_case_is_the_c3d8_deck_of_the_picture_level():
    case = models.media_case("cooks_membrane")
    assert case.deck == BENCHMARKS["cooks_membrane"].case("C3D8", 4).deck


def test_the_roll_up_is_the_only_medium_of_cantilever_circle():
    assert models.media_files("cantilever_circle") == {
        "model_cantilever_circle.png": "model of cantilever_circle",
        "deform_cantilever_circle.gif": "deformation of cantilever_circle",
    }
    assert "deform_elastica_cantilever.gif" not in models.media_files("elastica_cantilever")
