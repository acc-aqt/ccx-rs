"""Benchmark media harness (bench/models.py): the media table covers the benchmark registry."""

import models
import pytest
from benchmarks import BENCHMARKS


def test_every_benchmark_has_media_or_a_skip_reason():
    for name in BENCHMARKS:
        assert (name in models.MEDIA) != (name in models.SKIPPED), name
    assert set(models.MEDIA) | set(models.SKIPPED) <= set(BENCHMARKS)
    assert all(reason for reason in models.SKIPPED.values())


def test_media_level_is_the_second_coarsest_c3d8_level():
    for name, media in models.MEDIA.items():
        assert media.level == sorted(BENCHMARKS[name].levels("C3D8"))[1], name


def test_deformation_factors_grow_from_zero_to_a_tenth_of_the_model_size_and_back():
    # largest displacement 0.002 on a 10 long model: 10% of the size is 1.0, so the peak is 500
    factors = models.deformation_factors(max_displacement=0.002, model_size=10.0, frames=24)
    assert len(factors) == 24
    assert factors[0] == 0.0
    assert max(factors) == pytest.approx(500.0)
    assert factors.index(max(factors)) == 12
    assert factors[1:12] == sorted(factors[1:12])
    assert factors[12:] == sorted(factors[12:], reverse=True)


def test_deformation_script_frames_the_von_mises_plot_with_the_family_camera_and_quits():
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
