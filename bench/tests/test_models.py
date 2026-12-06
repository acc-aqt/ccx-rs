"""Benchmark media harness (bench/models.py): the media table covers the benchmark registry."""

import models
from benchmarks import BENCHMARKS


def test_every_benchmark_has_media_or_a_skip_reason():
    for name in BENCHMARKS:
        assert (name in models.MEDIA) != (name in models.SKIPPED), name
    assert set(models.MEDIA) | set(models.SKIPPED) <= set(BENCHMARKS)
    assert all(reason for reason in models.SKIPPED.values())


def test_media_level_is_the_second_coarsest_c3d8_level():
    for name, media in models.MEDIA.items():
        assert media.level == sorted(BENCHMARKS[name].levels("C3D8"))[1], name
