import math
import sys

import pytest

from src.data import StepStats, memory_gb, profile


def test_profile_returns_result_and_stats() -> None:
    result, stats = profile(sum, [1, 2, 3], start=4)
    assert result == 10
    assert isinstance(stats, StepStats)
    assert stats.seconds >= 0


@pytest.mark.skipif(not sys.platform.startswith("linux"), reason="/proc/self/status is Linux-only")
def test_memory_is_measured_on_linux() -> None:
    assert memory_gb("VmRSS") > 0

    def allocate() -> int:
        block = bytearray(200_000_000)  # 0.2 GB, touched so it is resident
        block[::4096] = b"x" * len(block[::4096])
        return len(block)

    _, stats = profile(allocate)
    assert stats.rss_before_gb > 0 and stats.rss_after_gb > 0
    if not math.isnan(stats.peak_gb):
        assert stats.peak_gb >= stats.rss_before_gb + 0.15


def test_missing_field_is_nan() -> None:
    assert math.isnan(memory_gb("NoSuchField"))
