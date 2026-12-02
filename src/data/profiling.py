"""Time and memory of a pipeline step (Linux: memory from ``/proc/self/status``)."""

from __future__ import annotations

import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

_STATUS = Path("/proc/self/status")
_CLEAR_REFS = Path("/proc/self/clear_refs")


@dataclass(frozen=True)
class StepStats:
    """Cost of one call measured by :func:`profile`.

    Attributes
    ----------
    seconds : float
        Wall-clock time.
    rss_before_gb, rss_after_gb : float
        Resident memory of the process before and after, in GB.
    peak_gb : float
        Peak resident memory during the call, in GB. NaN if the peak could not be reset
        before the call (not Linux, or ``/proc/self/clear_refs`` not writable).
    """

    seconds: float
    rss_before_gb: float
    peak_gb: float
    rss_after_gb: float


def memory_gb(field: str = "VmRSS") -> float:
    """A memory field of this process in GB: ``VmRSS`` (current) or ``VmHWM`` (peak).

    Parameters
    ----------
    field : str, default "VmRSS"
        Field name in ``/proc/self/status``.

    Returns
    -------
    float
        Value in GB, NaN if unavailable.
    """
    try:
        lines = _STATUS.read_text().splitlines()
    except OSError:
        return float("nan")
    for line in lines:
        if line.startswith(f"{field}:"):
            return int(line.split()[1]) / 1e6
    return float("nan")


def reset_peak_memory() -> bool:
    """Reset this process's peak resident memory (``VmHWM``) to the current value.

    Returns
    -------
    bool
        True if the reset worked.
    """
    try:
        _CLEAR_REFS.write_text("5")
    except OSError:
        return False
    return True


def profile(fn: Callable[..., Any], *args: Any, **kwargs: Any) -> tuple[Any, StepStats]:
    """Call ``fn(*args, **kwargs)`` and measure its time and memory.

    Parameters
    ----------
    fn : callable
        The step to run.
    *args, **kwargs
        Passed to ``fn``.

    Returns
    -------
    result : Any
        What ``fn`` returned.
    stats : StepStats
        Time, memory before/after and peak during the call.
    """
    peak_reset = reset_peak_memory()
    before = memory_gb("VmRSS")
    start = time.perf_counter()
    result = fn(*args, **kwargs)
    seconds = time.perf_counter() - start
    peak = memory_gb("VmHWM") if peak_reset else float("nan")
    return result, StepStats(seconds, before, peak, memory_gb("VmRSS"))
