"""Diagnosis and acceleration of the fixed-point loops.

`classify_outer` says HOW the outer loop failed (oscillating, stalled, descending); `adaptive_step` (relaxation step
of the outer loops) tries to make it fail less. `anderson_extrapolate` was removed on 28-Nov-2026 (decision D17,
SIMULATOR_CHANGELOG SS3ei): measured, it no longer helped the outer pressure loop or the implicit march. Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 with unchanged bodies.
"""
import numpy as np


def classify_outer(errs):
    """Classify how an outer Picard loop behaved, from its error history.

    A loop that fails to converge can fail in ways that call for completely
    different fixes, and the raise message alone cannot tell them apart:

      * "oscillating" -- the error bounces without a trend. This is a limit
        cycle, and no iteration budget will ever fix it: something in the
        update is taking too large a step. Branch 3 sat in a period-2 cycle
        (0.77, 0.18, 0.71, 0.18, ...) for the whole project because it took
        a full Picard step on the pressure while damping the flows, and the
        candidates affected were written off as infeasible.
      * "descending" -- genuinely converging, just too slowly. More
        iterations, or acceleration, would help.
      * "stalled" -- flat. The iteration has reached a fixed point that is
        not accurate enough, usually a tolerance or conditioning problem.

    Returns (label, stats). Cheap: O(len(errs)) on a list of floats.
    """
    e = np.asarray([v for v in errs if np.isfinite(v)], dtype=float)
    stats = {"iters": int(e.size),
             "first": float(e[0]) if e.size else float("nan"),
             "last": float(e[-1]) if e.size else float("nan"),
             "min": float(e.min()) if e.size else float("nan")}
    if e.size < 6:
        return "too_short", stats
    tail = e[-min(len(e), 40):]
    d = np.diff(tail)
    up = float((d > 0).mean())          # fraction of steps that WORSENED
    # Net progress across the tail, in orders of magnitude.
    decades = np.log10(max(tail[0], 1e-300) / max(tail[-1], 1e-300))
    stats.update(frac_worse=up, tail_decades=float(decades),
                 tail_span=float(tail.max() / max(tail.min(), 1e-300)))
    if up >= 0.25 and abs(decades) < 0.5 and stats["tail_span"] > 3.0:
        return "oscillating", stats
    if abs(decades) < 0.1 and stats["tail_span"] < 3.0:
        return "stalled", stats
    return "descending", stats


def adaptive_step(alpha: float, err_value: float, err_previous: float, minimum: float, maximum: float) -> float:
    """Adaptive relaxation step of the outer fixed points: x1.25 (up to `maximum`) when the error fell, x0.5 (down to
    `minimum`) otherwise. One place for the schedule shared by the fugacity branches, the pressure-drop branch and the
    energy coupling (review of 24-Nov, item 9, 28-Nov-2026). Two loops keep their own schedules on purpose: the damping
    ratchet of `solve_partial_pressure_fast` (measured, see its comments) and the damped Picard of the march."""
    return min(alpha * 1.25, maximum) if err_value < err_previous else max(alpha * 0.5, minimum)

