"""Dew-point screening: is every node clear of the dew point by `approach` kelvin?

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 with the same body (it was a @staticmethod).
"""
import numpy as np


def dew_stability(prop_obj, T_nodes, approach):
    """Is every node clear of the dew point by `approach` kelvin?

    Returns (ok, first_bad_node).

    The evaluation is asymmetric, and deliberately so:

      * a FAILURE at any single node is conclusive -- the candidate violates
        the condition and nothing else needs to be evaluated;
      * FEASIBILITY requires every node to pass, so it cannot be inferred
        from a subset.

    So the inlet and the outlet are probed first. Those are the extremes of
    both the composition path (the retentate is progressively stripped of the
    fast species) and the pressure profile, and in practice the outlet is the
    binding node. If either fails, the answer is already exact and the
    remaining nodes are never touched. Only candidates that survive the probe
    pay for the full sweep -- and in Smart Enumeration those are precisely the
    ones that go on to update the incumbent, which is where exactness matters.

    No interpolation, no extrapolation, no assumed monotonicity of T_dew
    along the module: T_dew is a nonlinear functional of the whole
    composition vector, and the majority species is not itself monotone.
    """
    n = int(prop_obj.NStates)
    T_eval = np.asarray(T_nodes, dtype=float) - float(approach)

    probe = sorted({0, n - 1})
    ok, _ = prop_obj.single_phase_at(T_eval, nodes=probe)
    for k in probe:
        if not ok[k]:
            return False, k

    rest = [k for k in range(n) if k not in probe]
    if rest:
        ok, _ = prop_obj.single_phase_at(T_eval, nodes=rest)
        for k in rest:
            if not ok[k]:
                return False, k
    return True, None
