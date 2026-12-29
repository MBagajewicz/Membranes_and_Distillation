"""Total flows and compositions of retentate and permeate, node by node.

Moved out of `Simulator_Run_HFM` in the mechanical split of 10-Sep-2026 (step 3) with the same body, `self` -> `sim`.
It reads only `sim.feed.composition`, in the zero-flow fallback. The class still exposes `_get_stream_compositions`.
"""
import numpy as np
from typing import Tuple


def get_stream_compositions(sim, FRetCell: np.ndarray, FPermCell: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Calculates total flows and compositions for retentate and permeate.
    Returns: (FRet, FPerm, ZRet, ZPerm)
    """
    FRet = FRetCell.sum(axis=1)
    FPerm = FPermCell.sum(axis=1)

    # Retentate composition. On oversized / high-permeance modules the
    # retentate can be driven to (numerically) zero total flow, where the
    # composition is undefined (0/0 -> NaN) and would poison the downstream
    # property calls. Where that happens we carry the last valid composition
    # forward: it is physically irrelevant (it multiplies a zero flow) but it
    # keeps the property evaluations well-posed.
    ZRet = np.zeros_like(FRetCell)
    last_valid = None
    for k in range(len(FRet)):
        if FRet[k] > 1e-12:
            ZRet[k] = FRetCell[k] / FRet[k]
            last_valid = ZRet[k]
        elif last_valid is not None:
            ZRet[k] = last_valid
        else:
            # No upstream reference yet: fall back to the feed composition.
            ZRet[k] = sim.feed.composition

    # Permeate composition, with the same safeguard. The permeate flow decays
    # toward the closed end (and is exactly zero there), and on oversized
    # modules a whole dead zone can have zero permeate flow. An all-zero
    # composition vector is not a valid state for the property package, so we
    # carry the last valid composition forward from the open end.
    ZPerm = np.zeros_like(FPermCell)
    last_valid_p = None
    for k in range(len(FPerm)):
        if FPerm[k] > 1e-12:
            ZPerm[k] = FPermCell[k] / FPerm[k]
            last_valid_p = ZPerm[k]
        elif last_valid_p is not None:
            ZPerm[k] = last_valid_p
        else:
            ZPerm[k] = sim.feed.composition
    return FRet, FPerm, ZRet, ZPerm
