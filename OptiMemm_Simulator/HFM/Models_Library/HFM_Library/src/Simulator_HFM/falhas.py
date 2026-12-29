"""Failure types of the simulator (review of 24-Nov-2026, item 7; 28-Nov-2026).

SimulationNotConverged: an iterative loop did not converge. The solver ladder (`SimulatorRunHFM.run`) moves to the next
rung. When every rung fails, run() redoes the whole ladder once from a cold start with phi at every pass (the last
attempt, tasks 15 and 16 of docs/estado/tarefas.md, 03-Dec-2026); a candidate that this attempt does not resolve either
is UNRESOLVED, never infeasible. Until 03-Dec-2026 an active pressure clamp on the exhausted ladder gave an infeasible
result read from a non-converged iterate ("escada esgotada", finding V.A1 of the review of 28-Nov).

RungNotConverged: the solver of one rung did not converge (the implicit march, least squares of the mass balance, or,
since decision D15 of 28-Nov-2026, the energy balance after Newton and its least-squares fallback). It is a
SimulationNotConverged, so the ladder treats it like any non-convergence: next rung, and the last attempt when the
ladder is exhausted. The march raises it only for its own numerical failure (`marcha_implicita`); since 03-Dec-2026 any
other exception of the march is no longer turned into it (task 16). Until 28-Nov-2026 the least-squares failure was a plain RuntimeError
that left the ladder as an unexpected error (skipping the pressure check), and the failure of the march with fugacity
fell back silently to the rung-1 linear solve.
"""


class SimulationNotConverged(RuntimeError):
    """Raised when an iterative loop in the simulator fails to converge
    within the allotted number of iterations. Lets the enumeration catch
    non-converged candidates explicitly instead of using garbage results.
    """
    pass


class RungNotConverged(SimulationNotConverged):
    """The solver of one rung of the ladder (implicit march, mass least squares, energy balance) did not converge."""
    pass


class PermeadoReverso(RuntimeError):
    """The converged solution has F_P[k] <= 0 at some node k < N, or no forward flux at the sealed end (no y_tip): the
    permeate would flow toward the sealed end, which the model (permeate flowing to the outlet, F_P >= 0) does not
    represent. Checked at the final gate since
    17-Dec-2026 (task 88, SIMULATOR_CHANGELOG SS3fb), in place of the rejection when P_R <= P_P in total pressure. It is
    not a SimulationNotConverged: it leaves the ladder to the containment of run(), and the candidate is UNRESOLVED
    (errored), not infeasible, because a state outside the model proves nothing about feasibility."""
    pass
