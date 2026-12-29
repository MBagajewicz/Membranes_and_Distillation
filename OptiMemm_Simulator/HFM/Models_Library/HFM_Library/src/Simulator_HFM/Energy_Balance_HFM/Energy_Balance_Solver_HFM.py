#region Title: EnergyBalanceSolverHFM
# Nature: Solver of equations
# Methodology: Uses least_squares library to minimize energy balance residuals of HFM models 
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       13-May-2025    Diego Gabriel Oliva            Commented
#  0.1       04-Oct-2026    João Tupinambá                 Convergence by the residual only; least squares as
#                                                          fallback (code review B2, C1)
#  0.2       28-Nov-2026    João Tupinambá                 Old commented copy of this file removed; comments in
#                                                          English (review of 24-Nov, item 18)
#  0.3       28-Nov-2026    João Tupinambá                 Failure raises RungNotConverged (decision D15, SS3eg)
##################################################################################################################
#endregion

from ..Simulation_Deadline import SimulationTimeout, check as _deadline_check
from ..failures import RungNotConverged


# Import NumPy for numerical operations and array handling
import numpy as np

# Import nonlinear least-squares solver from SciPy
from scipy.optimize import least_squares

# Import time module to measure computation time
import time

class EnergyBalanceSolverHFM:
    """
    Numerical solver for the energy balance.

    RESPONSIBILITY:
    - call nonlinear solver
    - compute enthalpies
    - return all energy variables
    """

    def __init__(self, module):

        """module: the EnergyBalanceHFM to solve."""
        # Store reference to the energy balance model
        self.module = module


    def solve(self, x0, tol=1e-6, maxfev=20000, verbose=2):
        """Fast path: damped Newton with a least-squares (min-norm) step,
        which tolerates the single rank-deficient DOF (the closed-end
        permeate temperature, whose energy residual is identically zero).
        Falls back to trust-region least squares if Newton stalls.
        """
        import time as _time
        t0 = _time.time()
        module = self.module
        lo, hi = 200.0, 600.0
        x = np.array(x0, dtype=float)
        try:
            r = module.residual(x)
            rn = np.linalg.norm(r)
            converged = False
            for _it in range(50):
                # The per-candidate budget reaches the energy solve too (30-Nov-2026, Fase 3 of the general review,
                # SS3el): until then only the mass solve and the outer loops checked it.
                _deadline_check()
                J = module.jacobian(x)
                Jd = J.toarray() if hasattr(J, "toarray") else np.asarray(J)
                dx, *_ = np.linalg.lstsq(Jd, -r, rcond=None)
                a = 1.0
                accepted = False
                for _ls in range(40):
                    xn = np.clip(x + a * dx, lo, hi)
                    rnew = module.residual(xn)
                    rnn = np.linalg.norm(rnew)
                    if rnn < rn * (1.0 - 1e-4 * a) or rnn < tol:
                        accepted = True
                        break
                    a *= 0.5
                # Convergence by the RESIDUAL only (04-Oct-2026, code review B2). Before, a line search that failed
                # 40 times left a step of ~1e-12*|dx|, the test `step < tol` declared convergence with any residual,
                # and an unconverged Newton with |r| <= 1e-3 was also accepted. Measured on 81 calls (21 golden
                # candidates and the six optima): all exited by the residual, final |r| <= 8.3e-7. A failed search or
                # a stalled step with a high residual now goes to least squares.
                if not accepted:
                    raise RuntimeError("Newton energy solver: line search failed")
                step = np.max(np.abs(xn - x))
                x, r, rn = xn, rnew, rnn
                if rn < tol:
                    converged = True
                    break
                if step < tol:
                    raise RuntimeError("Newton energy solver stagnated above tol")
            if not converged:
                raise RuntimeError("Newton energy solver did not converge")
        except SimulationTimeout:
            raise   # control-flow signal: never swallow it
        except Exception:
            return self._solve_lsq(x0, tol, maxfev, verbose, t0)

        # Final residual, for the simulator gate (code review C1).
        self.final_residual = float(rn)

        elapsed = _time.time() - t0
        if verbose:
            print(f"Computation time energy balance (newton): {elapsed:.4f} s")
        NCells = module.NCells
        return {"T_ret": x[:NCells + 1], "T_per": x[NCells + 1:]}

    def _solve_lsq(self, x0, tol=1e-6, maxfev=20000, verbose=2, t0=None):

        """Fallback: bounded least squares (trf) on the energy residual; raises RungNotConverged on failure."""
        # Record start time of the solver
        if t0 is None:
            t0 = time.time()

        # Build sparsity structure of the Jacobian matrix
        Spa_Mat = self.module.build_jac_sparsity()

        jac_fun = self.module.jacobian if hasattr(self.module, "jacobian") else '2-point'


        # Solve nonlinear system using SciPy least-squares solver
        result = least_squares(

            # Residual function defined in the energy module, with the per-candidate budget checked at every
            # evaluation (30-Nov-2026, SS3el; maxfev = 20000 could run past it).
            fun=lambda x: (_deadline_check(), self.module.residual(x))[1],

            # Initial guess vector for temperatures
            x0=x0,

            # Trust-region reflective algorithm
            method='trf',

            # Physical bounds for temperatures (K)
            bounds=(200, 600),

            # Jacobian computed via finite differences
            jac=jac_fun,

            # Sparse Jacobian structure
            jac_sparsity=Spa_Mat,

            # Solver tolerances
            xtol=tol,
            ftol=tol,
            gtol=tol,

            # Maximum number of function evaluations
            max_nfev=maxfev,

            # Scale variables using Jacobian magnitude
            x_scale='jac',

            # Verbose output from solver
            verbose=verbose
        )

        # Check if solver converged successfully
        if not result.success:

            # Neither the Newton nor least squares converged: a non-convergence of the rung, so the ladder moves on
            # (decision D15, 28-Nov-2026, SS3eg). It was a plain RuntimeError that left the ladder as an unexpected
            # error. A property that cannot be evaluated still raises its own error.
            raise RungNotConverged(f"energy balance did not converge: {result.message}")

        # Final residual, for the simulator gate (code review C1): the `success` of least squares says that a stopping
        # criterion was met, not that the residual is small.
        self.final_residual = float(np.linalg.norm(result.fun))

        # Number of axial segments
        NCells = self.module.NCells

        # Extract retentate temperature profile from solution vector
        T_ret = result.x[:NCells+1]

        # Extract permeate temperature profile
        T_per = result.x[NCells+1:]

        # Enthalpies and UA of the final state are computed by the simulator with its own property objects; only the
        # temperatures here.
        return {
            "T_ret": T_ret,
            "T_per": T_per,
        }