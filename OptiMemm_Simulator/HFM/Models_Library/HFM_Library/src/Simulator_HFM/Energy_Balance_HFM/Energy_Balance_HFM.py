#region Title: EnergyBalanceHFM
# Nature: Residual of energy balance plus jacobian for HFM
# Methodology: Prepare scaled residual and jacobian to be used in EnergyBalanceSolverHFM Class 
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       13-May-2025    Diego Gabriel Oliva            Commented
#  0.1       08-Jun-2026    Qwen3.7 and Diego Oliva        Added dynamic energy scaling and robust Jacobian
#  0.2       04-Oct-2026    João Tupinambá                 area_da_celula_por_no: the UA of cell k uses the area of
#                                                          that cell, AREA_SEG[k-1] (code review B6)
#  0.3       03-Nov-2026    João Tupinambá                 Second order: closed-end permeate temperature by the exact
#                                                          tip energy balance, J [h_P - h_M] = U (T_R - T_P) at node N
#                                                          (`ponta`); without it, the linear extrapolation. SS3dj
##################################################################################################################
#endregion

import numpy as np
from scipy.sparse import lil_matrix


def area_da_celula_por_no(AREA_SEG):
    """Membrane area of each cell [m2], indexed by the retentate outlet node (length NCells+1).

    Cell k joins node k-1 to node k and has area AREA_SEG[k-1], the same as the mass balance. Node 0 closes no cell
    (UA[0] never enters the balance) and gets the area of the first cell, only so the vector has the node length.
    Until 04-Oct-2026 cell k got the area of the NEXT cell; identical on a uniform mesh (code review B6).
    """
    a = np.asarray(AREA_SEG, dtype=float)
    return np.concatenate([a[:1], a])


class EnergyBalanceHFM:
    """Energy balance of the module at given flows, pressures and compositions; unknowns T_R[0..N], T_P[0..N] [K]."""
    def __init__(
        self,
        FRet,
        FPer,
        PRet,
        PPerm,
        ZRet,
        ZPerm,
        thermo_retentate,
        thermo_permeate,        
        thermo_membrane,
        T_ret_in,
        UA,
        UCalculation,
        FMemb,
        ZMemb,
        geom,
        esquema="upwind",
        ponta=None,
        FMembNeg=None,
        thermo_contra=None
    ):
        """FRet, FPer (NCells+1,) [mol/s]; PRet, PPerm [Pa]; ZRet, ZPerm (NCells+1, nc); thermo_*: CoolProp property objects
        reused by the simulator; T_ret_in [K]; UA (per node) or None to compute U with UCalculation; FMemb, ZMemb: membrane
        flux and its composition; esquema: 'upwind' or 'segunda_ordem'; ponta: sealed-end data or None."""
        self.esquema = esquema
        # Second order, sealed end (03-Nov-2026, SS3dj). None: T_P[N] by linear extrapolation (closure of 26-Oct).
        # Otherwise a dict with 'J', the total flux per area at the tip [mol/(m2 s)], and 'thermo', a one-state property
        # object at P_R[N] with the tip flux composition, for h_M(T_R[N], P_R[N], y_tip). Row 2N+1 becomes the exact tip
        # balance, J [h_P(T_P[N]) - h_M(T_R[N])] = U_tip (T_R[N] - T_P[N]), with h_P at node N (the simulator puts the
        # tip composition in ZPerm[N]) and U_tip with both sides at node N.
        self.ponta = ponta
        self._ponta_U_cpM = None
        # Last temperature at which each property object was evaluated (25-Nov-2026, SS3dy): see atualiza_estado.
        self._T_estado = {}
        self.FRet = np.asarray(FRet, dtype=float)
        self.FPerm = np.clip(np.asarray(FPer, dtype=float), 0, None)
        self.PRet = np.asarray(PRet)
        self.PPerm = np.asarray(PPerm)
        self.ZRet = np.asarray(ZRet)
        self.ZPerm = np.asarray(ZPerm)
        
        self.thermo_retentate = thermo_retentate
        self.thermo_permeate = thermo_permeate
        self.thermo_membrane = thermo_membrane
        
        self.T_ret_in = float(T_ret_in)
        self.UA = np.asarray(UA, dtype=float) if UA is not None else None
        self.eval_UA = True if UA is None else False
        self.UCalculation = UCalculation
        
        self.NCells = len(self.FRet) - 1
        self.FMemb = np.asarray(FMemb)
        self.ZMemb = np.asarray(ZMemb)
        # Counter-permeation (01-Dec-2026, SS3em). FMemb and ZMemb are the forward part of the flux (retentate to
        # permeate), F+ = sum_i max(M_i, 0), with its composition Z+, evaluated at the retentate state. FMembNeg is the
        # backward part, F- = sum_i max(-M_i, 0) per node [mol/s], and thermo_contra the property object of its
        # composition Z- at the permeate state of the same volume (upwind: permeate node k-1; second order: mean
        # permeate state), because the gas that crosses backwards leaves the permeate. Each part carries the enthalpy
        # of the side it leaves. None (no counter-permeation in the pass) keeps the former equations bit for bit.
        self.FMembNeg = None if FMembNeg is None else np.asarray(FMembNeg, dtype=float)
        self.thermo_contra = thermo_contra
        self.geom = geom
        
        # ==========================================================
        # DYNAMIC ENERGY SCALING
        # ==========================================================
        # Reference energy flow of the feed: typical gas enthalpy ~ Cp T = 30 J/(mol K) * 300 K = 9000 J/mol; 10000 J/mol
        # is used as a safe reference.
        total_molar_flow_in = np.sum(np.abs(self.FRet[0])) + np.sum(np.abs(self.FPerm[-1]))
        ref_enthalpy = 10000.0  # J/mol
        
        # The scale factor is the reference energy flow in W; max(..., 1.0) avoids division by zero.
        self.scale_energy = max(total_molar_flow_in * ref_enthalpy, 1.0)

    # ------------------------------------------------------------------------------------------------------------
    # Second order (proposal of 23-Oct-2026): mean state of each volume
    # ------------------------------------------------------------------------------------------------------------
    def atualiza_estado(self, obj, T):
        """Set the property object to temperature T [K] and update it, unless it is already exactly there
        (25-Nov-2026, SS3dy; item 2 of the review of 24-Nov, tools/revisao_codigo_24nov/).

        Within one energy balance only the temperature changes: P and composition come from the mass loop and stay
        fixed. The Newton evaluates the Jacobian at the T of the last residual, and the simulator asks again for the
        enthalpies at the final T; in both cases CoolProp recomputed the same states. Skipping the repetition changes
        no number (golden master bit for bit). The memory belongs to this balance object: a new balance starts without
        it, because the simulator changes P and composition between balances."""
        T = np.atleast_1d(np.asarray(T, dtype=float))
        ult = self._T_estado.get(id(obj))
        if ult is not None and ult[0] is obj and np.array_equal(ult[1], T):
            return
        obj.T[:] = T
        obj.update_all()
        self._T_estado[id(obj)] = (obj, T.copy())

    def _contra(self, T_per, campo):
        """Property `campo` ('hmolar' or 'cpmolar') of the backward flux at each node (position k = volume k; 0 at
        node 0), at the permeate temperature of the volume: T_P[k-1] in upwind (the permeate node the volume's driving
        force and conduction use), (T_P[k-1] + T_P[k])/2 in second order."""
        T_per = np.asarray(T_per, dtype=float)
        if self.esquema == "segunda_ordem":
            Tc = np.concatenate([T_per[:1], 0.5 * (T_per[:-1] + T_per[1:])])
        else:
            Tc = np.concatenate([T_per[:1], T_per[:-1]])
        self.atualiza_estado(self.thermo_contra, Tc)
        p = self.thermo_contra.props
        if campo == "cpmolar":
            return np.array([0.0 if k == 0 else p[k]["bulk"].get("cpmolar", 30.0) for k in range(self.NCells + 1)])
        return np.array([0.0 if k == 0 else p[k]["bulk"][campo] for k in range(self.NCells + 1)])

    def _soma_contra_residuo(self, Res, T_per):
        """Adds the backward flux to the energy rows: + F-[k] h-[k] in the retentate row k (the retentate gains it),
        - F-[k] h-[k] in the permeate row N + k (the permeate loses it)."""
        N = self.NCells
        S = self.scale_energy
        hN = self._contra(T_per, "hmolar")
        q = self.FMembNeg * hN
        Res[1:N+1] += q[1:] / S
        Res[N+1:2*N+1] -= q[1:] / S

    def _soma_contra_jacobiano(self, J, T_per):
        """Derivative of the backward-flux terms with respect to the permeate temperatures (dh-/dT = c_p-, the same
        approximation as the rest of the Jacobian). The columns are already in the sparsity pattern: upwind uses
        T_P[k-1], second order half of T_P[k-1] and half of T_P[k]."""
        N = self.NCells
        S = self.scale_energy
        b = self.FMembNeg * self._contra(T_per, "cpmolar") / S
        for k in range(1, N + 1):
            if b[k] == 0.0:
                continue
            if self.esquema == "segunda_ordem":
                for c, w in (((N+1) + k-1, 0.5), ((N+1) + k, 0.5)):
                    J[k, c] += w * b[k]
                    J[N + k, c] -= w * b[k]
            else:
                J[k, (N+1) + k-1] += b[k]
                J[N + k, (N+1) + k-1] -= b[k]

    def _UA_medio(self):
        """UA of each volume at the mean state [W/K]. The simulator's U for volume k uses the retentate at node k and the
        permeate at node k-1; averaging with the U of swapped ends (retentate at k-1, permeate at k) is symmetric and
        removes the O(h) error. Returns a per-node vector (position k = volume k; position 0 repeats volume 1, as in
        area_da_celula_por_no)."""
        N = self.NCells
        ret = self.thermo_retentate.props; per = self.thermo_permeate.props
        ret_s = [ret[0]] + list(ret[:-1])          # ret_s[k] = ret[k-1]
        per_s = list(per[1:]) + [per[-1]]          # per_s[k-1] = per[k]
        FR_s = np.concatenate([self.FRet[:1], self.FRet[:-1]])
        FP_s = np.concatenate([self.FPerm[1:], self.FPerm[-1:]])
        _area_node = area_da_celula_por_no(self.geom.AREA_SEG)
        U = np.zeros(N + 1)
        for k in range(1, N + 1):
            uA = self.UCalculation.calculate(k, ret, per, self.FPerm, self.FRet)
            uB = self.UCalculation.calculate(k, ret_s, per_s, FP_s, FR_s)
            U[k] = 0.5 * (uA + uB)
        U[0] = U[1]
        return _area_node * U

    def _residual_segunda_ordem(self, X):
        """Second-order energy residual: enthalpies and UA at the mean state of each volume, sealed-end row."""
        N = self.NCells
        T_ret = X[0:N+1]
        T_per = X[N+1:2*(N+1)]
        Res = np.zeros(2*(N+1))
        S = self.scale_energy
        Res[0] = (T_ret[0] - self.T_ret_in) / max(self.T_ret_in, 1.0)
        TRm = np.concatenate([T_ret[:1], 0.5 * (T_ret[:-1] + T_ret[1:])])
        TPm = np.concatenate([T_per[:1], 0.5 * (T_per[:-1] + T_per[1:])])
        self.atualiza_estado(self.thermo_retentate, T_ret)
        self.atualiza_estado(self.thermo_permeate, T_per)
        self.atualiza_estado(self.thermo_membrane, TRm)   # enthalpy of the flux at the mean state (the mean pressure comes from the simulator)
        hRet = np.array([self.thermo_retentate.props[k]["bulk"]["hmolar"] for k in range(N+1)])
        hPerm = np.array([self.thermo_permeate.props[k]["bulk"]["hmolar"] for k in range(N+1)])
        hMemb = np.array([0.0 if k == 0 else self.thermo_membrane.props[k]["bulk"]["hmolar"] for k in range(N + 1)])
        if self.eval_UA:
            self.UA = self._UA_medio()
        for k in range(1, N + 1):
            conduction = self.UA[k] * (TRm[k] - TPm[k])
            Res[k] = (self.FRet[k-1] * hRet[k-1] - self.FRet[k] * hRet[k] - self.FMemb[k] * hMemb[k] - conduction) / S
            Res[N+k] = (self.FPerm[k] * hPerm[k] - self.FPerm[k-1] * hPerm[k-1] + self.FMemb[k] * hMemb[k] + conduction) / S
        if self.FMembNeg is not None:
            self._soma_contra_residuo(Res, T_per)
        # Sealed end: T_P[N] enters the last volume (through the mean and through U), so it needs an equation. With
        # `ponta`, the exact tip balance (limit of the permeate energy integrated from z to L, without the 0/0 of the
        # local balance); without it, the linear extrapolation of 26-Oct (smooth profile up to L, error O(h^2)).
        if self.ponta is None:
            Res[2*N+1] = (T_per[N] - 2.0 * T_per[N-1] + T_per[N-2]) / max(self.T_ret_in, 1.0)
        else:
            Res[2*N+1] = self._residuo_ponta(T_ret[N], T_per[N], hPerm[N])
        return Res

    def _U_ponta(self):
        """U per area at the sealed end [W/(m2 K)], with retentate and permeate at node N. With U given (0 included), that
        value. Computed: the same `UCalculation.calculate`, which reads the retentate at node k and the permeate at node
        k - 1, called with the permeate shifted by one node, like the swapped-ends U of `_UA_medio`; F_P[N] = 0 gives
        the laminar bore limit (Nu = 3.66)."""
        N = self.NCells
        if not self.eval_UA:
            return float(self.UA[N] / area_da_celula_por_no(self.geom.AREA_SEG)[N])
        ret = self.thermo_retentate.props
        per = self.thermo_permeate.props
        per_s = list(per[1:]) + [per[-1]]          # per_s[k-1] = per[k]
        FP_s = np.concatenate([self.FPerm[1:], self.FPerm[-1:]])
        return float(self.UCalculation.calculate(N, ret, per_s, FP_s, self.FRet))

    def _residuo_ponta(self, TR, TP, hP):
        """(J [h_P - h_M] - U (T_R - T_P)) / ((J c + U) T_in), c = 30 J/(mol K). The divisor only scales the row to
        ~ (T_P - T_eq)/T_in, like the other temperature rows; the zero of the equation does not depend on it. With U = 0
        the row is the isenthalpic expansion h_P = h_M, for any J > 0."""
        p = self.ponta
        th = p["thermo"]
        self.atualiza_estado(th, TR)
        hM = th.props[0]["bulk"]["hmolar"]
        U = self._U_ponta()
        self._ponta_U_cpM = (U, th.props[0]["bulk"].get("cpmolar", 30.0))
        Jt = float(p["J"])
        return (Jt * (hP - hM) - U * (TR - TP)) / ((Jt * 30.0 + U) * max(self.T_ret_in, 1.0))

    def _jacobian_segunda_ordem(self, X):
        """Jacobian of `_residual_segunda_ordem` (sparse CSR)."""
        N = self.NCells
        n = 2 * (N + 1)
        S = self.scale_energy
        J = lil_matrix((n, n), dtype=float)
        T_ret = X[0:N+1]; T_per = X[N+1:2*(N+1)]
        TRm = np.concatenate([T_ret[:1], 0.5 * (T_ret[:-1] + T_ret[1:])])
        self.atualiza_estado(self.thermo_retentate, T_ret)
        self.atualiza_estado(self.thermo_permeate, T_per)
        self.atualiza_estado(self.thermo_membrane, TRm)
        Cp_ret = np.array([self.thermo_retentate.props[k]["bulk"].get("cpmolar", 30.0) for k in range(N+1)])
        Cp_perm = np.array([self.thermo_permeate.props[k]["bulk"].get("cpmolar", 30.0) for k in range(N+1)])
        Cp_memb = np.array([0.0 if k == 0 else self.thermo_membrane.props[k]["bulk"].get("cpmolar", 30.0) for k in range(N+1)])
        J[0, 0] = 1.0 / max(self.T_ret_in, 1.0)
        for k in range(1, N + 1):
            ua = self.UA[k]
            a = 0.5 * self.FMemb[k] * Cp_memb[k]
            # retentate (row k)
            J[k, k-1] += (self.FRet[k-1] * Cp_ret[k-1] - a - 0.5 * ua) / S
            J[k, k] += (-self.FRet[k] * Cp_ret[k] - a - 0.5 * ua) / S
            J[k, (N+1) + k-1] += (0.5 * ua) / S
            J[k, (N+1) + k] += (0.5 * ua) / S
            # permeate (row N + k)
            r = N + k
            J[r, (N+1) + k] += (self.FPerm[k] * Cp_perm[k] - 0.5 * ua) / S
            J[r, (N+1) + k-1] += (-self.FPerm[k-1] * Cp_perm[k-1] - 0.5 * ua) / S
            J[r, k-1] += (a + 0.5 * ua) / S
            J[r, k] += (a + 0.5 * ua) / S
        if self.FMembNeg is not None:
            self._soma_contra_jacobiano(J, T_per)
        inv = 1.0 / max(self.T_ret_in, 1.0)
        if self.ponta is None:
            J[2*N+1, (N+1) + N] = inv
            J[2*N+1, (N+1) + N-1] = -2.0 * inv
            J[2*N+1, (N+1) + N-2] = inv
        else:
            # same approximation as the rest of this Jacobian: dh/dT = c_p and U constant within the step
            if self._ponta_U_cpM is None:
                self._residuo_ponta(T_ret[N], T_per[N], self.thermo_permeate.props[N]["bulk"]["hmolar"])
            U, cpM = self._ponta_U_cpM
            Jt = float(self.ponta["J"])
            D = (Jt * 30.0 + U) * max(self.T_ret_in, 1.0)
            J[2*N+1, (N+1) + N] = (Jt * Cp_perm[N] + U) / D
            J[2*N+1, N] = (-Jt * cpM - U) / D
        return J.tocsr()

    def _sparsity_segunda_ordem(self):
        """Sparsity pattern of the second-order Jacobian."""
        N = self.NCells
        n = 2 * (N + 1)
        M = lil_matrix((n, n), dtype=int)
        M[0, 0] = 1
        for k in range(1, N + 1):
            for row in (k, N + k):
                for c in (k-1, k, (N+1) + k-1, (N+1) + k):
                    M[row, c] = 1
        cols = ((N+1) + N, (N+1) + N-1, (N+1) + N-2) if self.ponta is None else ((N+1) + N, N)
        for c in cols:
            M[2*N+1, c] = 1
        return M

    def residual(self, X):
        """Scaled energy residual, length 2 (NCells+1).

        X = [T_R[0..N], T_P[0..N]]. Rows: T_R[0] = T_in; retentate enthalpy balance of each cell (enthalpy carried by the flows,
        by the permeating flux and the heat exchanged U A (T_R - T_P)); permeate balance of each cell; the sealed-end row
        (tip balance or extrapolation in second order, T_P[N] = T_R[N] in upwind). Rows divided by the energy scale."""
        if self.esquema == "segunda_ordem":
            return self._residual_segunda_ordem(X)
        NCells = self.NCells
        
        # np.clip removed: bounds in least_squares are the right tool.
        T_ret = X[0:NCells+1]
        T_per = X[NCells+1:2*(NCells+1)]

        Res_Vec = np.zeros(2*(NCells+1))
        S = self.scale_energy  # dynamic scale factor

        # ----------------------------
        # Boundary condition
        # ----------------------------
        # The boundary condition is scaled too, so every row is O(1)
        Res_Vec[0] = (T_ret[0] - self.T_ret_in) / max(self.T_ret_in, 1.0)

        # Update the property objects
        self.atualiza_estado(self.thermo_retentate, T_ret)
        self.atualiza_estado(self.thermo_permeate, T_per)
        self.atualiza_estado(self.thermo_membrane, T_ret)

        # ----------------------------
        # Precompute enthalpies
        # ----------------------------
        hRet = np.array([self.thermo_retentate.props[k]["bulk"]["hmolar"] for k in range(NCells+1)])
        hPerm = np.array([self.thermo_permeate.props[k]["bulk"]["hmolar"] for k in range(NCells+1)])
        hMemb = np.array([0.0 if k == 0 else self.thermo_membrane.props[k]["bulk"]["hmolar"] for k in range(NCells + 1)])

        if self.eval_UA:
            # AREA_SEG is per SEGMENT (length NCells) while UA is per NODE
            # (length NCells+1); multiplying them directly raised
            # "operands could not be broadcast together with shapes (20,) (21,)".
            # Map segments to nodes by repeating the last segment for the closed
            # end -- the same mapping the simulator applies when a constant
            # coefficient is supplied. This path had never run before: it was
            # unreachable while the property class withheld the transport
            # properties.
            _area_node = area_da_celula_por_no(self.geom.AREA_SEG)
            self.UA = _area_node * np.array(
                [0.0 if k == 0 else self.UCalculation.calculate(k, self.thermo_retentate.props, self.thermo_permeate.props, self.FPerm, self.FRet)
                 for k in range(NCells+1)]
            )

        # ----------------------------
        # Interior nodes
        # ----------------------------
        for k in range(1, NCells + 1):
            conduction = self.UA[k] * (T_ret[k] - T_per[k-1])

            # Retentate energy balance
            Res_Vec[k] = (
                self.FRet[k-1] * hRet[k-1]
                - self.FRet[k] * hRet[k]
                - self.FMemb[k] * hMemb[k]
                - conduction
            ) / S

            # Permeate energy balance
            Res_Vec[NCells+k] = (
                self.FPerm[k] * hPerm[k]
                - self.FPerm[k-1] * hPerm[k-1]
                + self.FMemb[k] * hMemb[k]
                + conduction
            ) / S

        # ----------------------------
        # Closed end of the permeate channel
        # ----------------------------
        # The loops above fill 1 + NCells + NCells = 2*NCells+1 of the
        # 2*(NCells+1) entries; index 2*NCells+1 was left at zero, so
        # T_per[NCells] entered NO equation and the Jacobian had an identically
        # zero row (verified: row 41 of 42 for NCells=20). The variable is
        # genuinely decoupled -- the only place it appears is
        # FPerm[NCells]*hPerm[NCells], and FPerm is zero at the closed end -- so
        # the solver simply left it at its initial guess and that stale value was
        # reported as a computed temperature (302.15 K = T_feed - 1, untouched).
        #
        # Anchor it to the local retentate temperature: at the closed end the
        # permeate has just crossed the membrane and carries no axial flow, so
        # thermal equilibrium with the retentate is the natural limit. This
        # closes the system without affecting any other unknown.
        Res_Vec[2*NCells+1] = (T_per[NCells] - T_ret[NCells]) / max(self.T_ret_in, 1.0)
        if self.FMembNeg is not None:
            self._soma_contra_residuo(Res_Vec, T_per)
        return Res_Vec

    def jacobian(self, X):
        """Jacobian of `residual` (sparse CSR), with the same row scaling."""
        if self.esquema == "segunda_ordem":
            return self._jacobian_segunda_ordem(X)
        NCells = self.NCells
        n = 2 * (NCells + 1)
        S = self.scale_energy  # SAME scale factor as in the residual
        
        J = lil_matrix((n, n), dtype=float)

        T_ret = X[0:NCells+1]
        T_per = X[NCells+1:2*(NCells+1)]

        # 1. Actualizar propiedades para obtener Cp exacto
        self.atualiza_estado(self.thermo_retentate, T_ret)
        self.atualiza_estado(self.thermo_permeate, T_per)
        self.atualiza_estado(self.thermo_membrane, T_ret)

        # 2. Extraer Cp molar (con fallback a 30 J/mol-K por seguridad)
        Cp_ret = np.array([self.thermo_retentate.props[k]["bulk"].get("cpmolar", 30.0) for k in range(NCells+1)])
        Cp_perm = np.array([self.thermo_permeate.props[k]["bulk"].get("cpmolar", 30.0) for k in range(NCells+1)])
        Cp_memb = np.array([0.0 if k == 0 else self.thermo_membrane.props[k]["bulk"].get("cpmolar", 30.0) for k in range(NCells+1)])

        # 3. Boundary condition (derivative of (T - T_in) / T_in)
        J[0, 0] = 1.0 / max(self.T_ret_in, 1.0)

        # 4. Nodos internos
        for k in range(1, NCells + 1):
            UA_k = self.UA[k]
            
            # --- Retentate energy equation (row k) ---
            J[k, k] = (-self.FRet[k] * Cp_ret[k] - self.FMemb[k] * Cp_memb[k] - UA_k) / S
            J[k, k-1] = (self.FRet[k-1] * Cp_ret[k-1]) / S
            J[k, (NCells + 1) + (k - 1)] = (UA_k) / S

            # --- Permeate energy equation (row NCells + k) ---
            row_p = NCells + k
            J[row_p, (NCells + 1) + k] = (self.FPerm[k] * Cp_perm[k]) / S
            J[row_p, (NCells + 1) + (k - 1)] = (-self.FPerm[k-1] * Cp_perm[k-1] - UA_k) / S
            J[row_p, k] = (self.FMemb[k] * Cp_memb[k] + UA_k) / S

        # Closed end of the permeate channel (see residual): T_per[N] - T_ret[N]
        inv = 1.0 / max(self.T_ret_in, 1.0)
        J[2 * NCells + 1, (NCells + 1) + NCells] = inv
        J[2 * NCells + 1, NCells] = -inv
        if self.FMembNeg is not None:
            self._soma_contra_jacobiano(J, T_per)

        return J.tocsr()

    def build_jac_sparsity(self):
        """Sparsity pattern of the Jacobian of `residual`."""
        if self.esquema == "segunda_ordem":
            return self._sparsity_segunda_ordem()
        NCells = self.NCells
        n = 2 * (NCells + 1)
        Spa_Mat = lil_matrix((n, n), dtype=int)

        for k in range(1, NCells + 1):
            row = k
            Spa_Mat[row, k] = 1
            Spa_Mat[row, k - 1] = 1
            Spa_Mat[row, (NCells + 1) + (k - 1)] = 1

            row = NCells + k
            Spa_Mat[row, (NCells + 1) + k] = 1
            Spa_Mat[row, (NCells + 1) + (k - 1)] = 1
            Spa_Mat[row, k] = 1

        Spa_Mat[0, 0] = 1
        # Closed end of the permeate channel
        Spa_Mat[2 * NCells + 1, (NCells + 1) + NCells] = 1
        Spa_Mat[2 * NCells + 1, NCells] = 1
        return Spa_Mat.tocsr()