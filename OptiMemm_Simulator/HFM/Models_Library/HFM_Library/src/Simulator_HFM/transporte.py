#region Title: TabelaTransporte
# Nature: Transport properties of the mixture, tabulated per scenario
# Methodology: mixing rule over pure components + correction interpolated in (P, T, x_k)
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0       18-Sep-2026    João Tupinambá                 Proposed. Mixture viscosity and conductivity by a mixing
#                                                          rule over the pure components at 1 bar and feed T,
#                                                          corrected by a factor tabulated in (P, T, x_key) built ONCE
#                                                          per scenario. Replaces the frozen MU vector in the pressure
#                                                          drop and the CoolProp conductivity/viscosity calls in
#                                                          UCalculation. SS3bs, SS3bt
#  0.1       16-Oct-2026    João Tupinambá                 Conductivity: Wassiljewa-Mason-Saxena with the Wilke phi
#                                                          instead of the Herning-Zipperer weighting, and Chung
#                                                          instead of Eucken for the pure component without a CoolProp
#                                                          model (decision of 02-Oct). SS3db, SS3dc
##################################################################################################################
#endregion
"""Transport properties of the mixture, accurate enough and cheap.

THE PROBLEM

Until 18-Sep-2026 the simulator had THREE viscosities: the pressure drop used Herning-Zipperer over the scenario `MU`
vector (pure components at 1 bar and feed T, frozen in pressure AND temperature); `UCalculation` asked CoolProp for the
mixture viscosity at the local (T, P, Z), exact and expensive; the Reynolds cuts used the frozen vector. Measured end to
end on five optima against exact physics (SS3bt), the frozen model erred up to 2.26% in x_R,k (S5) and up to 17.9% in
the retentate pressure drop (S2).

WHAT THIS CLASS DOES

    mu(node) = mixing_rule(x_node, mu_pure) * f(P_node, T_node, x_key_node)
     k(node) = mixing_rule(x_node,  k_pure) * g(P_node, T_node, x_key_node)

Viscosity: Herning-Zipperer. Conductivity (since 16-Oct-2026, author's decision, SS3dc): Wassiljewa-Mason-Saxena with
the Wilke phi, and Chung for the pure component without a CoolProp model (`condutividade_mistura`). The factors f and g
are tabulated ONCE per scenario against CoolProp and interpolated trilinearly: the mixing rule carries the strong
composition dependence, the table the rest (mostly pressure and temperature). With `'VISCOSITY_MODEL': 'CE-TRAPP'`
(01-Oct-2026, SS3ce), f is built against `viscosidade_mistura` instead of the CoolProp mixture viscosity (a geometric
mean that CoolProp itself flags as "highly approximate"); the default stays 'CoolProp'.

MEASURED in the production code, end to end, at the reported optima, against CoolProp at the (P, T, Z) of each node:

    scenario  x_R,k before  x_R,k table   dP before   dP table
    S0          +0.590%       +0.036%      - 3.26%      +0.36%
    S1          +0.690%       +0.082%      -11.27%      +0.20%
    S2          +1.253%       +0.178%      -17.92%      -0.11%
    S4          +0.116%       +0.054%      -11.79%      +0.20%
    S5          +2.262%       +0.112%      - 9.41%      -0.04%

It is also faster (S0 0.440 -> 0.157 s, S2 0.875 -> 0.206 s per candidate with 'U': None); building costs 270-520 ms
once per scenario. Tabulating the conductivity too gives the same accuracy at half the cost: an error of 0.8-3.5% in k
does not reach the result, because k enters U, which moves the temperature by less than 1% (SS3bm).

H2S. CoolProp has no conductivity model for H2S, and the mixture call fails too with H2S present. In S3 the viscosity
is tabulated normally (79% of the grid nodes accepted, factor in [0.514, 1.164]; the rejected 21% are near-pure CO2
close to the critical point, never visited), but the conductivity factor is 1.0 on the whole grid: the S3 conductivity
is the raw Wassiljewa-Mason-Saxena rule with Chung for H2S, without pressure correction. Worse than in the other
scenarios, better than the alternative (S3 not running with 'U': None), and it does not reach the result.

ENVELOPE. The table never extrapolates. A node outside makes it widen and rebuild (`_garantir`) instead of guessing or
raising: an exception would mark the candidate UNRESOLVED, which the Set Trimming certificate does not admit. Measured
on 120 real candidates of S0, S2 and S5: zero expansions, 33-42 K of margin below. The counter `expansoes` makes the
event visible.

REYNOLDS CUTS. Their proofs assume the largest pure viscosity bounds the mixture viscosity, true for Herning-Zipperer but
not for HZ times a factor up to 2.099 (S2). Since 18-Sep (SS3bw) `_mu_dos_cortes` in Constraints_and_OF_HFM scales the
pure vector by the table factor (exact in the shell at the inlet node, a bound in the bore up to MAX_P_PERM), so both
proofs hold with the table on. Full original text of this docstring: SIMULATOR_CHANGELOG SS3ed.
"""
import bisect
from typing import Sequence

import numpy as np

# Names CoolProp recognises, for the aliases used in the scenarios.
APELIDOS = {
    'CO2': 'CarbonDioxide', 'CH4': 'Methane', 'N2': 'Nitrogen',
    'H2S': 'HydrogenSulfide', 'C2H6': 'Ethane', 'C3H8': 'Propane',
}

# Table resolution. Measured: with 8 x 8 x 6 the residual is 0.1-0.5% of the final result; more points do not improve
# what matters and only make the build more expensive.
N_P, N_T, N_X = 8, 8, 6

# What the viscosity factor is built against (SS3ce):
#   'CoolProp' -- the CoolProp mixture viscosity (default; what the article runs used);
#   'CE-TRAPP' -- `viscosidade_mistura`: Chapman-Enskog with the interactions of Bzowski et al. (1990) + residual by
#                 corresponding states with methane as reference.
MODELOS_MU = ('CoolProp', 'CE-TRAPP')

# Tables already built, by scenario signature: building one costs a CoolProp sweep, and every candidate of the
# scenario uses the same one. Process cache; kept global in the review of 24-Nov (item 13, 28-Nov-2026).
_CACHE = {}


def _canonico(nome: str) -> str:
    """CoolProp name of a component alias."""
    return APELIDOS.get(nome, nome)


def _mistura(x, valores, M):
    """Mixing rule in the Herning-Zipperer form: weights x_i sqrt(M_i).

    For the viscosity. The conductivity uses Wassiljewa-Mason-Saxena (16-Oct-2026). Absent components (x = 0) or
    components without a pure value are left out.
    """
    x = np.asarray(x, dtype=float)
    v = np.asarray(valores, dtype=float)
    bons = np.isfinite(v) & (x > 0)
    if not np.any(bons):
        return float('nan')
    raiz = np.sqrt(np.asarray(M, dtype=float))
    return float(np.sum(x[bons] * v[bons] * raiz[bons])
                 / np.sum(x[bons] * raiz[bons]))


def _sao(f):
    """Did the factor come from a sensible flash?

    Not a physics model but a detector of broken flashes. The factor corrects the dilute mixing rule to the real
    density, and that correction is an INCREASE (pressure up, viscosity up). Below 0.5 means rarefied-gas viscosity
    where there is dense gas, which only happens when CoolProp returned a metastable vapour root: in S3,
    `specify_phase(gas)` on near-pure CO2 at 58.6 bar and 289.6 K, inside the saturation envelope (Tc = 304.1 K,
    Pc = 73.8 bar), gave a factor of 0.22. In the five scenarios without H2S this test never fires: the measured
    ranges are [0.826, 2.099] for mu and [0.828, 2.635] for k.
    """
    return np.isfinite(f) and 0.5 <= f <= 5.0


def _preencher(F, ok):
    """Fill the untabulated nodes with the nearest tabulated neighbour in x.

    Leaving 1.0 in the holes would be worse than the error they stand for: 1.0 means "raw mixing rule, no correction",
    and a 1.0 next to a 2.6 creates an artificial step that the trilinear interpolation spreads to the GOOD neighbours.
    The sweep is only in x because that is where the holes appear (pure key component), not in P or T.
    """
    NPp, NTt, NXx = F.shape
    for i in range(NPp):
        for j in range(NTt):
            bons = np.flatnonzero(ok[i, j])
            if bons.size == 0:
                continue                  # whole line without data: stays 1.0
            for l in range(NXx):
                if not ok[i, j, l]:
                    F[i, j, l] = F[i, j, bons[np.argmin(np.abs(bons - l))]]


def _localizar_escalar(grade, v):
    """`TabelaTransporte._localizar` for a float known to be inside the grid (a list): the same index as
    `np.searchsorted` (bisect_left), the same division and the same clipping to [0, 1], without numpy."""
    i = min(max(bisect.bisect_left(grade, v) - 1, 0), len(grade) - 2)
    d = (v - grade[i]) / (grade[i + 1] - grade[i]) if grade[i + 1] != grade[i] else 0.0
    return i, min(max(d, 0.0), 1.0)


class ForaDoEnvelope(ValueError):
    """A node fell outside the table. Extrapolating would be inventing physics."""


class TabelaTransporte:
    """Mixture viscosity and conductivity, per scenario."""

    def __init__(self, componentes: Sequence[str], M, T_alim: float,
                 P_min: float, P_max: float, T_min: float, T_max: float,
                 x_chave_idx: int, x_alim, mu_puros=None, k_puros=None,
                 modelo_mu: str = 'CoolProp'):
        """Build the table for one scenario: pure components at 1 bar and feed T, factors on the (P, T, x_key) grid."""
        import CoolProp.CoolProp as CP


        if modelo_mu not in MODELOS_MU:
            raise ValueError(f"VISCOSITY_MODEL = {modelo_mu!r}; validos: {MODELOS_MU}")
        self.modelo_mu = modelo_mu
        self.componentes = list(componentes)
        self.M = np.asarray(M, dtype=float)
        self.ki = int(x_chave_idx)
        x_alim = np.asarray(x_alim, dtype=float)

        # Pure-component vectors at 1 bar and feed T. The viscosity one is the scenario `MU` when given, the same number
        # as in the article's data table, so the source stays auditable in the scenario, not in the code.
        if mu_puros is None:
            mu = []
            for c in self.componentes:
                try:
                    mu.append(CP.PropsSI('V', 'T', T_alim, 'P', 1e5, _canonico(c)))
                except Exception:
                    mu.append(float('nan'))
            mu_puros = mu
        self.mu_puros = np.asarray(mu_puros, dtype=float)

        if k_puros is None:
            kk = []
            for i, c in enumerate(self.componentes):
                try:
                    kk.append(CP.PropsSI('L', 'T', T_alim, 'P', 1e5, _canonico(c)))
                except Exception:
                    # No conductivity model in CoolProp (H2S): Chung, with the scenario viscosity.
                    from .condutividade_mistura import chung_do_coolprop
                    try:
                        kk.append(chung_do_coolprop(_canonico(c), T_alim, self.mu_puros[i]))
                    except Exception:
                        kk.append(float('nan'))
            k_puros = kk
        self.k_puros = np.asarray(k_puros, dtype=float)

        self.x_alim = x_alim
        self.expansoes = 0
        self.gP = np.linspace(float(P_min), float(P_max), N_P)
        self.gT = np.linspace(float(T_min), float(T_max), N_T)
        self.gX = np.linspace(0.0, 1.0, N_X)
        self._montar()

    # ------------------------------------------------------------------
    def _montar(self):
        """Evaluate the factors on the current grid. Re-runnable: this is what lets the envelope widen without
        rebuilding the object (see `_garantir`)."""
        import CoolProp
        from CoolProp.CoolProp import AbstractState

        x_alim = self.x_alim
        estado = AbstractState('HEOS', '&'.join(
            _canonico(c) for c in self.componentes))
        estado.specify_phase(CoolProp.iphase_gas)

        # Sized by the current grid, which can have more than N_P x N_T x N_X nodes after a widening (`_garantir`).
        forma = (len(self.gP), len(self.gT), len(self.gX))
        self.Fmu = np.ones(forma)
        self.Fk = np.ones(forma)
        # Which grid nodes were actually tabulated. The others are filled later from the neighbour in x, NEVER left at
        # the raw 1.0 (see `_preencher`).
        okmu = np.zeros(forma, dtype=bool)
        okk = np.zeros(forma, dtype=bool)
        for i, P in enumerate(self.gP):
            for j, T in enumerate(self.gT):
                for l, X in enumerate(self.gX):
                    z = x_alim.copy()
                    z[self.ki] = X
                    s = z.sum()
                    if s <= 0:
                        continue
                    z = z / s
                    try:
                        zz = np.maximum(z, 1e-16)
                        estado.set_mole_fractions(list(zz / zz.sum()))
                        estado.update(CoolProp.PT_INPUTS, float(P), float(T))
                    except Exception:
                        continue

                    # THE CONDENSED CORNER. The grid is a Cartesian product, so it holds states the simulator never
                    # visits; the worst is the pure key component at feed pressure and the bottom of the temperature
                    # range (S3: CO2 at 258 K and 100 bar, a LIQUID; `specify_phase(gas)` does not stop CoolProp
                    # returning the liquid viscosity, factor 32.4). No simulator node is there (feasibility requires
                    # gas at every node, which the dew test guarantees), so the point is marked untabulated and filled
                    # from the neighbour. Criterion: Z = P/(rho R T); dense gas at 100 bar has Z ~ 0.7-0.85, liquid
                    # CO2 there Z ~ 0.1.
                    try:
                        Zc = float(P) / (estado.rhomolar() * 8.31446261815324
                                         * float(T))
                    except Exception:
                        Zc = float('nan')
                    if not np.isfinite(Zc) or Zc < 0.30:
                        continue

                    # One property per block, on purpose: with both in the same `try`, the H2S conductivity (which
                    # CoolProp lacks) also dropped the viscosity, and S3 lost its whole pressure correction.
                    try:
                        if self.modelo_mu == 'CE-TRAPP':
                            from .viscosidade_mistura import viscosidade
                            mu_real = viscosidade(self.componentes, z, float(T),
                                                  estado.rhomolar())[0]
                        else:
                            mu_real = estado.viscosity()
                        mb = _mistura(z, self.mu_puros, self.M)
                        if mb and np.isfinite(mb) and _sao(mu_real / mb):
                            self.Fmu[i, j, l] = mu_real / mb
                            okmu[i, j, l] = True
                    except Exception:
                        pass
                    try:
                        k_real = estado.conductivity()
                        kb = self._k_base(z)
                        if kb and np.isfinite(kb) and _sao(k_real / kb):
                            self.Fk[i, j, l] = k_real / kb
                            okk[i, j, l] = True
                    except Exception:
                        pass

        _preencher(self.Fmu, okmu)
        _preencher(self.Fk, okk)
        self.cobertura_mu = float(okmu.mean())
        self.cobertura_k = float(okk.mean())

    # ------------------------------------------------------------------
    # AUTOMATIC WIDENING OF THE ENVELOPE
    #
    # The initial envelope is generous (120 real candidates of S0, S2 and S5: 33-42 K of margin below, pressure never
    # near the edge), but generous is not proven, and in an enumeration of 978 thousand candidates a ForaDoEnvelope would
    # mark a candidate UNRESOLVED, which the Set Trimming certificate does not admit. So the table widens and rebuilds
    # (270-520 ms, once), and the counter `expansoes` makes it visible. This is NOT extrapolation: what was outside
    # becomes inside and is evaluated against CoolProp like the rest.
    # ------------------------------------------------------------------
    def _garantir(self, P, T, X):
        """Widen the grid and rebuild when (P, T, X) falls outside it (see AUTOMATIC WIDENING)."""
        P = np.atleast_1d(np.asarray(P, dtype=float))
        T = np.atleast_1d(np.asarray(T, dtype=float))
        X = np.atleast_1d(np.asarray(X, dtype=float))
        novo = False
        for grade, v, nome in ((self.gP, P, 'gP'), (self.gT, T, 'gT'),
                               (self.gX, X, 'gX')):
            fin = v[np.isfinite(v)]
            if fin.size == 0:
                continue
            lo, hi = float(fin.min()), float(fin.max())
            if lo < grade[0] or hi > grade[-1]:
                # 20% of the range beyond what was asked, so that nodes walking outward do not rebuild at every step.
                faixa = max(grade[-1] - grade[0], 1e-12)
                novo_lo = min(grade[0], lo - 0.2 * faixa)
                novo_hi = max(grade[-1], hi + 0.2 * faixa)
                if nome == 'gX':          # a mole fraction does not exist outside [0, 1]
                    novo_lo, novo_hi = max(novo_lo, 0.0), min(novo_hi, 1.0)
                # Nodes are ADDED outward with the spacing of the grid; the old nodes stay where they are (30-Nov-2026,
                # Fase 3 of the general review, SIMULATOR_CHANGELOG SS3el). Until then the grid was rebuilt with the
                # same number of nodes over the wider range, so it became coarser, and as the table lives in the
                # per-scenario cache every later candidate was interpolated on that coarser grid: the result of a
                # candidate depended on the candidates run before it.
                h = float(grade[1] - grade[0])
                abaixo = int(np.ceil(max(grade[0] - novo_lo, 0.0) / h - 1e-9))
                acima = int(np.ceil(max(novo_hi - grade[-1], 0.0) / h - 1e-9))
                if abaixo == 0 and acima == 0:
                    continue
                setattr(self, nome, np.concatenate([grade[0] - h * np.arange(abaixo, 0, -1), grade,
                                                    grade[-1] + h * np.arange(1, acima + 1)]))
                novo = True
        if novo:
            self.expansoes += 1
            self._montar()

    def _localizar(self, grade, valor, nome):
        """Interval index and interpolation weight of `valor` on `grade` (arrays); widens through `_garantir`."""
        v = float(valor)
        if not np.isfinite(v) or v < grade[0] or v > grade[-1]:
            raise ForaDoEnvelope(
                f"{nome} = {v:.6g} fora do envelope tabelado "
                f"[{grade[0]:.6g}, {grade[-1]:.6g}]. Extrapolar aqui seria "
                f"inventar fisica; alargue o envelope do cenario.")
        i = int(np.clip(np.searchsorted(grade, v) - 1, 0, len(grade) - 2))
        d = (v - grade[i]) / (grade[i + 1] - grade[i]) \
            if grade[i + 1] != grade[i] else 0.0
        return i, float(np.clip(d, 0.0, 1.0))

    # ------------------------------------------------------------------
    # SCALAR LOOKUP WITHOUT NUMPY (25-Nov-2026, SS3dy; item 1 of the review of 24-Nov, tools/revisao_codigo_24nov/).
    #
    # U and the nodal properties ask for the factor one point at a time, about 1,800 times per simulation. On the general
    # path each lookup goes through `np.atleast_1d`, `np.clip` and `np.searchsorted` on loose numbers, which was almost
    # half the time of a simulation at the S0 optimum. Inside the grid the computation is the same, in the same order,
    # with Python floats and the same `np.searchsorted` index (bisect_left): bit for bit the general path. Outside the
    # grid, or with a non-finite value, the general path applies (it widens the grid or raises ForaDoEnvelope).
    # ------------------------------------------------------------------
    def _fator(self, qual, P, T, X):
        """Trilinear factor ('mu' or 'k') at one (P, T, X); scalar path inside the grid, else `_fator_geral`."""
        try:
            p, t, x = float(P), float(T), float(X)
        except (TypeError, ValueError):
            return self._fator_geral(qual, P, T, X)
        lP, lT, lX = self._grades_em_lista()
        if not (lP[0] <= p <= lP[-1] and lT[0] <= t <= lT[-1] and lX[0] <= x <= lX[-1]):
            return self._fator_geral(qual, P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = _localizar_escalar(lP, p)
        j, b = _localizar_escalar(lT, t)
        l, c = _localizar_escalar(lX, x)
        saida = 0.0
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    saida += wi * wj * wl * F[i + di, j + dj, l + dl]
        return saida

    def _grades_em_lista(self):
        """The three grids as Python lists. Rebuilt when `_garantir` replaces a grid (it replaces the array, not its
        content), hence the check by identity."""
        c = getattr(self, '_listas', None)
        if c is None or c[0] is not self.gP or c[1] is not self.gT or c[2] is not self.gX:
            c = (self.gP, self.gT, self.gX,
                 [float(v) for v in self.gP], [float(v) for v in self.gT], [float(v) for v in self.gX])
            self._listas = c
        return c[3], c[4], c[5]

    def _fator_geral(self, qual, P, T, X):
        """The usual path: arrays or scalars, outside the grid included (widens or raises ForaDoEnvelope)."""
        # The name, not the array: `_montar` replaces `Fmu` and `Fk`, so a reference taken before a widening would point
        # to the old table.
        self._garantir(P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = self._localizar(self.gP, P, 'P')
        j, b = self._localizar(self.gT, T, 'T')
        l, c = self._localizar(self.gX, X, 'x_chave')
        saida = 0.0
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    saida += wi * wj * wl * F[i + di, j + dj, l + dl]
        return saida

    def viscosidade(self, P, T, Z):
        """Mixture viscosity at one node [Pa s]."""
        Z = np.asarray(Z, dtype=float)
        return _mistura(Z, self.mu_puros, self.M) * self._fator(
            'mu', P, T, float(Z[self.ki]))

    def _k_base(self, z):
        """Dilute-gas conductivity of the mixture (Wassiljewa-Mason-Saxena) over the pure components at feed T."""
        from .condutividade_mistura import wassiljewa_mason_saxena
        return wassiljewa_mason_saxena(z, self.k_puros, self.mu_puros, self.M)

    def condutividade(self, P, T, Z):
        """Mixture conductivity at one node [W/(m K)]."""
        Z = np.asarray(Z, dtype=float)
        return self._k_base(Z) * self._fator(
            'k', P, T, float(Z[self.ki]))

    # ------------------------------------------------------------------
    # All nodes at once, for the pressure drop: the pressure recursion is sequential in Python and one call per node
    # was a hotspot (see `viscR_all` in pressure_drop.py). The result is identical to the scalar loop.
    # ------------------------------------------------------------------
    def _localizar_vec(self, grade, v, nome):
        """Vectorized `_localizar` over all nodes."""
        v = np.asarray(v, dtype=float)
        if not np.all(np.isfinite(v)) or v.min() < grade[0] or v.max() > grade[-1]:
            ruim = v[(~np.isfinite(v)) | (v < grade[0]) | (v > grade[-1])]
            raise ForaDoEnvelope(
                f"{nome} = {ruim[:3]} fora do envelope tabelado "
                f"[{grade[0]:.6g}, {grade[-1]:.6g}]. Extrapolar aqui seria "
                f"inventar fisica; alargue o envelope do cenario.")
        i = np.clip(np.searchsorted(grade, v) - 1, 0, len(grade) - 2)
        d = (v - grade[i]) / (grade[i + 1] - grade[i])
        return i, np.clip(d, 0.0, 1.0)

    def _fator_vec(self, qual, P, T, X):
        """Vectorized `_fator` over all nodes."""
        self._garantir(P, T, X)
        F = self.Fmu if qual == 'mu' else self.Fk
        i, a = self._localizar_vec(self.gP, P, 'P')
        j, b = self._localizar_vec(self.gT, T, 'T')
        l, c = self._localizar_vec(self.gX, X, 'x_chave')
        saida = np.zeros(np.shape(i), dtype=float)
        for di, wi in ((0, 1 - a), (1, a)):
            for dj, wj in ((0, 1 - b), (1, b)):
                for dl, wl in ((0, 1 - c), (1, c)):
                    saida += wi * wj * wl * F[i + di, j + dj, l + dl]
        return saida

    def _mistura_vec(self, Z, valores):
        """Vectorized Herning-Zipperer mixing rule over all nodes."""
        Z = np.asarray(Z, dtype=float)
        v = np.asarray(valores, dtype=float)
        bons = np.isfinite(v)
        raiz = np.sqrt(self.M)
        peso = Z[:, bons] * raiz[bons]
        return (peso * v[bons]).sum(axis=1) / np.maximum(peso.sum(axis=1), 1e-300)

    # English names required by the `transport_source` of MixPropertiesCoolPropHEOS (Common_Library).
    def viscosity(self, P, T, Z):
        """English alias of `viscosidade`, for the Common_Library transport_source."""
        return self.viscosidade(P, T, Z)

    def conductivity(self, P, T, Z):
        """English alias of `condutividade`, for the Common_Library transport_source."""
        return self.condutividade(P, T, Z)

    def viscosidade_nos(self, P, T, Z):
        """Viscosity of all nodes at once [Pa s]; P, T: (n,), Z: (n, nc)."""
        Z = np.asarray(Z, dtype=float)
        s = np.maximum(Z.sum(axis=1), 1e-300)
        Y = Z / s[:, None]
        return self._mistura_vec(Y, self.mu_puros) * self._fator_vec(
            'mu', P, T, Y[:, self.ki])


def expansoes_registradas():
    """Widenings of every table built in this process, {scenario signature: count}; written at the end of a run log
    (Main_Design*.py), so that a run in which the envelope had to widen is visible (Fase 3 of the general review)."""
    return {k: t.expansoes for k, t in _CACHE.items()}


def tabela_do_cenario(m_p):
    """Return the table of the scenario, building it the first time.

    The cache is per scenario signature, not per candidate: building costs 200-500 ms and cannot enter the enumeration
    loop.
    """
    comps = list(m_p['COMPONENTS'])
    x_alim = np.asarray(m_p['comp_f'], dtype=float)
    chave = np.atleast_1d(m_p['KEY_COMPONENT_COMP_RET'])[0]
    ki = comps.index(chave)
    T_alim = float(m_p['T'])
    P_alim = float(m_p['P_Feed'])
    P_perm = float(m_p['P_Permeate'])

    mu_cen = m_p.get('MU', None)
    modelo_mu = m_p.get('VISCOSITY_MODEL', 'CoolProp')
    assinatura = (tuple(comps), tuple(np.round(x_alim, 12)), T_alim,
                  P_alim, P_perm, ki, str(m_p.get('EOS', '')),
                  None if mu_cen is None
                  else tuple(np.round(np.asarray(mu_cen, dtype=float), 18)),
                  modelo_mu)
    tab = _CACHE.get(assinatura)
    if tab is not None:
        return tab

    # Envelope. Pressure: rigorous by construction, the clamps of `_update_pressures` keep the permeate <= P_feed and the
    # retentate above the permeate, so P stays in [P_perm, P_feed] (SS3ay.2). Temperature: measured at the grid extremes
    # it cools 24.6 K in the worst case; T_feed - 45 K covers it with margin; otherwise the lookup widens the table.
    tab = TabelaTransporte(
        componentes=comps, M=m_p['M'], T_alim=T_alim,
        P_min=0.90 * P_perm, P_max=1.05 * P_alim,
        T_min=T_alim - 45.0, T_max=T_alim + 10.0,
        x_chave_idx=ki, x_alim=x_alim, mu_puros=mu_cen, modelo_mu=modelo_mu)
    _CACHE[assinatura] = tab
    return tab
