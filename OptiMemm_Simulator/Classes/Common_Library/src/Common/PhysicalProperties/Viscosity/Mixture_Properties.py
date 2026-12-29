#region Title: MixturProperties
# Nature: Common Calculations
# Methodology: Viscosity calculation using old procedures (Calculations_Prop_Viscosity_gas_mix.py)
#              and give the option to use CoolProp library
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#   0.0       13-May-2025     Diego Gabriel Oliva          Proposed
##################################################################################################################
#endregion


import numpy as np

# Reuse of existing physics (procedural)
from .Calculations_Prop_Viscosity_gas_mix import (
    Mean_Viscosity_Mix
)

class MixtureProperties:
    """
    Gas mixture properties.

    This class acts as an OO ADAPTER:
    - Reuses existing physical functions (procedural)
    - Exposes a single interface to the model
    - Allows changing the calculation method without touching the model
    """
    # Esta classe atua como um ADAPTER OO:
    # - Reutiliza funções físicas existentes (procedural)
    # - Expõe uma interface única para o modelo
    # - Permite alterar o método de cálculo sem modificar o modelo
    def __init__(self, components, MU=None, M=None, method="HZ"):
        """
        Parameters
        ----------
        components : list[str]
            List of components (e.g. ["CO2", "CH4"])
            Lista de componentes (ex. ["CO2", "CH4"])
        MU : array-like, optional
            Pure viscosities [Pa.s] (required for HZ)
            Viscosidades puras [Pa.s] (necessário para HZ)
        M : array-like, optional
            Molecular weights [kg/kmol] (required for HZ)
            Pesos moleculares [kg/kmol] (necessário para HZ)
        method : str
            Viscosity method: "HZ" or "CoolProp"
            Método de viscosidade: "HZ" ou "CoolProp"
        """
        self.components = components
        self.MU = MU
        self.M = M
        self.method = method

    # ==========================================================
    # PUBLIC INTERFACE (the ONLY one the model should use)
    # INTERFACE PÚBLICA (a ÚNICA que o modelo deve usar)
    # ==========================================================
    def viscosity(self, mol_fractions, T=None, P=None):
        """
        Returns the mixture viscosity.

        The HFM model only calls this method.
        Retorna a viscosidade da mistura.

        O modelo HFM chama apenas este método.
        """
        if self.method == "HZ":
            return self._viscosity_HZ(mol_fractions)

        elif self.method == "CoolProp":
            return self._viscosity_coolprop(mol_fractions, T, P)

        else:
            raise ValueError(
                f"Unsupported viscosity method: {self.method}"
                f"Método de viscosidade não suportado: {self.method}"
            )

    # ==========================================================
    # INTERNAL IMPLEMENTATIONS
    # IMPLEMENTAÇÕES INTERNAS
    # ==========================================================
    def _viscosity_HZ(self, mol_fractions):
        """
        Mixture viscosity – Herning & Zipperer
        Viscosidade da mistura – Herning & Zipperer
        """
        if self.MU is None or self.M is None:
            raise ValueError(
                "HZ method requires MU and M, individual component viscosity and molecular weigth"
                "Método HZ requer MU e M, viscosidades puras y pesos moleculares"
            )

        soma = np.sum(mol_fractions)
        if soma < 1e-12:
            return np.mean(self.MU)

        return Mean_Viscosity_Mix(
            mol_fractions,
            self.MU,
            self.M
        )

    def _viscosity_coolprop(self, mol_fractions, T, P):
        """True MIXTURE viscosity from CoolProp, at T, P and composition.

        WHAT THIS USED TO BE, AND WHY IT WAS WRONG
        ------------------------------------------
        Until 15-Sep-2026 this method did NOT compute a mixture viscosity at all.
        It flashed each PURE component at the mixture's T and P and took a linear
        mole-fraction average. Two defects at once:

          * the pure component at the mixture pressure can be a different PHASE
            from the mixture. Pure propane at 100 bar and 303 K is a LIQUID while
            the mixture containing it is a gas -- 12x the gas viscosity; n-butane
            at 100 bar, 22.8x;
          * a linear mole-fraction average is not a defensible gas mixing rule.
            Herning-Zipperer, which is what method="HZ" does, is closer.

        So the "CoolProp" option cost the same as the correct implementation and
        returned something WORSE than "HZ". Anyone switching to it believing they
        were improving accuracy got the opposite.

        WHAT IT IS NOW
        --------------
        One `AbstractState` for the MIXTURE, updated with the local composition,
        pressure and temperature. That is CoolProp's own mixture transport model,
        which is the physically correct quantity.

        COST -- READ THIS BEFORE SWITCHING
        ----------------------------------
        ~0.6 ms per call against ~0.007 ms for Herning-Zipperer, and the pressure
        drop evaluates it at every node of every outer iteration. Measured on the
        S2 optimum: the candidate goes from 0.23 s to roughly 1.7 s. Over a
        75,000-candidate enumeration that is days instead of hours. This option
        is for validation and single runs, NOT for enumeration.

        `specify_phase(iphase_gas)` is what makes even 0.6 ms possible: without
        it CoolProp runs a phase stability analysis and a single six-component
        flash at 100 bar costs 44 ms, 328 times more. The gas phase is the
        correct and intended one here -- this model is for gas separation.
        """
        if T is None or P is None:
            raise ValueError(
                "CoolProp method requires T [K] and P [Pa] for viscosity calculations."
            )

        try:
            import CoolProp
            import CoolProp.CoolProp as CP
        except ImportError as exc:
            raise ImportError("CoolProp is not installed.") from exc

        estado = getattr(self, "_estado_mistura", None)
        if estado is None:
            try:
                estado = CP.AbstractState("HEOS", "&".join(self.components))
            except Exception as exc:
                raise ValueError(
                    f"CoolProp could not build a mixture state for "
                    f"{list(self.components)}. The names must be CoolProp "
                    f"canonical ones (e.g. 'CarbonDioxide', not 'CO2'), and the "
                    f"binary interaction parameters must exist for every pair."
                ) from exc
            estado.specify_phase(CoolProp.iphase_gas)
            self._estado_mistura = estado

        y = np.asarray(mol_fractions, dtype=float)
        soma = float(np.sum(y))
        if soma <= 0.0:
            raise ValueError("mol_fractions sum to zero: composition undefined.")
        estado.set_mole_fractions(list(y / soma))
        estado.update(CoolProp.PT_INPUTS, float(P), float(T))
        return float(estado.viscosity())
