#region Title: Permeance
# Nature: Common object
# Methodology: Store permeance data or calculate permeance from permeability and membrane thickness, or evaluate a
#              state-dependent permeance (Arrhenius, Saberi, Saberi with Arrhenius correction)
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#   0.0         14-May-2026     Diego Gabriel Oliva        Proposed
#   1.0         13-Oct-2026     Sabrina de Abreu           Arrhenius and Saberi models (oficial commit 830abdf)
#   1.1         17-Dec-2026     SS3fd                      Brought to the privado unchanged; the HFM evaluates it per
#                                                          control volume (second-order scheme only)
##################################################################################################################
#endregion
"""Fixed and state-dependent membrane permeance models."""

from collections.abc import Mapping

import numpy as np


class MembranePermeance:
    """Represent membrane permeance using SI units.

    Besides the original fixed-permeance and permeability/thickness inputs,
    the class supports Arrhenius temperature dependence and the Saberi
    fugacity-dependent model. Component values always follow ``components``.
    """

    _SABERI_COMPONENTS = ("CarbonDioxide", "Methane")
    _SABERI_PARAMETER_NAMES = (
        "D0_CO2", "D0_CH4", "beta_CO2", "beta_CH4", "kD_CO2",
        "kD_CH4", "F_CO2", "F_CH4", "CH_prime_CO2", "CH_prime_CH4",
        "b_CO2", "b_CH4",
    )

    def __init__(
        self,
        components,
        permeance=None,
        permeability=None,
        thickness=None,
        model=None,
        saberi_parameters=None,
        arrhenius_parameters=None,
        unmodeled_permeance_relations=None,
        temperature_model=None,
    ):
        self.components = list(components)
        if not self.components:
            raise ValueError("components cannot be empty")
        if len(set(self.components)) != len(self.components):
            raise ValueError("components cannot contain duplicates")

        self.model = model
        self.temperature_model = temperature_model
        self.saberi_parameters = (
            dict(saberi_parameters) if saberi_parameters is not None else None
        )
        self.arrhenius_parameters = (
            dict(arrhenius_parameters)
            if arrhenius_parameters is not None else None
        )
        self.unmodeled_permeance_relations = unmodeled_permeance_relations
        self.permeance = None
        self.permeability = None
        self.thickness = thickness

        if model not in (None, "saberi", "arrhenius"):
            raise ValueError("model must be None, 'saberi' or 'arrhenius'")
        if temperature_model not in (None, "arrhenius"):
            raise ValueError("temperature_model must be None or 'arrhenius'")
        if model == "arrhenius" and temperature_model is not None:
            raise ValueError(
                "temperature_model cannot be used when model='arrhenius'"
            )
        if temperature_model is not None and model != "saberi":
            raise ValueError(
                "temperature_model is currently supported with "
                "model='saberi' only"
            )
        if unmodeled_permeance_relations is not None and model != "saberi":
            raise ValueError(
                "unmodeled_permeance_relations requires model='saberi'"
            )

        if model == "arrhenius":
            self._configure_arrhenius(permeance, permeability, saberi_parameters)
            return
        if model == "saberi":
            self._configure_saberi(permeance, permeability, thickness)
            return

        if saberi_parameters is not None or arrhenius_parameters is not None:
            raise ValueError("Model parameters require a state-dependent model")
        self._configure_fixed(permeance, permeability, thickness)

    def _configure_fixed(self, permeance, permeability, thickness):
        if permeance is not None:
            self.permeance = self._component_vector(
                permeance, "permeance", non_negative=True
            )
            if permeability is not None:
                self.permeability = self._component_vector(
                    permeability, "permeability", non_negative=True
                )
            if thickness is not None:
                self.thickness = self._positive_scalar(thickness, "thickness")
            return
        if permeability is not None and thickness is not None:
            self.permeability = self._component_vector(
                permeability, "permeability", non_negative=True
            )
            self.thickness = self._positive_scalar(thickness, "thickness")
            self.permeance = self.permeability / self.thickness
            return
        raise ValueError("Provide either permeance OR permeability + thickness")

    def _configure_arrhenius(self, permeance, permeability, saberi_parameters):
        if permeance is not None or permeability is not None:
            raise ValueError(
                "For model='arrhenius', provide reference permeance through "
                "arrhenius_parameters only"
            )
        if saberi_parameters is not None:
            raise ValueError(
                "saberi_parameters cannot be used with model='arrhenius'"
            )
        if self.arrhenius_parameters is None:
            raise ValueError(
                "arrhenius_parameters is required when model='arrhenius'"
            )
        self._validate_arrhenius_parameters()

    def _configure_saberi(self, permeance, permeability, thickness):
        if permeance is not None or permeability is not None:
            raise ValueError(
                "Do not provide fixed permeance or permeability when "
                "model='saberi'"
            )
        if self.arrhenius_parameters is not None and self.temperature_model is None:
            raise ValueError(
                "arrhenius_parameters requires temperature_model='arrhenius'"
            )
        self.thickness = self._positive_scalar(thickness, "thickness")
        if self.saberi_parameters is None:
            raise ValueError("saberi_parameters is required when model='saberi'")
        self._validate_saberi_parameters()
        self._validate_unmodeled_relations()
        if self.temperature_model == "arrhenius":
            if self.arrhenius_parameters is None:
                raise ValueError(
                    "arrhenius_parameters is required when "
                    "temperature_model='arrhenius'"
                )
            self._validate_arrhenius_parameters(require_reference=False)

    def _component_vector(self, values, name, non_negative=False):
        result = np.asarray(values, dtype=float)
        if result.shape != (len(self.components),):
            raise ValueError(f"{name} must contain one value per component")
        if np.any(~np.isfinite(result)):
            raise ValueError(f"{name} must contain only finite values")
        if non_negative and np.any(result < 0.0):
            raise ValueError(f"{name} must be non-negative")
        return result

    @staticmethod
    def _positive_scalar(value, name):
        try:
            result = float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name} must be a positive finite scalar") from exc
        if not np.isfinite(result) or result <= 0.0:
            raise ValueError(f"{name} must be a positive finite scalar")
        return result

    def _validate_arrhenius_parameters(self, require_reference=True):
        required = ["activation_energy", "reference_temperature"]
        if require_reference:
            required.insert(0, "reference_permeance")
        missing = [
            name for name in required if name not in self.arrhenius_parameters
        ]
        if missing:
            raise ValueError(
                "Missing Arrhenius parameters: " + ", ".join(missing)
            )
        self.arrhenius_parameters["activation_energy"] = self._component_vector(
            self.arrhenius_parameters["activation_energy"],
            "activation_energy",
            non_negative=True,
        )
        if require_reference:
            self.arrhenius_parameters["reference_permeance"] = (
                self._component_vector(
                    self.arrhenius_parameters["reference_permeance"],
                    "reference_permeance",
                    non_negative=True,
                )
            )
        self.arrhenius_parameters["reference_temperature"] = (
            self._positive_scalar(
                self.arrhenius_parameters["reference_temperature"],
                "reference_temperature",
            )
        )
        self.arrhenius_parameters["gas_constant"] = self._positive_scalar(
            self.arrhenius_parameters.get("gas_constant", 8.31446261815324),
            "gas_constant",
        )

    def calculate_arrhenius_correction(self, temperature):
        if not (
            self.model == "arrhenius" or self.temperature_model == "arrhenius"
        ):
            raise ValueError(
                "Arrhenius correction was not configured for this object"
            )
        temperature = np.asarray(temperature, dtype=float)
        if np.any(~np.isfinite(temperature)) or np.any(temperature <= 0.0):
            raise ValueError("temperature must be finite and positive [K]")
        parameters = self.arrhenius_parameters
        inverse_difference = (
            1.0 / temperature - 1.0 / parameters["reference_temperature"]
        )
        if temperature.ndim:
            inverse_difference = np.expand_dims(inverse_difference, axis=-1)
        return np.exp(
            -parameters["activation_energy"]
            / parameters["gas_constant"]
            * inverse_difference
        )

    def calculate_permeance_arrhenius(self, temperature):
        if self.model != "arrhenius":
            raise ValueError(
                "calculate_permeance_arrhenius requires model='arrhenius'"
            )
        return (
            self.arrhenius_parameters["reference_permeance"]
            * self.calculate_arrhenius_correction(temperature)
        )

    def calculate_permeance(self, temperature=None, fugacity=None):
        """Evaluate the configured model for scalar or nodal state inputs."""
        if self.model == "arrhenius":
            if temperature is None:
                raise ValueError("temperature is required for model='arrhenius'")
            return self.calculate_permeance_arrhenius(temperature)
        if self.model == "saberi":
            result = self.calculate_permeance_saberi(fugacity)
            if self.temperature_model == "arrhenius":
                if temperature is None:
                    raise ValueError(
                        "temperature is required for the Arrhenius correction"
                    )
                result = result * self.calculate_arrhenius_correction(temperature)
                result = self._apply_unmodeled_relations(result)
            return result
        return self.permeance

    def _validate_saberi_parameters(self):
        missing = [
            name for name in self._SABERI_PARAMETER_NAMES
            if name not in self.saberi_parameters
        ]
        if missing:
            raise ValueError("Missing Saberi parameters: " + ", ".join(missing))
        for name in self._SABERI_PARAMETER_NAMES:
            value = float(self.saberi_parameters[name])
            if not np.isfinite(value):
                raise ValueError(f"Saberi parameter {name} must be finite")
            self.saberi_parameters[name] = value

    def _validate_unmodeled_relations(self):
        if any(name not in self.components for name in self._SABERI_COMPONENTS):
            raise ValueError(
                "Saberi model requires CarbonDioxide and Methane in components"
            )
        unmodeled = [
            name for name in self.components if name not in self._SABERI_COMPONENTS
        ]
        relations = self.unmodeled_permeance_relations
        if relations is None:
            if unmodeled:
                raise ValueError(
                    "unmodeled_permeance_relations is required for: "
                    + ", ".join(unmodeled)
                )
            self.unmodeled_permeance_relations = {}
            return
        if not isinstance(relations, Mapping):
            raise ValueError("unmodeled_permeance_relations must be a mapping")
        missing = set(unmodeled) - set(relations)
        unexpected = set(relations) - set(unmodeled)
        if missing:
            raise ValueError(
                "Missing permeance relations for: " + ", ".join(sorted(missing))
            )
        if unexpected:
            raise ValueError(
                "Unexpected permeance relations for: "
                + ", ".join(sorted(map(str, unexpected)))
            )
        normalized = {}
        for component in unmodeled:
            relation = relations[component]
            if not isinstance(relation, Mapping):
                raise ValueError(
                    f"Permeance relation for {component} must be a mapping"
                )
            if set(relation) != {"reference", "ratio"}:
                raise ValueError(
                    f"Permeance relation for {component} must contain only "
                    "'reference' and 'ratio'"
                )
            reference = relation["reference"]
            if reference not in self._SABERI_COMPONENTS:
                raise ValueError(
                    f"Permeance relation for {component} must reference "
                    "CarbonDioxide or Methane"
                )
            try:
                ratio = float(relation["ratio"])
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Permeance ratio for {component} must be numerical"
                ) from exc
            if not np.isfinite(ratio) or ratio < 0.0:
                raise ValueError(
                    f"Permeance ratio for {component} must be finite and "
                    "non-negative"
                )
            normalized[component] = {"reference": reference, "ratio": ratio}
        self.unmodeled_permeance_relations = normalized

    def _apply_unmodeled_relations(self, permeance):
        result = np.array(permeance, dtype=float, copy=True)
        for component, relation in self.unmodeled_permeance_relations.items():
            result[..., self.component_index(component)] = (
                relation["ratio"]
                * result[..., self.component_index(relation["reference"])]
            )
        return result

    @staticmethod
    def _expm1_over_x(value):
        value = np.asarray(value, dtype=float)
        result = np.ones_like(value)
        np.divide(np.expm1(value), value, out=result, where=value != 0.0)
        return result

    def calculate_permeance_saberi(self, fugacity):
        """Calculate local Saberi permeances from retentate fugacity [Pa]."""
        if self.model != "saberi":
            raise ValueError(
                "calculate_permeance_saberi requires model='saberi'"
            )
        if fugacity is None:
            raise ValueError("fugacity is required for model='saberi'")
        fugacity = np.asarray(fugacity, dtype=float)
        if fugacity.ndim == 0 or fugacity.shape[-1] != len(self.components):
            raise ValueError("The last fugacity axis must match components")
        if np.any(~np.isfinite(fugacity)) or np.any(fugacity < 0.0):
            raise ValueError("Fugacity must be finite and non-negative")

        i_co2 = self.component_index("CarbonDioxide")
        i_ch4 = self.component_index("Methane")
        p = self.saberi_parameters
        f_co2, f_ch4 = fugacity[..., i_co2], fugacity[..., i_ch4]
        denominator = 1.0 + p["b_CO2"] * f_co2 + p["b_CH4"] * f_ch4
        if np.any(denominator <= 0.0):
            raise ValueError(
                "Saberi competitive-sorption denominator must be positive"
            )
        co2_sorption = (
            p["kD_CO2"]
            + p["F_CO2"] * p["CH_prime_CO2"] * p["b_CO2"] / denominator
        )
        ch4_sorption = (
            p["kD_CH4"]
            + p["F_CH4"] * p["CH_prime_CH4"] * p["b_CH4"] / denominator
        )
        x_co2 = p["beta_CO2"] * f_co2 * co2_sorption
        q_co2 = (
            p["D0_CO2"] / self.thickness * co2_sorption
            * self._expm1_over_x(x_co2)
        )
        x_ch4 = p["beta_CH4"] * f_co2 * co2_sorption
        q_ch4 = (
            p["D0_CH4"] / self.thickness * np.exp(x_ch4) * ch4_sorption
        )
        result = np.zeros(fugacity.shape, dtype=float)
        result[..., i_co2], result[..., i_ch4] = q_co2, q_ch4
        return self._apply_unmodeled_relations(result)

    def component_index(self, component):
        return self.components.index(component)

    def component_permeance(self, component):
        if self.permeance is None:
            raise ValueError(
                "Permeance depends on state; call calculate_permeance()"
            )
        return self.permeance[self.component_index(component)]

    def component_permeability(self, component):
        if self.permeability is None:
            raise ValueError("Permeability data was not provided")
        return self.permeability[self.component_index(component)]

    def summary(self):
        print("Permeance")
        print("----------")
        print("components:", self.components)
        if self.model in ("saberi", "arrhenius"):
            print("model:", self.model)
            if self.model == "saberi":
                print("thickness [m]:", self.thickness)
            print("permeance: state-dependent; not calculated yet")
            return
        if self.thickness is not None:
            print("thickness [m]:", self.thickness)
        print()
        for index, component in enumerate(self.components):
            print(component)
            if self.permeability is not None:
                print("  permeability:", self.permeability[index])
            print("  permeance:", self.permeance[index])
            print()
