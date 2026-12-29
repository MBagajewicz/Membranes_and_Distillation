#region Title: Stream
# Nature: Common object
# Methodology: Define streams to be used as input or output of some equipment
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#   0.0         13-May-2025     Diego Gabriel Oliva        Proposed
##################################################################################################################
#endregion

import numpy as np

class Stream:
    """
    Material stream used to connect unit operations.
    """

    def __init__(
        self,
        flow,
        composition,
        pressure,
        temperature,
        components,
        viscosity,
        molecularweight
    ):

        # Total molar flow rate [mol/s]
        self.flow = float(flow)

        # Mole fraction vector (must sum to 1)
        self.composition = np.asarray(composition, dtype=float)

        # Stream pressure [Pa]
        self.pressure = pressure

        # Stream temperature [K]
        self.temperature = temperature

        # List of components (order must match composition)
        self.components = list(components)

        # Dynamic viscosity of each component [Pa·s]
        self.viscosity = viscosity

        # Molecular weight of each component [kg/mol]
        self.molecularweight = molecularweight

    # ---------------------------
    # utilities
    # ---------------------------

    def component_index(self, comp):

        # Returns the index of a component in the component list
        return self.components.index(comp)

    def component_flow(self, comp):

        # Returns molar flow of a specific component [mol/s]

        i = self.component_index(comp)

        return self.flow * self.composition[i]

    def component_flows(self):

        # Returns molar flow of all components [mol/s]

        return self.flow * self.composition

    # ---------------------------
    # representation
    # ---------------------------

    def summary(self):

        # Prints a summary of the stream properties

        print("Stream")
        print("------")

        print("flow [mol/s]:", self.flow)
        print("pressure [Pa]:", self.pressure)
        print("temperature [K]:", self.temperature)

        print("viscosity [Pa s]:", self.viscosity)
        print("molecular weight [kg/mol]:", self.molecularweight)        

        # Print composition of each component
        for c, x in zip(self.components, self.composition):

            print(f"{c}: {x}")