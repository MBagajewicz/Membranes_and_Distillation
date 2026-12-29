#
#region Titles and Header
# Nature: Optimization
# Methodology: Set trimming
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#  0.0        06-Nov-2025     João Tupinambá               Proposed
#  0.1        23-Mar-2026     Diego Oliva                  Proposed
#  0.2        26-Oct-2026     Mariana Mello                Simulation split into Simulate_HFM; add model_HFM_Outlet
#  0.3        29-Dec-2026     João Tupinambá               HFM_Chu_V0.2.0 (first-order upwind) replaced by the
#                                                          OptiMemm simulator (second order), folder OptiMemm_Simulator
##################################################################################################################
# INSTRUCTIONS
# Simulate_HFM simulates one candidate. model_HFM_Recovery returns [molar fraction of KEY_COMPONENT_COMP_RET in the
# retentate, fraction of KEY_COMPONENT_RECOVERY_PERM lost to the permeate] and model_HFM_Outlet the outlet streams, both
# as before. The permeance is still S / wall thickness.
# Optional entries of Model_Parameters, with the value used when the example does not give them:
#   UseFugacity (True)          driving force in fugacities; False = partial pressures, as in the former model
#   EOS ('PR')                  'PR' or 'HEOS'
#   AXIAL_SCHEME ('second_order')   'upwind' gives the first-order scheme of the former model
#   SIM_TIME_BUDGET_S (10), iteration_tolerance (1e-6), max_num_iterations (2000), solver_tolerance (1e-6),
#   ENERGY_CONVERGENCE_TOL (1e-2), K_POLYMER (0.2), SUPPORT_POROSITY (0.5)
# EnthalpyMode belonged to the former model and is not used.
##################################################################################################################
#endregion

#region Import Library
import os
import sys
import numpy as np

# Only the two libraries of the simulator enter the path: they have no package named 'HFM' or 'OptiCode'
_root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'OptiMemm_Simulator')
for _folder in ('HFM/Models_Library/HFM_Library/src', 'Classes/Common_Library/src'):
    _path = os.path.abspath(os.path.join(_root, *_folder.split('/')))
    if _path not in sys.path:
        sys.path.append(_path)

from Simulator_HFM.Simulator_Run_HFM import SimulatorRunHFM
from Simulator_HFM.Simulator_Geometry_HFM import SimulatorGeometryHFM
from Common.Streams.Streams import Stream
from Common.MembraneProperties.Membrane_Permeance import MembranePermeance
#endregion

#region Calculations

def Simulate_HFM(L,D,dfo,dfi,Void_Frac,m_p,Ntf):
    """
    Simulate one membrane module and return the results object of the simulator.

    L, D       length and shell diameter of the module (m)
    dfo, dfi   outer and inner diameter of the fibers (m)
    Void_Frac  void fraction of the shell (-)
    m_p        Model_Parameters of the example
    Ntf        number of fibers

    Main fields of the result (index 0 = feed end, index -1 = closed end of the fibers):
    feasible           False = no solution, or not resolved; infeasible_reason says why
    FRet, ZRet         flow (mol/s) and mole fractions of the retentate; it leaves at index -1
    FPerm, ZPerm       flow (mol/s) and mole fractions of the permeate; it leaves at index 0
    PRetCell, PPermCell   pressures (Pa);  T_ret, T_per   temperatures (K), if Energy_bool is True
    """

    # The whole fiber wall is taken as the selective layer: permeance = permeability S / wall thickness
    thickness = float(np.ravel((dfo - dfi) / 2)[0])

    sim = SimulatorRunHFM()

    sim.set_feed(Stream(flow=m_p['f_total'],                # mol/s
                        composition=m_p['comp_f'],
                        pressure=m_p['P_Feed'],             # Pa
                        temperature=m_p['T'],               # K
                        components=m_p['COMPONENTS'],
                        viscosity=m_p['MU'],                # Pa s
                        molecularweight=m_p['M']))          # kg/mol

    sim.set_membrane_permeance(MembranePermeance(components=m_p['COMPONENTS'],
                                                 permeability=m_p['S'],       # mol/(m Pa s)
                                                 thickness=thickness))        # m

    sim.geometry = SimulatorGeometryHFM(LSingleMembrane=L, DiamShell=D, DiamFiber_o=dfo, DiamFiber_i=dfi, NFibers=Ntf,
                                        Void_Frac=Void_Frac, NCells=m_p['N_Partitions'])

    sim.PPerm = m_p['P_Permeate']

    # Physics
    sim.energy = m_p['Energy_bool']
    sim.pressure_drop = m_p['Pressure_Drop_bool']
    sim.use_fugacity = m_p.get('UseFugacity', True)
    sim.eospackage = m_p.get('EOS', 'PR')
    sim.VISCOSITY_METHOD = 'HZ'
    sim.heat_transfer_coef = m_p['U']                       # W/(m2 K); None = calculated in each volume
    sim.K_POLYMER = m_p.get('K_POLYMER', 0.2)               # W/(m K)
    sim.SUPPORT_POROSITY = m_p.get('SUPPORT_POROSITY', 0.5)
    sim.calculate_dew_temperature = False

    # Numerical scheme and tolerances
    sim.axial_scheme = m_p.get('AXIAL_SCHEME', 'second_order')
    sim.time_budget_s = m_p.get('SIM_TIME_BUDGET_S', 10)
    sim.iteration_tolerance = m_p.get('iteration_tolerance', 1e-6)
    sim.max_num_iterations = m_p.get('max_num_iterations', 2000)
    sim.solver_tolerance = m_p.get('solver_tolerance', 1e-6)
    sim.ENERGY_CONVERGENCE_TOL = m_p.get('ENERGY_CONVERGENCE_TOL', 1e-2)

    return sim.run()

def model_HFM_Outlet(L,D,dfo,dfi,Void_Frac,m_p,Ntf):
    """
    Outlet streams of the membrane, used to feed the column (HFM_DC_2FEEDS). Flows in mol/s, mole fractions in the
    order of COMPONENTS. Stops with an error if the module has no solution, because there would be nothing to send.
    """
    results = Simulate_HFM(L,D,dfo,dfi,Void_Frac,m_p,Ntf)

    if not results.feasible:
        raise RuntimeError(f'Membrane outlet not available: {results.infeasible_reason}')

    return {
        'perm_flow': results.FPerm[0],
        'perm_comp': np.asarray(results.ZPerm[0]),
        'ret_flow': results.FRet[-1],
        'ret_comp': np.asarray(results.ZRet[-1])
    }

def model_HFM_Recovery(L,D,dfo,dfi,Void_Frac,m_p,Ntf):
    """
    The two values compared with 'MAX_COMP_RET AND MAX_REC_PERM' in the enumeration:
    [mole fraction of KEY_COMPONENT_COMP_RET in the retentate, fraction of KEY_COMPONENT_RECOVERY_PERM that is lost
    to the permeate]. A candidate without a solution returns [1, 1], which does not meet the limits.
    """

    results = Simulate_HFM(L,D,dfo,dfi,Void_Frac,m_p,Ntf)

    if not results.feasible:
        # Molar fraction and loss equal to 1 reject the candidate. Out of time or not converged is not a proof of
        # infeasibility, so the message tells the two cases apart.
        unresolved = getattr(results, 'timed_out', False) or getattr(results, 'errored', False)
        print('Simulation UNRESOLVED (not proven infeasible)' if unresolved else 'Simulation without a solution')
        return np.array([1.0, 1.0])

    # Loss = flow of the component in the permeate outlet / flow in the feed
    Key_Comp_index_Perm = m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_RECOVERY_PERM'])
    Key_Comp_index_Ret = m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_COMP_RET'])
    Rec_Perm = ((results.FPerm[0] * results.ZPerm[0][Key_Comp_index_Perm])
                / (results.FRet[0] * results.ZRet[0][Key_Comp_index_Perm]))
    X_ret_key = results.ZRet[-1][Key_Comp_index_Ret]

    print("======== Membrane outlet ========")
    print("Retentate flow:", results.FRet[-1])
    print("Retentate composition:", results.ZRet[-1])
    print("Permeate flow:", results.FPerm[0])
    print("Permeate composition:", results.ZPerm[0])

    return np.array([float(X_ret_key), float(Rec_Perm)])

#endregion
