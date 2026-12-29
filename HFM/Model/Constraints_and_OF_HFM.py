###################################################################################################################
# region Titles and Header
# Nature: Here we put the constraints and Objective Function used in Set Trimming
# methodology
# Methodology: Set trimming
##################################################################################################################
# VERSION        DATE            AUTHOR                    DESCRIPTION OF CHANGES MADE
#   0.0          2024            Diego Oliva               Original
#   0.2          01-Dec-2024     Mariana Mello             Add constraints
#   0.3          03-Mar-2025     Mariana Mello             Changes after add options of tube and shell methods
#   0.4          23-Apr-2025     Mariana Mello             Update to fix error and add constraint Fmin
#   0.5          12-May-2025     Mariana Mello             Changed name from 'pd' to 'm_p'
#   0.6          29-Dec-2026     João Tupinambá            max_xret_proxy: minimum area of OptiMemm (never cuts a design
#                                                          that meets the retentate limit) in place of the estimate
##################################################################################################################
# INPUT: Define Constraints as def and return + or - values depending the > or < inequality
##################################################################################################################
# INSTRUCTIONS
# Add python functions (def)  for each constraint defined in the "Examples_Repository.py" dictionary
#                          named Model_Declarations['Active_Constraints_List']
# Then add an Objective Function to be minimized before declared in:
#                            Model_Declarations['Standard_Objective_Function']['Equation_Name']
# Finally, add the Lower Bound x
# endregion
############################################################################################

##################################################################################################################
# region Import Library
from math import pi
import numpy as np
import ast
from HFM.Calculations import (
Calculations_HFM_Area,
Calculations_HFM_Recovery,
Calculations_HFM_Nf,
Calculations_HFM_Min_Thickness,
Calculations_HFM_Min_Area_XR_Comp,
Calculations_HFM_Fugacity_Area_Cuts
)
# from Common_Equations_HEX import Calculations_HEX_LMTD, Calculations_HEX_heatload
# endregion
##################################################################################################################

##################################################################################################################
# region Constraints
# Negatives survive

# def dfo_dfi(L,D,dfo,dfi,Void_Frac,m_p):
#     # dfi < dfo
#     fun_val = dfi-dfo + 1e-6 # +1e-6 to remove equal diameters
#     return fun_val

def LD_LB_UB(L,D,dfo_esp,Void_Frac,m_p):
    # Lower bound on L/Ds
    L = L.astype(np.float64)
    D = D.astype(np.float64)

    fun_val_lb = m_p['LDLB'] - L / D
    fun_val_up = L/D -m_p['LDUB']
    return np.array([fun_val_lb, fun_val_up])

# def HFM_shell_velocity(L,D,dfo_esp,Void_Frac,m_p): #todo
#     Ntf = Calculations_HFM_Nf.Number_of_fibers(D,dfo,Void_Frac)
#     vel_s = Calculations_HFM_Velocity_Shell(molar_flow_shell, comp_shell, M, rho, D, dfo, Ntf)
#     return vel_s

def max_xret_proxy(L,D,dfo_esp,Void_Frac,m_p):
    # Area cut. A_floor is the smallest area with which any module could bring the key component down to its limit in
    # the retentate, under the best possible conditions. A candidate with less area cannot meet the limit and is
    # removed before the simulation; a candidate with more area may or may not meet it, and is kept.
    # Returns A_floor - Area: positive = removed.
    # The limit is the one of the enumeration (MAX_COMP_RET AND MAX_REC_PERM[0]); X_RET_KEY_MAX_PROXY is not used.
    # The permeance is S / esp, so there is one floor per wall thickness.
    # With fugacity: Calculations_HFM_Fugacity_Area_Cuts; with partial pressures: Rayleigh floor.
    L = L.astype(np.float64)
    D = D.astype(np.float64)
    Void_Frac = Void_Frac.astype(np.float64)
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    esp = np.array([t[1] for t in dfo_esp_list], dtype=np.float64)

    Ntf = Calculations_HFM_Nf.Number_of_fibers(D, dfo, Void_Frac)
    Area = Ntf * pi * dfo * L

    Key_Comp_index = m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_COMP_RET'])
    x_max, loss_max = m_p['MAX_COMP_RET AND MAX_REC_PERM']

    A_floor = np.zeros(Area.shape)      # 0 = nothing is removed
    for e in np.unique(esp):
        Q = np.asarray(m_p['S'], dtype=np.float64) / e
        # Pressure ranges where the fugacity coefficients are sampled. A loss limit of 1 (no limit) would divide by
        # zero in a diagnostic of the cut; the floor itself does not depend on it.
        m_p_cut = {**m_p, 'Q': Q, 'MAX_LOSS_PERM': min(loss_max, 0.99), 'UseFugacity': m_p.get('UseFugacity', True),
                   'EOS': m_p.get('EOS', 'PR'), 'MAX_DP_RET': m_p.get('MAX_DP_RET', 0.1 * m_p['P_Feed']),
                   'MAX_P_PERM': m_p.get('MAX_P_PERM', m_p['P_Feed'])}
        floor = Calculations_HFM_Fugacity_Area_Cuts.area_floor(m_p_cut, f'esp {e}', Key_Comp_index, x_max)
        if floor is None:      # partial pressures
            floor = Calculations_HFM_Min_Area_XR_Comp.compute_rayleigh_area_floor(
                Q=Q, Pf=m_p['P_Feed'], F_f=m_p['f_total'], x_feed=m_p['comp_f'], Key_Comp_index=Key_Comp_index,
                x_key_max=x_max)[0]
        A_floor[esp == e] = floor
    return A_floor - Area

def esp_LB_UB(L,D,dfo_esp,Void_Frac,m_p):
    # Lower and Upper bounds on L/Ds
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    esp = np.array([t[1] for t in dfo_esp_list], dtype=np.float64)
    delta_esp = np.round(np.unique(esp)[1] - np.unique(esp)[0],7)

    esp_min = Calculations_HFM_Min_Thickness.Min_Thickness(m_p['P_Feed'], m_p['P_Permeate'], dfo, m_p['E'], m_p['nu'], m_p['degradation_factor'], m_p['safety_factor'])
    fun_val_lb = esp_min - esp
    fun_val_up = - (esp_min - (esp)) - delta_esp # GOES FOR NEXT ESP IN THE SET OF ESPS FOR THAT DIAMETER
    # fun_val_up = - (esp_min - (esp)) - 0.05 * esp_min # MUCH FASTER, BUT MUST CHECK IF THERE WILL BE CANDIDATES, IF NOT, ADJUST THE VALUE MULTIPLYING ESP_MIN
    # esp_min <= esp <= delta_esp
    return np.array([fun_val_lb, fun_val_up])
######################################################################################################################

# region LB function

# -------------------------------------------------------------------------------------------------------------------
# Lower Bound Function
# --------------------------------------------------------------------------------------------------------------------

def Max_comp_ret_AND_Max_rec_perm(L,D,dfo_esp,Void_Frac,m_p):
    # Lower bound on recovery
    # N_partitions = m_p['N_Partitions']
    # Dz = L / N_partitions
    L = L.astype(np.float64)
    D = D.astype(np.float64)
    Void_Frac = Void_Frac.astype(np.float64)
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    esp = np.array([t[1] for t in dfo_esp_list], dtype=np.float64)
    dfi = dfo - 2*esp

    Ntf = Calculations_HFM_Nf.Number_of_fibers(D,dfo,Void_Frac)
    # Key_Comp_index = m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_RECOVERY'])
    recoveries = Calculations_HFM_Recovery.model_HFM_Recovery(L,D,dfo,dfi,Void_Frac,m_p,Ntf)
    print(f'Comp Ret {m_p['COMPONENTS'][m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_COMP_RET'])]}: {recoveries[0]}'
          f' \nRecovery Perm {m_p['COMPONENTS'][m_p['COMPONENTS'].index(m_p['KEY_COMPONENT_RECOVERY_PERM'])]}: {recoveries[1]}')
    fun_val = recoveries - m_p['MAX_COMP_RET AND MAX_REC_PERM']
    return [fun_val]

def LB_HFM(L,D,dfo_esp,Void_Frac,m_p):
    # Lower bound using the Area
    L = L.astype(np.float64)
    D = D.astype(np.float64)
    Void_Frac = Void_Frac.astype(np.float64)
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    Ntf=Calculations_HFM_Nf.Number_of_fibers(D,dfo,Void_Frac)
    LB = Calculations_HFM_Area.HFM_area(dfo, L, Ntf)
    return LB

# endregion
######################################################################################################################

# region Objective Functions

def LB_Gen():
    # Lower bound -
    pass

def AREA_OF(L,D,dfo_esp,Void_Frac,m_p):
    L = L.astype(np.float64)
    D = D.astype(np.float64)
    Void_Frac = Void_Frac.astype(np.float64)
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    Ntf=Calculations_HFM_Nf.Number_of_fibers(D,dfo,Void_Frac)
    Area = Calculations_HFM_Area.HFM_area(dfo, L, Ntf)
    return Area

def CAPEX_OF(L,D,dfo_esp,Void_Frac,m_p):
    L = L.astype(np.float64)
    D = D.astype(np.float64)
    Void_Frac = Void_Frac.astype(np.float64)
    dfo_esp_list = [ast.literal_eval(t) for t in dfo_esp]
    dfo = np.array([t[0] for t in dfo_esp_list], dtype=np.float64)
    Ntf=Calculations_HFM_Nf.Number_of_fibers(D,dfo,Void_Frac)
    Area = Calculations_HFM_Area.HFM_area(dfo, L, Ntf)
    Costm2=m_p['COST_PER_M2']
    CAPEX=Calculations_HFM_CAPEX.HFM_area(Costm2,Area)
    return Area
# endregion
##################################################################################################################
