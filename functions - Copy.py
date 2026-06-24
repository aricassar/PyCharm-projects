import numpy as np

def calc_gamma(T_eV, particle='proton'):
    """
    Calculate relativistic gamma from kinetic energy.

    Parameters
    ----------
    T_eV : float
        Kinetic energy [eV]
    particle : str
        Particle type

    Returns
    -------
    gamma : float
    """

    rest_energy = {
        'proton': 938.272e6,      # eV
        'electron': 0.51099895e6  # eV
    }

    gamma = 1.0 + T_eV / rest_energy[particle]

    return gamma

def calc_beta(gamma):
    """
    Calculate relativistic beta = v/c
    """
    return np.sqrt(1.0 - 1.0 / gamma**2)

def calc_velocity(beta):
    """
    Calculate velocity [m/s]
    """
    c = 299792458.0
    return beta * c

def calc_emittance(beta, gamma, e_norm):

    return e_norm/( beta * gamma )

def calc_lambda(f):

    c = 299792458.0

    return c/f

def calc_FODO_beta_min_max(phase_cell, fodo_len):

    sin_h_p_cell = np.sin(phase_cell*np.pi/360)
    sin_p_cell = np.sin(phase_cell * np.pi * 2/ 360)
    print(phase_cell, fodo_len,sin_h_p_cell)

    beta_min = (1 - sin_h_p_cell) * fodo_len / sin_p_cell

    beta_max = (1 + sin_h_p_cell) * fodo_len / sin_p_cell

    return beta_min, beta_max

def calc_quad_f(len_cell, phase_cell):

    focus_len = len_cell / (4 * np.sin(phase_cell * np.pi / 360))

    return focus_len

def calc_longitudinal_focusing(lam, N, E0, T, phi_s, beta, gamma):

    q = 1.602e-19
    m = 1.67262e-27
    c = 299792458.0


    numerator = np.pi * q * lam * (N ** 2) * E0 * T * np.sin(phi_s)

    denominator = m * (c ** 2) * beta * (gamma ** 3)

    D_RF = numerator / denominator

    return D_RF

def calc_energy_gain(q, E0, Tt_factor, phi_s):

    return q * E0 * Tt_factor * np.cos(np.deg2rad(phi_s))

def calc_theta_0_p2(ph_cell, dRF):

    phase_FODO = np.sqrt(((ph_cell**2) - dRF) * 8 * (np.pi **2))

    return phase_FODO

def calc_quad_strength_G(phase_FODO, Lambda, N, Beta_rel, fill_factor, m_o, gamma_rel):

    q = 1.602e-19
    c = 299792458.0

    X_ = (4/np.pi) * np.sin(np.pi * fill_factor * 0.5)
    theta_0_p2 = phase_FODO * 2 * np.pi * np.sqrt(2)

    numerator = theta_0_p2 * m_o * c * gamma_rel
    denominator = q * Lambda**2 * N**2 * Beta_rel * X_

    return numerator / denominator

def calc_quad_K(G, beta_rel, gamma_rel):

    q = 1.602e-19
    m = 1.67262e-27
    c = 299792458.0

    numerator = q * G
    denominator = m * c * beta_rel * gamma_rel

    return numerator / denominator

def matrix_quad_focusing(K, l):
    sqK = np.sqrt(K)
    C_term = np.cos(sqK * l)
    S_term = np.sin(sqK * l)

    m11 = C_term
    m12 = S_term / sqK
    m21 = -1 * sqK * S_term
    m22 = C_term

    q_focusing_mat = np.array([[m11, m12], [m21, m22]])

    return q_focusing_mat

def matrix_quad_defocusing(K, l):
    sqK = np.abs(np.sqrt(K))
    CH_term = np.cosh(sqK * l)
    SH_term = np.sinh(sqK * l)

    m11 = CH_term
    m12 = SH_term / sqK
    m21 = sqK * SH_term
    m22 = CH_term

    q_defocusing_mat = np.array([[m11, m12], [m21, m22]])

    return q_defocusing_mat

def matrix_drift(l):

    m11 = 1
    m12 = l
    m21 = 0
    m22 = 1

    drift_mat = np.array([[m11, m12], [m21, m22]])

    return drift_mat

def matrix_cavity(gamma, beta, E_0, Tt_factor, phi_s):

    c = 299792458.0
    m = 1.67262e-27
    q = 1.602e-19

    f_g_nom = gamma**3 * beta**2 * m * c**2
    f_g_denom = np.pi * q * E_0 * Tt_factor * np.sin(phi_s)

    f_g = f_g_nom / f_g_denom

    cavity_matrix = np.array([[1 , 0],[1/f_g, 0]])

    return cavity_matrix


if __name__ == '__main__':

    calc_FODO = 1

    if calc_FODO == 1:

        T = 2e6  # 2 MeV proton beam
        unit_len = 0.0084

        gamma = calc_gamma(T, 'proton')
        beta = calc_beta(gamma)
        e_abs = calc_emittance(beta, gamma, 0.03)
        velocity = calc_velocity(beta)
        lamda = calc_lambda(750e6)

        beta_min, beta_max = calc_FODO_beta_min_max(60, lamda * beta * 2)
        quad_f = calc_quad_f(lamda * beta * 2, 60)

        G = calc_quad_strength_G(phase_FODO = np.deg2rad(60), Lambda = lamda, N = 2, Beta_rel = beta, fill_factor = 2/6, m_o = 1.67262e-27, gamma_rel = gamma)
        quad_K = calc_quad_K(G, beta, gamma)

        f_quad_mat = matrix_quad_focusing(quad_K, unit_len)
        df_quad_mat = matrix_quad_defocusing(quad_K, unit_len)
        drift_mat = matrix_drift(unit_len)
        transfer_matrix = drift_mat @ df_quad_mat @ drift_mat @ drift_mat @ f_quad_mat @ drift_mat
        transfer_matrix_trace = np.trace(transfer_matrix)
        phase_adv = np.arccos(transfer_matrix_trace/2)

        beta_matched = transfer_matrix[0,1] / np.sin(phase_adv)
        alpha_matched = (transfer_matrix[0,0] - transfer_matrix[1,1])/ (2 * np.sin(phase_adv))

        print(f'Kinetic energy : {T:.0f} eV')
        print(f'Gamma          : {gamma:.20f}')
        print(f'Beta           : {beta:.20f}')
        print(f'Emittance      : {e_abs:.6f} mm.mrad')
        print(f'Velocity       : {velocity:.6f} mm.mrad')
        print(f'Lambda         : {lamda:.6f} m')
        print(f'Beta.Lambda    : {lamda*beta:.6f} m')
        print(f'Beta_min       : {beta_min:.6f} m')
        print(f'Beta_max       : {beta_max:.6f} m')
        print(f'Quad focus len : {quad_f:.6f}')
        print(f'Quad Stren G   : {G:.6f}')
        print(f'Quad fact K    : {quad_K:.6f}')
        print(f'Transfer mat   : {transfer_matrix}')
        print(f'Trans mat trace: {transfer_matrix_trace:.6f}')
        print(f'Phase advance  : {phase_adv:.6f} rad , {np.rad2deg(phase_adv):.6f} deg')
        print(f'Beta_matched   : {beta_matched:.6f} m')
        print(f'Alpha_matched  : {alpha_matched:.6f} m')

    ############### Including acceleration cavities #############################

    print('\n###################################################################\n')
    print('Including longitudinal focusing')
    print('\n###################################################################\n')

    T0 = 2e6  # 2 MeV proton beam
    unit_len = 0.0084

    charge = 1
    cavities_per_cell = 1
    distance_between_cavities = unit_len * (6)

    cavity_V_max = 1e6
    Tt_factor = 1
    phi_sync = -30      #deg
    Num_of_cells = 1
    ph_cell = 60
    e_norm = 0.03
    RF_f = 750e6

    dict_Q1 = {}
    dict_Q2 = {}

    T = 0

    for i in list(range(Num_of_cells + 1)):
        print(f'i: {i}')

        lamda = calc_lambda(RF_f)

        if i == 0:
            T_Q1 = T0
            T_Q2 = T0
        else:
            T_Q1 = T_Q2

        T_Q2 += calc_energy_gain(charge, cavity_V_max, Tt_factor, phi_sync)

        dict_Q1['Energies'] = T_Q1
        dict_Q2['Energies'] = T_Q2

        dict_Q1['gamma_rel'] = calc_gamma(T_Q1, 'proton')
        dict_Q2['gamma_rel'] = calc_gamma(T_Q2, 'proton')
        gamma = calc_gamma(T, 'proton')

        dict_Q1['beta_rel'] = calc_beta(dict_Q1['gamma_rel'])
        dict_Q2['beta_rel'] = calc_beta(dict_Q2['gamma_rel'])
        beta = calc_beta(gamma)

        dict_Q1['e_abs'] = calc_emittance(dict_Q1['beta_rel'], calc_beta(dict_Q1['gamma_rel']), e_norm)
        dict_Q2['e_abs'] = calc_emittance(dict_Q1['beta_rel'], calc_beta(dict_Q1['gamma_rel']), e_norm)
        e_abs = calc_emittance(beta, gamma, e_norm)

        dict_Q1['velocity'] = calc_velocity(dict_Q1['beta_rel'])
        dict_Q2['velocity'] = calc_velocity(dict_Q2['beta_rel'])
        velocity = calc_velocity(beta)

        D_RF = calc_longitudinal_focusing(lam=lamda, N=cavities_per_cell, E0=cavity_V_max, T=Tt_factor,
                                                           phi_s=np.deg2rad(phi_sync), beta=beta, gamma=gamma)
        #
        # if i >0:
        #     longitudinal_focusing = calc_longitudinal_focusing(lam = lamda, N = cavities_per_cell, E0 = cavity_V_max, T = Tt_factor, phi_s = np.deg2rad(phi_sync), beta = beta, gamma = gamma)
        # else:
        #     longitudinal_focusing = 0

        theta_0p2 = calc_theta_0_p2(np.deg2rad(ph_cell), D_RF)

        G = calc_quad_strength_G(phase_FODO=theta_0p2 / (2 * np.pi * np.sqrt(2)), Lambda=lamda, N=2, Beta_rel=beta, fill_factor=2 / 6, m_o=1.67262e-27,
                                 gamma_rel=gamma)

        quad_K = calc_quad_K(G, beta, gamma)

        f_quad_mat = matrix_quad_focusing(quad_K, unit_len)
        df_quad_mat = matrix_quad_defocusing(quad_K, unit_len)
        drift_mat = matrix_drift(unit_len)
        cavity_mat = matrix_cavity(gamma, beta, cavity_V_max, Tt_factor, phi_sync)

        # for cell with 2 accelerating cavities:
        # ld - QF - ld - C - ld - QD - ld - C

        # transfer_matrix = cavity_mat @ drift_mat @ df_quad_mat @ drift_mat @ cavity_mat @ drift_mat @ f_quad_mat @ drift_mat
        transfer_matrix = drift_mat @ df_quad_mat @ drift_mat @ cavity_mat @ drift_mat @ f_quad_mat @ drift_mat
        transfer_matrix_trace = np.trace(transfer_matrix)
        phase_adv = np.arccos(transfer_matrix_trace / 2)

        beta_matched = transfer_matrix[0, 1] / np.sin(phase_adv)
        alpha_matched = (transfer_matrix[0, 0] - transfer_matrix[1, 1]) / (2 * np.sin(phase_adv))

        # travel_time_list = []
        # for Energy in T_list:
        #     velocity = calc_velocity(calc_beta(calc_gamma(Energy, 'proton')))
        #     travel_time_list.append(velocity * distance_between_cavities)



        print(f'beta    : {beta}')
        print(f'gamma    : {gamma}')
        print(f'RF focusing    : {D_RF}')
        print(f'Quad Stren G   : {G:.6f}')
        print(f'Quad fact K    : {quad_K:.6f}')
        print(f'Transfer mat   : {transfer_matrix}')
        print(f'Trans mat trace: {transfer_matrix_trace:.6f}')
        print(f'Phase advance  : {phase_adv:.6f} rad , {np.rad2deg(phase_adv):.6f} deg')
        print(f'Beta_matched   : {beta_matched:.6f} m')
        print(f'Alpha_matched  : {alpha_matched:.6f} m')
        print(f'RF focusing    : {D_RF}')
        # print(f'travel time    : {travel_time_list}')