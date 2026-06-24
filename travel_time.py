import numpy as np
import matplotlib.pyplot as plt

from functions import *

if __name__ == '__main__':

    T0 = 2e6  # 2 MeV proton beam
    e_norm = 0.03
    RF_f = 750e6
    RF_period = 1.0/RF_f
    lamda = calc_lambda(RF_f)
    charge = 1

    # for cell with 1 accelerating cavity, length of Cavity = 0
    # ld - QF - ld - C - ld - QD - ld -

    unit_len = 0.0084 # ~ 2 * beta * lambda / 6

    cavities_per_cell = 1
    cavity_V_max = 1e5
    Tt_factor = 1
    phi_sync = -30      #deg
    
    distance_between_cavities = unit_len * (6)
    Num_of_cells = 20
    ph_cell = 60

    dict_Q1 = {}
    dict_Q2 = {}
    phases = []

    T = 0

    for i in list(range(Num_of_cells)):
        print(f'i: {i}')

        if i == 0:
            T = T0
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

        dict_Q1['t_travel_next_cavity'] = distance_between_cavities / dict_Q1['velocity']
        dict_Q2['t_travel_next_cavity'] = distance_between_cavities / dict_Q2['velocity']

        dict_Q1['phase_arrival_next_cavity'] = ((dict_Q1['t_travel_next_cavity'] % RF_period) * 360 / RF_period)
        dict_Q2['phase_arrival_next_cavity'] = ((dict_Q2['t_travel_next_cavity'] % RF_period) * 360 / RF_period) 

        phases.append(dict_Q2['phase_arrival_next_cavity'])

        # D_RF = calc_longitudinal_focusing(lam=lamda, N=cavities_per_cell, E0=cavity_V_max, T=Tt_factor,
        #                                                    phi_s=np.deg2rad(phi_sync), beta=beta, gamma=gamma)
        # #
        # # if i >0:
        # #     longitudinal_focusing = calc_longitudinal_focusing(lam = lamda, N = cavities_per_cell, E0 = cavity_V_max, T = Tt_factor, phi_s = np.deg2rad(phi_sync), beta = beta, gamma = gamma)
        # # else:
        # #     longitudinal_focusing = 0
        #
        # theta_0p2 = calc_theta_0_p2(np.deg2rad(ph_cell), D_RF)
        #
        # G = calc_quad_strength_G(phase_FODO=theta_0p2 / (2 * np.pi * np.sqrt(2)), Lambda=lamda, N=2, Beta_rel=beta, fill_factor=2 / 6, m_o=1.67262e-27,
        #                          gamma_rel=gamma)
        #
        # quad_K = calc_quad_K(G, beta, gamma)
        #
        # f_quad_mat = matrix_quad_focusing(quad_K, unit_len)
        # df_quad_mat = matrix_quad_defocusing(quad_K, unit_len)
        # drift_mat = matrix_drift(unit_len)
        # cavity_mat = matrix_cavity(gamma, beta, cavity_V_max, Tt_factor, phi_sync)
        #
        # # for cell with 2 accelerating cavities:
        # # ld - QF - ld - C - ld - QD - ld - C
        #
        # # transfer_matrix = cavity_mat @ drift_mat @ df_quad_mat @ drift_mat @ cavity_mat @ drift_mat @ f_quad_mat @ drift_mat
        # transfer_matrix = drift_mat @ df_quad_mat @ drift_mat @ cavity_mat @ drift_mat @ f_quad_mat @ drift_mat
        # transfer_matrix_trace = np.trace(transfer_matrix)
        # phase_adv = np.arccos(transfer_matrix_trace / 2)
        #
        # beta_matched = transfer_matrix[0, 1] / np.sin(phase_adv)
        # alpha_matched = (transfer_matrix[0, 0] - transfer_matrix[1, 1]) / (2 * np.sin(phase_adv))
        #
        # # travel_time_list = []
        # # for Energy in T_list:
        # #     velocity = calc_velocity(calc_beta(calc_gamma(Energy, 'proton')))
        # #     travel_time_list.append(velocity * distance_between_cavities)
        #
        #
        #
        print(f'beta    : {beta}')
        # print(f'gamma    : {gamma}')
        # print(f'RF focusing    : {D_RF}')
        # print(f'Quad Stren G   : {G:.6f}')
        # print(f'Quad fact K    : {quad_K:.6f}')
        # print(f'Transfer mat   : {transfer_matrix}')
        # print(f'Trans mat trace: {transfer_matrix_trace:.6f}')
        # print(f'Phase advance  : {phase_adv:.6f} rad , {np.rad2deg(phase_adv):.6f} deg')
        # print(f'Beta_matched   : {beta_matched:.6f} m')
        # print(f'Alpha_matched  : {alpha_matched:.6f} m')
        # print(f'RF focusing    : {D_RF}')
        # # print(f'travel time    : {travel_time_list}')

    plt.figure()
    plt.plot(phases)
    plt.scatter(range(Num_of_cells), phases, color = 'red')
    plt.grid(True)
    plt.ylabel('Phase')
    plt.xlabel('Number of cells')
    plt.show()