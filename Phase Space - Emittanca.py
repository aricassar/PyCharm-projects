import matplotlib.pyplot as plt
import numpy as np

def quad_matrix(K, L, focusing=True):
    if focusing:
        q = -K * L
    else:
        q = +K * L

    return np.array([
        [1, 0],
        [q, 1]
    ])

def drift_matrix(ld):

    return np.array([[1, ld],[0, 1]])

def re_calc_twiss(alpha0, beta0, gamma0, Mat):

    C, S, Cd, Sd = Mat[0, 0], Mat[0, 1], Mat[1, 0], Mat[1, 1]

    beta1 = ((C**2)* beta0) - (2*S*C*alpha0) + ((S**2)* gamma0)

    alpha1 = -C * Cd * beta0 + (S * Cd + Sd * C) * alpha0 - S * Sd * gamma0

    gamma1 = Cd ** 2 * beta0 - 2 * Cd * Sd * alpha0 + Sd ** 2 * gamma0

    return alpha1, beta1, gamma1


def ellipse_points(e0, alpha, beta, n=400):
    '''
    calculates the ellipse points as it propagates through lattice and is influenced by linear forces
    :param e0:
    :param alpha: alpha (s)
    :param beta: beta (s)
    :param n: granularity of ellipse calculation
    :return: ellipse coordinates in phase-space
    '''
    phi = np.linspace(0, 2*np.pi, n)

    x_vlas = np.sqrt(e0 * beta) * np.cos(phi)
    xp_vlas = -np.sqrt(e0 / beta) * (alpha*np.cos(phi) + np.sin(phi))

    return x_vlas, xp_vlas

########################################################################################################

# Initial beam parameters

e0 = 0.03 # emittance, arbitrary untis
alpha0 = 2
beta0 = 0.12
gamma0 = ( 1 + alpha0**2 )/ beta0

# Quadruople parameters
k_foc = 50
k_defoc = 50
lq = 0.6

# Drift positions
s_values = [0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0]

M_foc = quad_matrix(k_foc, lq, True)
M_defoc = quad_matrix(k_foc, lq, False)

# Plotting ellipses for drift from Matrix

plt.figure(figsize=(7, 6))

for s in s_values:
    M_drift = drift_matrix(s)
    new_twiss = re_calc_twiss(alpha0, beta0, gamma0, M_drift)

    alpha, beta, gamma = new_twiss
    print(alpha, beta, gamma)
    x, xp = ellipse_points(e0, alpha, beta)
    # print(xp)

    plt.plot(x, xp, label=f"s = {s:.1f} m")

plt.xlabel("x", fontsize=16)
plt.ylabel("x'", fontsize=16)
plt.title("Evolution of phase-space ellipse from M_drift", fontsize=18)
plt.axhline(0, linewidth=0.8)
plt.axvline(0, linewidth=0.8)
plt.grid(True)
plt.legend(fontsize=16)
plt.ylim(-3, 3)


# Plotting ellipses for Mfoc and drift

plt.figure(figsize=(7, 6))

x, xp = ellipse_points(e0, alpha0, beta0)

plt.plot(x, xp, label=f"s = {s:.1f} m")

for s in s_values:
    M_drift = drift_matrix(s)
    M_total = np.dot(M_drift, M_foc)
    new_twiss = re_calc_twiss(alpha0, beta0, gamma0, M_total)

    alpha, beta, gamma = new_twiss
    x, xp = ellipse_points(e0, alpha, beta)

    plt.plot(x, xp, label=f"s = {s:.1f} m")

plt.xlabel("x", fontsize=16)
plt.ylabel("x'", fontsize=16)
plt.title("Evolution of phase-space ellipse for a M_foc", fontsize=18)
plt.axhline(0, linewidth=0.8)
plt.axvline(0, linewidth=0.8)
plt.grid(True)
plt.legend(fontsize=16)
plt.ylim(-3, 3)


# Plotting ellipses for Mdefoc and drift

plt.figure(figsize=(7, 6))

x, xp = ellipse_points(e0, alpha0, beta0)

plt.plot(x, xp, label=f"s = {s:.1f} m")

for s in s_values:
    M_drift = drift_matrix(s)
    M_total = np.dot(M_drift, M_defoc)
    new_twiss = re_calc_twiss(alpha0, beta0, gamma0, M_total)

    alpha, beta, gamma = new_twiss
    x, xp = ellipse_points(e0, alpha, beta)

    plt.plot(x, xp, label=f"s = {s:.1f} m")

plt.xlabel("x", fontsize=16)
plt.ylabel("x'", fontsize=16)
plt.title("Evolution of phase-space ellipse for a M_defoc", fontsize=18)
plt.axhline(0, linewidth=0.8)
plt.axvline(0, linewidth=0.8)
plt.grid(True)
plt.legend(fontsize=16)
plt.ylim(-3, 3)


# Plotting ellipses for Mdefoc and drift

plt.figure(figsize=(7, 6))

x, xp = ellipse_points(e0, alpha0, beta0)

plt.plot(x, xp, label=f"s = {s:.1f} m")

for s in s_values:
    M_drift = drift_matrix(s)

    M_total = M_drift @ M_defoc @ M_foc

    alpha, beta, gamma = re_calc_twiss(alpha0, beta0, gamma0, M_total)
    x, xp = ellipse_points(e0, alpha, beta)

    plt.plot(x, xp, label=f"s = {s:.1f} m")

plt.xlabel("x", fontsize=16)
plt.ylabel("x'", fontsize=16)
plt.title("Evolution of phase-space ellipse for a M_foc M_defoc M_drift", fontsize=18)
plt.axhline(0, linewidth=0.8)
plt.axvline(0, linewidth=0.8)
plt.grid(True)
plt.legend(fontsize=16)
plt.ylim(-3, 3)

plt.show()

