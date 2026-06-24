import os
import struct
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

results_dir = "C:\\Users\\acassar\cernbox\WINDOWS\Desktop\project Results\Results to Plot\Dat Files"
# results_dir = "C:\\Users\\acassar\cernbox\WINDOWS\Desktop\Project 5 - FODO\PATH results"
# results_dir = os.getcwd() + "/PATH results/Emittance norm 0,03"
directories = os.listdir(results_dir)#[:-1]


plt.figure()

for dir in directories:
    print(dir)

    params = dir.replace('PATHRMS ', "")
    params = params.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')
    print(params)

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df['x RMS [m]'],
             label=str(params))

plt.xlabel('Drift Length [m]')
plt.ylabel('X RMS [m]')
plt.legend()
plt.grid(True)
plt.title('X Beam size through drift space')

plt.figure()

for dir in directories:

    params = dir.replace('PATHRMS ', "")
    params = dir.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df["x' RMS [rad]"],
             label=str(params[1:]))

plt.xlabel('Drift Length [m]')
plt.ylabel("X' RMS [rad]")
plt.legend()
plt.grid(True)
plt.title('X divergence through drift space')

plt.figure()

for dir in directories:

    params = dir.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df['Phase RMS [rad]'],
             label=str(params[1:]))

plt.xlabel('Drift Length [m]')
plt.ylabel('Phase RMS [rad]')
plt.legend()
plt.grid(True)
plt.title('S - Longitudinal plane phase through drift space')

plt.figure()

for dir in directories:

    params = dir.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df['Kinetic Energy RMS [GeV]']*1e6,
             label=str(params[1:]))

plt.xlabel('Drift Length [m]')
plt.ylabel('Kinetic Energy RMS [KeV]')
plt.legend()
plt.grid(True)
plt.title('S - longitudinal Kinetic Energy through drift space')

plt.figure()

for dir in directories:

    params = dir.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df["(X,BGX') RMS-Emittance [m.rad]"],
             label=str(params[1:]))

plt.xlabel('Drift Length [m]')
plt.ylabel("X RMS-Emittance [m.rad]")
plt.legend()
plt.grid(True)
plt.title('X emittance through drift space')

plt.figure()

for dir in directories:

    params = dir.replace(".XLS", "")
    params = params.replace(",", ".")
    params = params.split('-')

    df = pd.read_table(results_dir + "/" + dir)

    plt.plot(df['Length [m]'],
             df["(PHI,dE) RMS-Emittance [deg.MeV]"],
             label=str(params[1:]))

plt.xlabel('Drift Length [m]')
plt.ylabel("S RMS-Emittance [m.rad]")
plt.legend()
plt.grid(True)
plt.title('S - longitudinal emittance through drift space')

##############################################################################################

def binomial_distribution(r, M):
    """
    Normalized transverse binomial distribution:
    rho(r) = (1 - r^2)^M, for |r| <= 1
    """
    rho = np.zeros_like(r)
    inside = np.abs(r) <= 1
    rho[inside] = (1 - r[inside]**2)**M
    return rho

# Normalized transverse radius
r = np.linspace(-1.2, 1.2, 1000)

# Different M(r) values
M_values = [0, 0.001, 1, 2, 5, 10]

plt.figure(figsize=(8, 6))

for M in M_values:
    rho = binomial_distribution(r, M)
    plt.plot(r, rho, label=f"M = {M}")

plt.xlabel("Normalized radius r")
plt.ylabel("Normalized density ρ(r)")
plt.title("Binomial transverse distribution")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.show()
