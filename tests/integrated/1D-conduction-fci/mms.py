from math import pi

import numpy as np
from boutdata.mms import Div_par, Grad_par, Metric, diff, exprToStr, sin, t, y
from sympy import exp, log

# Length of the y domain
Ly = 2.0 * pi

# Atomic mass number
AA = 1.0 / 1836.0

# metric tensor
metric = Metric()  # Identity

qe = 1.60217663e-19
Me = 9.1093837e-31
Mp = 1.67262192e-27
e0 = 8.85418781e-12
Pi = pi

# Fixed ion background ([h+] in data/BOUT.inp): density equal to the electron density
Ti = 5.0  # Ion temperature [eV]
AAi = 1.0  # Ion atomic mass number
Zi = 1.0  # Ion charge

Tnorm = 5
Nnorm = 1e18
Bnorm = 1.0
Omega_ci = qe * Bnorm / Mp
print(f"Omega_ci = {np.round(Omega_ci, 4)}")
print(f"seconds = {1.0 / Omega_ci}")
# Define solution in terms of input x,y,z
omega = 0.0001
n = 1 + 0.3 * sin(y)  # * sin(t*omega)
T = 4 + 2.0 * sin(y)
p = n * T

# Turn solution into real x and z coordinates
replace = [(y, metric.y * 2 * pi / Ly)]

rho_s = 0.0002284697436697996

n = n.subs(replace)
T = T.subs(replace)
p = p.subs(replace)

##############################
# Calculate time derivatives


# Electron-ion collision frequency, as in braginskii_collisions.
# Te = 10 - 30 eV here, so Te > exp(2) Zi^2 eV and the Coulomb logarithm is
# 31 - ln(n_e)/2 + ln(Te). Requires den and temp to NOT be normalized
def calc_frequency(den, temp):
    coulomb_log = 31.0 - 0.5 * log(den) + log(temp)
    coulomb_log = coulomb_log + exp(-coulomb_log)  # softFloor(coulomb_log, 1)

    me_mi = Me / (Mp * AAi)
    vesq = 2.0 * temp * qe / Me
    visq = 2.0 * Ti * qe / (Mp * AAi)

    nu = (
        (qe**2 * Zi) ** 2
        * den  # Ion density = electron density
        * coulomb_log
        * (1.0 + me_mi)
        / (3.0 * (Pi * (vesq + visq)) ** 1.5 * (e0 * Me) ** 2)
    )
    # Returns NORMALIZED frequency
    return nu / Omega_ci


# Electron collision time (Braginskii tau_e = 1 / nu_ei)
tau = 1.0 / calc_frequency(n * Nnorm, T * Tnorm)

# Heat conduction transport coefficient. The 3.16 already includes e-e collisions
kappa = 3.16 * p * tau / AA

# Pressure equation
dpdt = (2.0 / 3.0) * Div_par(kappa * Grad_par(T)) * (rho_s**2)

#############################
# Calculate sources

Sn = diff(n, t)  # - dndt
Sp = diff(p, t) - dpdt

# Substitute back to get input y coordinates
replace = [(metric.y, y * Ly / (2 * pi))]


n = n.subs(replace)
p = p.subs(replace)

Sn = Sn.subs(replace)
Sp = Sp.subs(replace)


print("density = " + exprToStr(n * Nnorm))

print("\n[p]")
print("solution = " + exprToStr(p))
print("\nsource = " + exprToStr(Sp))
