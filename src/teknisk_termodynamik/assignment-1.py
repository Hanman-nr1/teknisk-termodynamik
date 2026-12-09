import pyfluids as pf
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

"""
Luft i ett kolv-cylindersystem komprimeras långsamt från ett tillstånd med tryck 120 kPa och volym 5 
dm3 till ett tillstånd med volymen V < 5 dm3. Kompressionen sker isotermt vid temperaturen -30 °C. 
Beräkna hur mycket arbete som krävs samt hur mycket värme som förs bort från systemet, som 
funktion av slutvolymen V. 
"""

# Intitial pressure and volume
p_0 = 120e3
v_0 = 5e-3

# Degree in celsius
temp = -30

# Creates a Fluid-object which represents air
air = pf.Fluid(pf.FluidsList.Air)

# Calculates the current temperature for the air
air.update(pf.Input.pressure(p_0), pf.Input.temperature(temp))

print(f"The current volume for the air is: {air.specific_volume} m^3")

# Calculate the mass
m = v_0 / air.specific_volume

u_0 = air.internal_energy

# Ideal gaslaw

V = np.linspace(5e-3, 5e-5, 1000)

# Derivation of work during isothermal compression:
# W_in = -integral(p dV) from V_0 to V.
# Using the ideal gas law (p = m*R*T / V) and constant T gives:
# W_in = m*R*T * ln(V_0 / V) = p_0 * V_0 * ln(V_0 / V)

W_ideal = p_0 * v_0 * np.log(v_0 / V)

# First law of thermodynamics: delta_U = Q_in + W_in.
# For an ideal gas at constant T, delta_U = 0 => Q_out = -Q_in = W_in.
Q_ideal = W_ideal


# With pyfluids

p_real = np.zeros_like(V)
u_real = np.zeros_like(V)

#for loop to calculate the pressure and internal energi in every point
for i, vol in enumerate(V):
    v_spec = vol / m
    air.update(pf.Input.specific_volume(v_spec), pf.Input.temperature(temp))
    p_real[i] = air.pressure
    u_real[i] = air.internal_energy

# Numerical integration of W_in = -integral(p dV) from V_0 to V
W_real = -cumulative_trapezoid(p_real, V, initial=0)

# First law of thermodynamics: delta_U = Q_in + W_in => Q_out = W_in - m*(u - u_0)
Q_real = W_real - m * (u_real - u_0)

plt.plot(V, W_ideal, color="blue", linestyle="--", label="Ideal gas ($W_{ideal} = Q_{ideal}$)",)

plt.plot(V, W_real, color="red", label="Arbete,  verklig gas ($W_{real}$)")

plt.plot(V, Q_real, color="green", label="Värme,  verklig gas ($Q_{real}$)")

plt.legend()
plt.show()