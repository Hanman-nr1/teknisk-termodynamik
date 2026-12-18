import pyfluids as pf
import numpy as np
import matplotlib.pyplot as plt

# 1. Skapa vattnet och definiera givna värden
water = pf.Fluid(pf.FluidsList.Water)

T_max = 620.0      # °C (ut från ångpanna och efter mellanöverhettning)
p_high = 11.5e6    # Pa (11.5 MPa)
T_cond = 15.0      # °C (kondensortemperatur)
eta_t = 0.92       # turbinernas isentropiska verkningsgrad


# Hjälpfunktion: icke-ideal expansion i en turbin från state_in ner till p_out
def expand_turbine(state_in, p_out, eta):
    # Idealt (isentropiskt) utgångstillstånd
    state_out_s = water.with_state(
        pf.Input.pressure(p_out),
        pf.Input.entropy(state_in.entropy),
    )
    # Verklig entalpi via isentropisk verkningsgrad
    h_out = state_in.enthalpy - eta * (state_in.enthalpy - state_out_s.enthalpy)
    
    return water.with_state(
        pf.Input.pressure(p_out),
        pf.Input.enthalpy(h_out),
    )


# Hjälpfunktion: skriv ut ångkvalitet (None om ångan är överhettad)
def format_quality(state):
    if state.quality is None:
        return "överhettad ånga (ej tvåfastillstånd)"
    return f"{state.quality} %"


# Del a

# Tillstånd 1: mättad vätska ut från kondensorn 
state_1 = water.with_state(
    pf.Input.temperature(T_cond),
    pf.Input.quality(0),
)
p_low = state_1.pressure

# Tillstånd 2: ut från ideal pump (s2 = s1)
state_2 = water.with_state(
    pf.Input.pressure(p_high),
    pf.Input.entropy(state_1.entropy),
)

# Tillstånd 3: ut från ångpanna
state_3 = water.with_state(
    pf.Input.pressure(p_high),
    pf.Input.temperature(T_max),
)

# Tillstånd 4: ut från turbin
state_4 = expand_turbine(state_3, p_low, eta_t)

w_p = state_2.enthalpy - state_1.enthalpy
w_t = state_3.enthalpy - state_4.enthalpy
q_in = state_3.enthalpy - state_2.enthalpy
eta_th_a = (w_t - w_p) / q_in

print("Del (a): Enkel Rankinecykel")
print(f"Kondensortryck: {p_low / 1e3} kPa")
print(f"Termisk verkningsgrad: {eta_th_a * 100} %")
print(f"Ångkvalitet efter turbin: {format_quality(state_4)}")


# Del B
def rankine_reheat(p_mid):
    # Tillstånd 1, 2 och 3 är samma som i del a
    st4 = expand_turbine(state_3, p_mid, eta_t)
    st5 = water.with_state(
        pf.Input.pressure(p_mid),
        pf.Input.temperature(T_max),
    )
    st6 = expand_turbine(st5, p_low, eta_t)

    w_p_b = state_2.enthalpy - state_1.enthalpy
    w_t_b = (state_3.enthalpy - st4.enthalpy) + (st5.enthalpy - st6.enthalpy)
    q_in_b = (state_3.enthalpy - state_2.enthalpy) + (st5.enthalpy - st4.enthalpy)

    eta_th = (w_t_b - w_p_b) / q_in_b
    return eta_th, st4, st6


# Testa 500 tryck mellan p_low och p_high (logaritmiskt fördelade)
p_mids = np.logspace(np.log10(p_low * 1.05), np.log10(p_high * 0.99), 500)
etas = np.array([rankine_reheat(p)[0] for p in p_mids])

# Hitta maxpunkten med numpy
best_idx = np.argmax(etas)
p_mid_opt = p_mids[best_idx]
eta_opt, st4_opt, st6_opt = rankine_reheat(p_mid_opt)

print("\nDel (b): Med mellanöverhettning")
print(f"Optimalt mellanöverhettningstryck: {p_mid_opt / 1e6} MPa")
print(f"Högsta termisk verkningsgrad: {eta_opt * 100} %")
print(f"Ångkvalitet efter HP-turbin (x4): {format_quality(st4_opt)}")
print(f"Ångkvalitet efter LP-turbin (x6): {format_quality(st6_opt)}")

# Plotta resultatet
plt.figure(figsize=(8, 5))
plt.plot(p_mids / 1e6, etas * 100, label="Med mellanöverhettning")
plt.axhline(
    eta_th_a * 100,
    color="tab:red",
    linestyle="--",
    label=f"Enkel cykel ({eta_th_a * 100} %)",
)
plt.plot(
    p_mid_opt / 1e6,
    eta_opt * 100,
    "o",
    color="black",
    label=f"Max vid {p_mid_opt / 1e6} MPa",
)

plt.xscale("log")
plt.xlabel("Mellanöverhettningstryck (MPa)")
plt.ylabel("Termisk verkningsgrad (%)")
plt.title("Verkningsgrad som funktion av mellanöverhettningstryck")
plt.grid(True, which="both", linestyle=":")
plt.legend()
plt.tight_layout()
plt.show()