import numpy as np
# Rotor 37 Design params
RPM = 17188.7 # equivalent rotational speed
r_tip = 0.25 # tip radius (m)
r_hub = 0.1750 # hub radius (m)
r_mid = (r_tip + r_hub)/2.0 # mean radius

# inlet conditions
T01 = 300 
P01 = 101325
gamma = 1.4
R = 287

# Blade speed
omega = RPM * 2 * np.pi/60 # rad/s
U_tip   = omega * r_tip
U_mid   = omega * r_mid
U_hub   = omega * r_hub

print("=== Rotor 37 Blade Speeds ===")
print(f"  Omega:  {omega:.2f} rad/s")
print(f"  U_tip:  {U_tip:.2f} m/s")
print(f"  U_mid:  {U_mid:.2f} m/s")
print(f"  U_hub:  {U_hub:.2f} m/s")

# inlet Flow Conditions/Axial Velocity from mdot
MFR = 20.52
A_ann = np.pi * (r_tip**2 - r_hub**2)
# Static conditions from isentropic relations
M1      = 0.4
T1      = T01 / (1 + (gamma-1)/2 * M1**2)
P1      = P01 * (T1/T01)**(gamma/(gamma-1))
rho1    = P1 / (R * T1)
a1      = np.sqrt(gamma * R * T1)
Vax     = M1 * a1

print("\n=== Inlet Flow ===")
print(f"  Annulus area:   {A_ann:.4f} m^2")
print(f"  Static T1:      {T1:.2f} K")
print(f"  Static P1:      {P1:.0f} Pa")
print(f"  Density rho1:   {rho1:.3f} kg/m^3")
print(f"  Speed of sound: {a1:.2f} m/s")
print(f"  Axial velocity: {Vax:.2f} m/s")
print(f"  MFR check:      {rho1 * Vax * A_ann:.2f} kg/s  (target {MFR})")

# Iterate on M1
from scipy.optimize import brentq

def mfr_residual(M):
    T_s = T01 / (1 + (gamma-1)/2 * M**2)
    P_s = P01 * (T_s/T01)**(gamma/(gamma-1))
    rho = P_s / (R * T_s)
    a   = np.sqrt(gamma * R * T_s)
    Vax = M * a
    return rho * Vax * A_ann - MFR

M1_solution = brentq(mfr_residual, 0.1, 0.9)

T1  = T01 / (1 + (gamma-1)/2 * M1_solution**2)
P1  = P01 * (T1/T01)**(gamma/(gamma-1))
rho1 = P1 / (R * T1)
a1  = np.sqrt(gamma * R * T1)
Vax = M1_solution * a1

print("\n=== Iterated Inlet Mach ===")
print(f"  M1 solved:      {M1_solution:.4f}")
print(f"  Axial velocity: {Vax:.2f} m/s")
print(f"  MFR check:      {rho1 * Vax * A_ann:.2f} kg/s  (target {MFR})")

# Velocity Triangles at Mean Radius
# Inlet (station 1) - assume axial inlet, no swirl
W1x     = Vax          # axial component of relative velocity
W1u     = -U_mid       # tangential component (blade moves, flow doesn't)
W1      = np.sqrt(W1x**2 + W1u**2)   # relative velocity magnitude
beta1   = np.degrees(np.arctan2(W1u, W1x))  # relative inlet angle

# Rotor total pressure ratio target
PR      = 2.071        # near peak efficiency from Table 1
T02     = T01 * (1 + (PR**((gamma-1)/gamma) - 1) / 0.879)  # using eta=0.879
delta_T0 = T02 - T01   # total temperature rise across rotor

# Euler work equation: delta_T0 = U * delta_Vu / Cp
Cp      = gamma * R / (gamma - 1)
delta_Vu = Cp * delta_T0 / U_mid     # change in whirl velocity
V2u     = delta_Vu                   # exit whirl (inlet whirl = 0)
W2u     = V2u - U_mid                # relative exit tangential
W2      = np.sqrt(Vax**2 + W2u**2)
beta2   = np.degrees(np.arctan(W2u / Vax))

print("\n=== Velocity Triangles @ Mean Radius ===")
print(f"  Inlet rel. velocity W1:   {W1:.2f} m/s")
print(f"  Inlet rel. angle beta1:   {beta1:.2f} deg")
print(f"  Total temp rise delta_T0: {delta_T0:.2f} K")
print(f"  Exit whirl V2u:           {V2u:.2f} m/s")
print(f"  Exit rel. angle beta2:    {beta2:.2f} deg")
print(f"  Degree of reaction:       {1 - (V2u)/(2*U_mid):.3f}")

# Relative Mach Numbers
for name, r, U in [("tip", r_tip, U_tip), 
                   ("mid", r_mid, U_mid), 
                   ("hub", r_hub, U_hub)]:
    W1u_r  = -U
    W1_r   = np.sqrt(Vax**2 + W1u_r**2)
    M1_rel = W1_r / a1
    print(f"  {name}: U={U:.1f} m/s  W1={W1_r:.1f} m/s  M_rel={M1_rel:.3f}")

    # Radial Variation
import matplotlib.pyplot as plt

spans   = np.linspace(0, 1, 20)          # 0 = hub, 1 = tip
radii   = r_hub + spans * (r_tip - r_hub)

M_rel_list  = []
beta1_list  = []
work_list   = []
beta2_list  = []

for r in radii:
    U       = omega * r
    W1u_r   = -U
    W1_r    = np.sqrt(Vax**2 + W1u_r**2)
    M_r     = W1_r / a1
    b1      = np.degrees(np.arctan(W1u_r / Vax))
    work    = U * delta_Vu          # Euler work ~ U * delta_Vu
    W2u_r   = delta_Vu - U             
    b2      = np.degrees(np.arctan(W2u_r / Vax)) 
    M_rel_list.append(M_r)
    beta1_list.append(b1)
    beta2_list.append(b2)
    work_list.append(work / 1000)   # kJ/kg

fig, axes = plt.subplots(1, 3, figsize=(12, 5))

axes[0].plot(M_rel_list, spans)
axes[0].set_xlabel("Relative Inlet Mach")
axes[0].set_ylabel("Span fraction (0=hub, 1=tip)")
axes[0].set_title("Inlet Mach vs Span")
axes[0].axvline(1.0, color='r', linestyle='--', label='M=1')
axes[0].legend()
axes[0].grid(True)

axes[1].plot(beta1_list, spans)
axes[1].set_xlabel("beta1 [deg]")
axes[1].set_title("Inlet Blade Angle vs Span")
axes[1].grid(True)

axes[2].plot(work_list, spans)
axes[2].set_xlabel("Euler Work [kJ/kg]")
axes[2].set_title("Work Input vs Span")
axes[2].grid(True)

plt.tight_layout()
plt.savefig("rotor37_radial.png", dpi=150)
plt.show()
print("\nPlot saved as rotor37_radial.png")

# Free Vortex Design
rVu2_const  = r_mid * V2u

work_fv     = []
beta2_fv    = []
V2u_fv      = []

for r in radii:
    U        = omega * r
    Vu2      = rVu2_const / r
    work     = U * Vu2 / 1000
    W2u_r    = Vu2 - U
    b2       = np.degrees(np.arctan(W2u_r / Vax))
    work_fv.append(work)
    beta2_fv.append(b2)
    V2u_fv.append(Vu2)

fig, axes = plt.subplots(1, 3, figsize=(12, 5))

axes[0].plot(work_list, spans, label='Uniform delta_Vu')
axes[0].plot(work_fv,   spans, label='Free Vortex', linestyle='--')
axes[0].set_xlabel("Euler Work [kJ/kg]")
axes[0].set_ylabel("Span fraction (0=hub, 1=tip)")
axes[0].set_title("Work Distribution")
axes[0].legend()
axes[0].grid(True)

axes[1].plot(V2u_fv, spans)
axes[1].set_xlabel("Exit Swirl Vu2 [m/s]")
axes[1].set_title("Exit Swirl vs Span (Free Vortex)")
axes[1].grid(True)

axes[2].plot(beta2_list, spans, label='Uniform')
axes[2].plot(beta2_fv,   spans, label='Free Vortex', linestyle='--')
axes[2].set_xlabel("beta2 [deg]")
axes[2].set_title("Exit Blade Angle vs Span")
axes[2].legend()
axes[2].grid(True)

plt.tight_layout()
plt.savefig("rotor37_freevortex.png", dpi=150)
plt.show()
print("\nPlot saved as rotor37_freevortex.png")
