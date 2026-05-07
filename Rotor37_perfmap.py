import numpy as np
import matplotlib.pyplot as plt

# Constants
gamma   = 1.4
R       = 287.0
Cp      = gamma * R / (gamma - 1)
T01     = 300.0
P01     = 101325.0
RPM     = 17188.7
r_tip   = 0.25
r_hub   = 0.175
r_mid   = (r_tip + r_hub) / 2.0
omega   = RPM * 2 * np.pi / 60.0
U_mid   = omega * r_mid
A_ann   = np.pi * (r_tip**2 - r_hub**2)

# Experimental Operating Curve from Table 1 (Boretti 2010)
MFR_exp = [20.8798, 20.8290, 20.8113, 20.6652, 20.5568,
           20.5196, 20.2348, 20.1345, 20.0579, 19.8084,
           19.8052, 19.4092, 19.3897]

PR_exp  = [1.995, 1.992, 2.018, 2.065, 2.071,
           2.084, 2.099, 2.110, 2.114, 2.128,
           2.135, 2.141, 2.144]

eta_exp = [0.890, 0.889, 0.891, 0.887, 0.879,
           0.879, 0.872, 0.875, 0.868, 0.861,
           0.862, 0.850, 0.848]

MFR_norm = [m / 20.8798 for m in MFR_exp]   # normalized by choke flow

print("=== Experimental Operating Curve ===")
print(f"  Choke mass flow:     {MFR_exp[0]:.4f} kg/s")
print(f"  Near peak eff MFR:   {MFR_exp[5]:.4f} kg/s")
print(f"  Near stall MFR:      {MFR_exp[-1]:.4f} kg/s")
print(f"  Peak pressure ratio: {max(PR_exp):.3f}")
print(f"  Peak efficiency:     {max(eta_exp):.3f}")

# Compute Temperature Ratio and Work for each operating point
TR_exp      = []
delta_T_exp = []
work_exp    = []

for PR, eta in zip(PR_exp, eta_exp):
    TR      = 1 + (PR**((gamma-1)/gamma) - 1) / eta
    dT      = T01 * (TR - 1)
    work    = Cp * dT / 1000        # kJ/kg
    TR_exp.append(TR)
    delta_T_exp.append(dT)
    work_exp.append(work)

# Plot Performance Map
fig, axes = plt.subplots(1, 3, figsize=(14, 5))
fig.suptitle("NASA Rotor 37 — Performance Map", fontsize=13)

# Pressure ratio vs normalized mass flow
axes[0].plot(MFR_norm, PR_exp, 'bo-', markersize=5)
axes[0].axvline(MFR_norm[5],  color='g', linestyle='--', label='Peak efficiency')
axes[0].axvline(MFR_norm[-1], color='r', linestyle='--', label='Near stall')
axes[0].set_xlabel("Normalized Mass Flow (MFR/MFR_choke)")
axes[0].set_ylabel("Total Pressure Ratio")
axes[0].set_title("Pressure Ratio")
axes[0].legend(fontsize=8)
axes[0].grid(True)

# Efficiency vs normalized mass flow
axes[1].plot(MFR_norm, eta_exp, 'ro-', markersize=5)
axes[1].axvline(MFR_norm[5],  color='g', linestyle='--', label='Peak efficiency')
axes[1].axvline(MFR_norm[-1], color='r', linestyle='--', label='Near stall')
axes[1].set_xlabel("Normalized Mass Flow (MFR/MFR_choke)")
axes[1].set_ylabel("Adiabatic Efficiency")
axes[1].set_title("Efficiency")
axes[1].legend(fontsize=8)
axes[1].grid(True)

# Work input vs normalized mass flow
axes[2].plot(MFR_norm, work_exp, 'gs-', markersize=5)
axes[2].axvline(MFR_norm[5],  color='g', linestyle='--', label='Peak efficiency')
axes[2].axvline(MFR_norm[-1], color='r', linestyle='--', label='Near stall')
axes[2].set_xlabel("Normalized Mass Flow (MFR/MFR_choke)")
axes[2].set_ylabel("Specific Work [kJ/kg]")
axes[2].set_title("Work Input")
axes[2].legend(fontsize=8)
axes[2].grid(True)

plt.tight_layout()
plt.savefig("rotor37_perfmap.png", dpi=150)
plt.show()
print("\nPlot saved as rotor37_perfmap.png")