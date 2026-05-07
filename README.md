NASA Rotor 37 — Turbomachinery Learning Project
A ground-up learning project going from 1D analytical Python to CFD in OpenFOAM, using NASA Rotor 37 as the target case throughout.

What is NASA Rotor 37?
Rotor 37 is a transonic axial compressor rotor designed by NASA in the 1970s as part of a research program for high-pressure core compressor inlet stages. It has become one of the most widely used CFD validation benchmarks in turbomachinery because detailed experimental data exists — pressure, temperature, and laser anemometry measurements at multiple axial stations and spanwise locations.
Key design parameters:

36 blades, hub-to-tip ratio 0.70
Equivalent rotational speed: 17,188.7 RPM (1800 rad/s)
Tip relative inlet Mach number: 1.48 (supersonic)
Design pressure ratio: 2.106
Design polytropic efficiency: 0.889
Inlet total pressure: 101,325 Pa / Inlet total temperature: 300 K

The entire rotor operates in the supersonic relative frame — every blade section from hub to tip sees a bow shock at the leading edge. This makes it a genuinely hard CFD problem and a good learning target.
Reference: Boretti, A. — Experimental and Computational Analysis of a Transonic Compressor Rotor, 17th Australasian Fluid Mechanics Conference, 2010. (STAR-CCM+ validation study used as a reference throughout this project.)

Project Roadmap

 Phase 1 — 1D Python Analytics ← current
 Phase 2 — Geometry and Meshing
 Phase 3 — OpenFOAM CFD


Phase 1 — 1D Python Analytics
What the code does
Rotor37.py builds a complete 1D meanline + radial equilibrium analysis of the rotor from first principles. No geometry, no CFD — just the governing equations of compressible turbomachinery applied to published design parameters.
The physics, step by step
1. Blade Speeds
The rotor spins at 1800 rad/s. Blade speed U = ω × r, so it varies linearly from hub to tip:

U_hub = 315 m/s
U_mid = 382.5 m/s
U_tip = 450 m/s

The tip moves at 450 m/s — faster than the speed of sound.
2. Inlet Mass Flow Iteration
We know the mass flow (20.52 kg/s at near peak efficiency) and the annulus area. The continuity equation is:
MFR = ρ × Vax × A_ann
But ρ and Vax both depend on the inlet Mach number through isentropic relations. So we iterate — using scipy.optimize.brentq to find the Mach number that satisfies the mass flow equation. It converges at M1 = 0.631, giving an axial velocity of 211 m/s.
3. Velocity Triangles
This is the central idea of turbomachinery analysis.
A stationary observer sees air entering axially at 211 m/s. But the blade is simultaneously moving tangentially at 383 m/s (at mean radius). In the blade's reference frame, the air arrives at a steep angle — this is the relative inlet angle β1.
W1u = -U_mid          (tangential component, blade frame)
W1x = Vax             (axial component, same in both frames)
β1  = arctan(W1u/W1x) = -61°
W1  = sqrt(W1x² + W1u²) = 437 m/s
The blade turns this relative flow and it exits at β2 = -40°. That 21° of turning is what adds energy to the flow.
4. Euler Turbine Equation
The work done on the fluid per unit mass is:
ΔT0 = U × ΔVu / Cp
Where ΔVu is the change in swirl (tangential) velocity. This gives ΔT0 = 79 K of total temperature rise — matching the experimental operating curve from the paper.
5. Relative Mach Numbers
Computing W1/a1 at each radius reveals that the entire rotor is supersonic in the relative frame:
LocationU (m/s)W1 (m/s)M_relHub3153791.135Mid3834371.307Tip4504971.487
This matches the paper's stated tip relative Mach number of 1.48 exactly.
6. Radial Variation
Sweeping from hub to tip shows:

Relative Mach increases linearly with radius
Inlet blade angle β1 varies from -65° (hub) to -56° (tip) — this variation is why the blade is twisted
Work input increases linearly with radius in a naive analysis (because U increases with r)

7. Free Vortex Design
The linearly increasing work distribution is problematic — it over-loads the tip and under-loads the hub. A real rotor design applies the free vortex condition:
r × Vu2 = constant
This satisfies radial equilibrium and produces uniform work input across the span. The consequence is that exit swirl must decrease from hub to tip (more swirl near the hub compensates for lower blade speed there), and the blade twist profile that results — curving from about -20° at the hub to -50° at the tip — matches the physical shape of real compressor blades.
Output plots
rotor37_radial.png — Inlet Mach, blade angle, and work input vs span (naive uniform assumption)
rotor37_freevortex.png — Work distribution comparison (uniform vs free vortex), exit swirl distribution, and exit blade angle comparison showing the blade twist required by each assumption
Dependencies
numpy
scipy
matplotlib
Install with:
pip install numpy scipy matplotlib
Run with:
python Rotor37.py

Why these numbers matter for CFD
When OpenFOAM results are available in Phase 3, the spanwise profiles it produces (total pressure ratio vs span, temperature ratio vs span, flow angle vs span) will be directly compared against:

The experimental data from the NASA blind test case
The analytical predictions derived here

If the CFD spanwise-averaged values don't roughly match the 1D analytics at the mean radius, something is wrong with the setup. The 1D code is the sanity check.

Learning project — going from zero turbomachinery knowledge to a validated CFD case.
