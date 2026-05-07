# NASA Rotor 37 Turbomachinery Learning Project

A ground-up learning project going from 1D analytical Python to CFD in OpenFOAM, using NASA Rotor 37 as the target case throughout.

---
Rotor 37 is a transonic axial compressor designed by NASA in the 1970s as part of a research program for high-pressure core compressor inlet stages. It has become one of the most widely used CFD validation benchmarks in turbomachinery because detailed experimental data exists; pressure, temperature, and laser anemometry measurements at multiple axial stations and spanwise locations.

Key design parameters:
- 36 blades, hub-to-tip ratio 0.70
- Equivalent rotational speed: 17,188.7 RPM (1800 rad/s)
- Tip relative inlet Mach number: 1.48 (supersonic)
- Design pressure ratio: 2.106
- Design polytropic efficiency: 0.889
- Inlet total pressure: 101,325 Pa / Inlet total temperature: 300 K

The entire rotor operates in the supersonic relative frame every blade section from hub to tip sees a bow shock at the leading edge. This makes it a genuinely hard CFD problem and a good learning target.

**Reference:** Boretti, A. *Experimental and Computational Analysis of a Transonic Compressor Rotor*, 17th Australasian Fluid Mechanics Conference, 2010.

---

## Project Roadmap

- [x] **Phase 1 1D Python Analytics** ← current
- [ ] **Phase 2 Geometry and Meshing**
- [ ] **Phase 3 OpenFOAM CFD**

---

## Phase 1 1D Python Analytics

### What the code does

`Rotor37.py` builds a complete 1D meanline + radial equilibrium analysis of the rotor from first principles. No geometry, no CFD, just the governing equations of compressible turbomachinery applied to published design parameters.

### The physics, step by step

#### 1. Blade Speeds
The rotor spins at 1800 rad/s. Blade speed U = ω × r, so it varies linearly from hub to tip:
- U_hub = 315 m/s
- U_mid = 382.5 m/s
- U_tip = 450 m/s

The tip moves at 450 m/s, faster than the speed of sound.

#### 2. Inlet Mass Flow Iteration
We know the mass flow (20.52 kg/s at near peak efficiency) and the annulus area. The continuity equation is:
MFR = ρ × Vax × A_ann

But ρ and Vax both depend on inlet Mach number through isentropic relations. So we iterate using scipy.optimize.brentq to find the Mach number that satisfies the mass flow equation. It converges at M1 = 0.631, giving an axial velocity of 211 m/s.

#### 3. Velocity Triangles
This is the central idea of turbomachinery analysis.

A stationary observer sees air entering axially at 211 m/s. But the blade is simultaneously moving tangentially at 383 m/s at mean radius. In the blade's reference frame the air arrives at a steep angle this is the relative inlet angle β1.
W1u = -U_mid          (tangential component, blade frame)
W1x = Vax             (axial component, same in both frames)
β1  = arctan(W1u/W1x) = -61°
W1  = sqrt(W1x² + W1u²) = 437 m/s

The blade turns this relative flow and it exits at β2 = -40°. That 21° of turning is what adds energy to the flow.

#### 4. Euler Turbine Equation
The work done on the fluid per unit mass is:
ΔT0 = U × ΔVu / Cp

Where ΔVu is the change in swirl velocity. This gives ΔT0 = 79 K of total temperature rise matching the experimental operating curve.

#### 5. Relative Mach Numbers
The entire rotor is supersonic in the relative frame:

| Location | U (m/s) | W1 (m/s) | M_rel |
|----------|---------|----------|-------|
| Hub      | 315     | 379      | 1.135 |
| Mid      | 383     | 437      | 1.307 |
| Tip      | 450     | 497      | 1.487 |

Matches the paper's stated tip relative Mach number of 1.48 exactly.

#### 6. Radial Variation
Sweeping from hub to tip shows:
- Relative Mach increases linearly with radius
- Inlet blade angle β1 varies from -65° at hub to -56° at tip this is why the blade is twisted
- Work input increases linearly with radius in a naive analysis

#### 7. Free Vortex Design
A real rotor applies the free vortex condition to satisfy radial equilibrium and produce uniform work across the span:
r × Vu2 = constant

Exit swirl decreases from hub to tip, and the blade twist profile that results curving from about -20° at the hub to -50° at the tip matches the physical shape of real compressor blades.
### Output plots

**Radial variation — Inlet Mach, blade angle, work input:**
![Radial Variation](rotor37_radial.png)

**Free vortex design — Work distribution and blade twist:**
![Free Vortex](rotor37_freevortex.png)

### Dependencies
pip install numpy scipy matplotlib

### Run
python Rotor37.py
---
**Performance Map — Pressure ratio, efficiency, and work input vs mass flow:**
![Performance Map](rotor37_perfmap.png)

---

## Phase 1 Complete

The following have been derived from first principles and validated against published experimental data:

- Blade speeds at hub, mean, and tip radii
- Inlet Mach number iterated to match target mass flow (M1 = 0.631)
- Velocity triangles at mean radius (β1 = -61°, β2 = -40°)
- Euler work equation (ΔT0 = 79 K)
- Relative Mach numbers across the span (1.13 hub → 1.49 tip) — matches paper exactly
- Radial variation of Mach, blade angle, and work input
- Free vortex radial equilibrium and blade twist distribution
- Full experimental performance map from Table 1 (Boretti 2010)
## Validation Status

| Result | Value | Reference | Status |
|--------|-------|-----------|--------|
| Tip relative Mach | 1.487 | 1.48 (NASA) | ✓ Match |
| Hub relative Mach | 1.135 | 1.13 (NASA) | ✓ Match |
| Peak pressure ratio | 2.144 | 2.144 (Table 1) | ✓ Match |
| Peak efficiency | 0.891 | 0.891 (Table 1) | ✓ Match |
| ΔT0 at mean radius | 79 K | ~79 K (back-calc) | ✓ Consistent |

## Model Assumptions and Limitations

This is a 1D meanline analysis. The following physics are **not modeled**:

- Axial velocity assumed constant across the span and through the rotor
- Inlet flow assumed purely axial (no pre-swirl)
- No deviation or incidence model — blade angles equal flow angles
- No shock loss model — shocks exist but losses are not computed
- No tip clearance effects
- No blockage factor
- No endwall boundary layer effects
- Radial equilibrium applied via classical free vortex assumption —
  real rotors may use controlled vortex or custom work distributions
  depending on loading, stall margin, and endwall behavior
- Efficiency is back-calculated from experimental pressure ratio data,
  not independently predicted

The relative Mach numbers reflect inlet conditions at design speed only.
Downstream of the leading edge shocks and through the blade passage,
local Mach numbers vary significantly as the flow diffuses.

These limitations are intentional for Phase 1. The purpose of this
analysis is to establish analytical ground truth at the mean radius
for later CFD validation, not to replace a full throughflow solution.

Next: Phase 2 — Geometry and Meshing.

## Why these numbers matter for CFD

When OpenFOAM results are available in Phase 3, the spanwise profiles it produces will be compared against both the experimental NASA data and these analytical predictions. The 1D code is the sanity check for the CFD setup.

---

*Learning project going from zero turbomachinery knowledge to a validated CFD case.*
