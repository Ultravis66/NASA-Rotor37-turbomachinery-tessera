# NASA Rotor 37 Turbomachinery CFD Project

A ground-up learning project: from 1D analytical Python to a full CFD simulation in OpenFOAM, using NASA Rotor 37 as the target case throughout.

---

## What is NASA Rotor 37?

Rotor 37 is a transonic axial compressor rotor designed by NASA in the 1970s as part of a research program for high-pressure core compressor inlet stages. It has become one of the most widely used CFD validation benchmarks in turbomachinery because detailed experimental data exists — pressure, temperature, and laser anemometry measurements at multiple axial stations and spanwise locations.

| Parameter | Value |
|---|---|
| Number of blades | 36 |
| Hub-to-tip ratio | 0.70 |
| Design rotational speed | 17,188.7 RPM (1800 rad/s) |
| Tip relative inlet Mach number | 1.48 (supersonic) |
| Design total pressure ratio | 2.106 |
| Design polytropic efficiency | 0.889 |
| Inlet total pressure | 101,325 Pa |
| Inlet total temperature | 300 K |
| Design mass flow rate | 20.19 kg/s |

The rotor operates in the supersonic relative frame at every spanwise location — every blade section from hub to tip sees a bow shock at the leading edge. This makes it a genuinely hard CFD problem and an ideal learning target.

**Reference:** Reid, L. and Moore, R.D. (1978). *Design and Overall Performance of Four Highly Loaded, High-Speed Inlet Stages for an Advanced High-Pressure-Ratio Core Compressor.* NASA Technical Paper 1337.

---

## Project Roadmap

- [x] **Phase 1 — 1D Python Analytics**
- [x] **Phase 2 — Geometry and Domain Building**
- [x] **Phase 3 — cfMesh Meshing** — done with [Tessera](https://github.com/Ultravis66/tessera), the cfMesh-based mesher: see [tessera/](tessera/README.md)
- [x] **Phase 4 — OpenFOAM CFD** — design-speed choking flow, pressure ratio and efficiency at 98% of choke met the three comparison criteria. [Speed line, mesh and solved flow](tessera/README.md).

**Mesh, flow pictures, results and downloads of the CFD case: [tessera/README.md](tessera/README.md).**

---

## Phase 1 — 1D Python Analytics

**Files:** `Rotor37.py`, `Rotor37_perfmap.py`

### What the code does

A complete 1D meanline + radial equilibrium analysis of the rotor from first principles. No geometry, no CFD — just the governing equations of compressible turbomachinery applied to published design parameters.

### The physics, step by step

**1. Blade Speeds**

The rotor spins at 1800 rad/s. Blade speed U = ω × r varies linearly from hub to tip:

| Location | Radius | Blade Speed |
|---|---|---|
| Hub | 0.175 m | 315 m/s |
| Midspan | 0.213 m | 382.5 m/s |
| Tip | 0.250 m | 450 m/s |

The tip moves at 450 m/s — faster than the speed of sound.

**2. Inlet Mass Flow Iteration**

The continuity equation ṁ = ρ·V_ax·A requires knowing ρ and V_ax simultaneously. Both depend on inlet Mach number through isentropic relations, so the code iterates using `scipy.optimize.brentq` to find the Mach number that satisfies mass conservation. Converges at **M₁ = 0.631**, giving V_ax = 211 m/s.

**3. Velocity Triangles**

At each spanwise station the absolute and relative velocity components are resolved:

```
W₁ = √(V_ax² + (U - V_θ1)²)    ← relative inlet velocity
W₂ = √(V_ax² + (U - V_θ2)²)    ← relative exit velocity
```

The Euler turbine equation gives specific work: **ΔH = U·ΔV_θ**

**4. Isentropic Relations**

Total-to-total pressure ratio and efficiency at each spanwise station:

```
PR_tt = (1 + η·ΔH / (Cp·T01))^(γ/(γ-1))
```

**5. Radial Equilibrium**

The free-vortex design condition (r·V_θ = const) enforces radial equilibrium, distributing work uniformly across the span.

### Output plots

| Plot | Description |
|---|---|
| `rotor37_radial.png` | Spanwise distribution of pressure ratio, efficiency, blade speed, and velocity components |
| `rotor37_freevortex.png` | Free-vortex velocity triangle construction hub to tip |
| `rotor37_perfmap.png` | Compressor characteristic map — pressure ratio, efficiency, and work input vs mass flow rate |

The compressor map is the single most important output. Every CFD operating point computed in Phase 4 gets plotted on top of this curve. If the CFD points land on the experimental data, the simulation is valid.

---

## Phase 2 — Geometry and Domain Building

**File:** `Rotor37_geometry.py`

**Source geometry:** Downloaded from GrabCAD. Requires `profile.curve`, `hub.curve`, and `shroud.curve` in the working directory.

### What the code does

Reads the blade profile coordinates and constructs a complete single-passage CFD domain — the 1/36th slice of the annulus containing one blade, bounded by periodic faces on the circumferential sides.

### Domain topology

```
                    shroud surface
         ┌─────────────────────────────────┐
         │                                 │
periodic │         blade                   │ periodic
face 1   │      (pressure + suction)       │ face 2
         │                                 │
         └─────────────────────────────────┘
                    hub surface
         ▲                                 ▲
       inlet                             outlet
```

The two periodic faces simulate the full 36-blade rotor — OpenFOAM applies a cyclic boundary condition that mirrors the flow field across the 10° passage gap.

### Angular alignment

The hub and shroud curves from the source geometry sit at slightly different circumferential angles. The code computes an angular correction for each curve and rotates them to match the blade hub section reference angle before building the revolution surfaces.

| Surface | Angular start | Correction applied |
|---|---|---|
| Blade (reference) | −6.771° | — |
| Hub | −6.771° | 0.000° |
| Shroud | −5.715° | −1.056° |

### Output STL files

| File | Description | Triangles |
|---|---|---|
| `rotor37_blade_capped.stl` | Blade surface with hub/tip end caps | 4,200 |
| `rotor37_hub_surface.stl` | Hub endwall (10° revolution) | 420 |
| `rotor37_shroud_surface.stl` | Shroud endwall (10° revolution) | 416 |
| `rotor37_inlet.stl` | Inlet annular face | 722 |
| `rotor37_outlet.stl` | Outlet annular face | 722 |
| `rotor37_periodic1.stl` | Periodic face at θ_start | 398 |
| `rotor37_periodic2.stl` | Periodic face at θ_start + 10° | 398 |
| `rotor37_cfmesh.stl` | Named multi-region STL for cfMesh | all above combined |

### Note on tip clearance

The geometry built in this phase (`rotor37_cfmesh.stl`) has zero tip clearance: the baseline. The physical tip clearance of Rotor 37 at operating speed is 0.356 mm. The meshes and CFD results in [tessera/](tessera/README.md) use the second geometry, `Rotor37_cfmesh_gap.stl`, with that gap, and include a [check of the flow through it](tessera/README.md#flow-through-the-tip-gap).

---

## Phase 3 — cfMesh Meshing

**Status:** Done with Tessera on the two-blade sector with the 0.356 mm tip gap (`Rotor37_cfmesh_gap.stl`):
1 165 162 cells, offset wall layers on blades, hub and casing, the tip gap filled with cells. Settings, pictures
and downloads in [tessera/](tessera/README.md). The plan below was the first one, for the single passage
without the gap.

**Environment:** OpenFOAM 12 + cfMesh compiled from source on WSL2 (Ubuntu 22.04)

**Meshing strategy:** `cartesianMesh` with:
- Background cell size: 5 mm
- Blade surface refinement: 0.5 mm with 2 mm refinement thickness
- Endwall refinement: 1 mm
- Boundary layers: 8 layers on blade (y⁺ target ~1), 5 layers on endwalls
- Cyclic patches on periodic faces

**meshDict:** `system/meshDict` — see repository

---

## Phase 4 — OpenFOAM CFD

OpenFOAM 14 with Tessera’s density-based solver and a rotating frame reproduced the NASA choking flow to 0.04%, total pressure ratio at 98% choke to 1.01%, and efficiency to 2.97 percentage points. Five back-pressure points qualified on the 1.297-million-cell mesh. The higher-back-pressure attempts leave stall margin unresolved.

![NASA Rotor 37 design-speed comparison](tessera/images/speedline_design.png)

[Validation results](tessera/README.md#design-speed-validation) · [Open the mesh and flow in ParaView](tessera/README.md#open-the-mesh-and-solved-flow)

---

## Dependencies

```
numpy
matplotlib
numpy-stl
scipy
```

Install with:
```bash
pip install numpy matplotlib numpy-stl scipy
```

---

## Repository Structure

```
NASA-Rotor37-turbomachinery-learning/
├── Rotor37.py                  # Phase 1: 1D meanline analysis
├── Rotor37_perfmap.py          # Phase 1: Compressor characteristic map
├── Rotor37_geometry.py         # Phase 2: Geometry and domain builder
├── tessera/                    # Phases 3 and 4 with Tessera: case, pictures, results, downloads
├── system/
│   └── meshDict                # cfMesh configuration
├── rotor37_radial.png
├── rotor37_freevortex.png
└── rotor37_perfmap.png
```

Source `.curve` files and generated `.stl` files are not committed (add to `.gitignore`).

---

## Why Rotor 37?

It's the most studied compressor rotor in aerospace history. Fifty years of experimental data, hundreds of published CFD studies, and a well-understood flow field with real engineering complexity — transonic relative flow, shock-boundary layer interaction, tip leakage (future work), and spanwise mixing. If your CFD matches the data, you've demonstrated the full turbomachinery simulation workflow end to end.
