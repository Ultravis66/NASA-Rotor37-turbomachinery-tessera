# NASA Rotor 37 Turbomachinery CFD Project

A ground-up learning project: from 1D analytical Python to a full CFD simulation in OpenFOAM, using NASA Rotor 37 as the target case throughout.

![Static pressure on all 36 blades and the hub](tessera/images/wheel3d_pressure.png)

*The solved flow at 124 kPa back pressure, near peak efficiency: static pressure on the blades and hub. The computed 20 degree sector (two blades) is repeated to show the whole rotor.*

## Results at a glance

Mesh by [Tessera](https://github.com/Ultravis66/tessera) (1,296,963 cells, wall layers, the 0.356 mm tip gap meshed), flow by OpenFOAM 14 with Tessera's density-based solver. Compared with the NASA measurements at design speed:

| Quantity | Measured | Computed | Difference |
| --- | ---: | ---: | ---: |
| Choking flow | 20.93 kg/s | 20.92 kg/s | −0.04 % |
| Total pressure ratio at 98 % of choke | 2.084 | 2.063 | −1.0 % |
| Adiabatic efficiency at 98 % of choke | 87.9 % | 84.9 % | −3.0 points |
| Angle of the tip vortex from the blade | about 18° | 18.1° | within about 1° |
| Pressure ratio behind the rotor, 60 to 90 % span | | | within 0.4 % |
| Pressure ratio behind the rotor, 97 % span | 1.959 | 1.904 | −2.8 % |

What is not shown: five of ten back-pressure points settled, so stall margin and the full speed line are open; the loss close to the casing is too high; one mesh was used for the comparison.

| | |
| --- | --- |
| ![Leakage paths over the blade tip in 3D](tessera/images/tip_paths3d.png) | ![Total-pressure loss behind the blades in 3D](tessera/images/loss3d.png) |
| *Gas crossing the blade tip through the 0.356 mm gap rolls up into the tip vortex (casing removed).* | *Total-pressure loss just behind the blades: the wakes, and the dark band of leakage flow under the casing.* |
| ![Leakage paths against the measured vortex angle](tessera/images/flow_tip_paths.png) | ![Flow through the tip gap](tessera/images/flow_tip_gap.png) |
| *The same paths seen from the casing, with the vortex angle NASA measured by laser.* | *The jet through the gap in a plane across the blade.* |

![Spanwise profiles behind the rotor against NASA data](tessera/images/exit_profiles.png)

*Profiles behind the rotor against NASA's measurements at peak efficiency.*

**Everything about the mesh and the CFD is in [tessera/README.md](tessera/README.md):** the speed-line plot, the mesh pictures, the flow field, the [tip-gap checks](tessera/README.md#flow-through-the-tip-gap), downloads of the solved case and how to rebuild it. This page gives the overview and documents the 1D analysis and the geometry.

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

The compressor map shows the measured speed lines. The CFD points of Phase 4 are plotted against the measured design-speed line in the [speed-line plot](tessera/README.md#design-speed-validation).

The 1D analysis takes the measured pressure ratio and efficiency as inputs and derives the velocity triangles from them, so it is a check of the physics, not a prediction to compare with the CFD. It uses an inlet total temperature of 300 K; the CFD uses the standard-day 288.15 K of the NASA data reduction.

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

## Phase 3 — Meshing

Done with [Tessera](https://github.com/Ultravis66/tessera), a cfMesh-based Cartesian mesher, on the two-blade sector with the 0.356 mm tip gap (`Rotor37_cfmesh_gap.stl`): 1,296,963 cells, 4 mm in the passage, 1 mm on the blades, 0.25 mm along the blade edges, offset wall layers on blades, hub, casing and blade tips, the gap filled with cells. Settings and mesh pictures: [tessera/README.md](tessera/README.md#the-mesh).

The mesh settings as run are in [tessera/case/system/meshDict](tessera/case/system/meshDict).

---

## Phase 4 — CFD

OpenFOAM 14 with Tessera's density-based solver `densityFluid`, steady in the rotating frame, k-omega SST with wall functions. The results are in the table at the top; the record of every operating point, the flow pictures and the downloads are in [tessera/README.md](tessera/README.md).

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
NASA-Rotor37-turbomachinery-tessera/
├── Rotor37.py                  # Phase 1: 1D meanline analysis
├── Rotor37_perfmap.py          # Phase 1: compressor characteristic map (measured data)
├── Rotor37_geometry.py         # Phase 2: geometry and domain builder
├── Boolean_Rotor37.py          # Phase 2: Blender script, cuts the blades out of the sector
├── Rotor37_cfmesh.stl          # Phase 2: single passage without tip gap (baseline)
├── rotor37_radial.png, rotor37_freevortex.png, rotor37_perfmap.png
└── tessera/                    # Phases 3 and 4
    ├── README.md               # mesh, flow, validation, tip-gap checks, downloads
    ├── case/                   # the case as run (dictionaries, start fields)
    ├── images/                 # all pictures
    ├── speedline/              # operating points, plot script, record
    ├── tip_leakage/            # leakage, vortex path and exit-profile numbers
    ├── coarse_mesh/            # the first, too coarse mesh
    └── reference_data/         # NASA data and the geometry with the tip gap
```

The source `.curve` files and the intermediate `.stl` files are not committed.

---

## Why Rotor 37?

It's the most studied compressor rotor in aerospace history. Fifty years of experimental data, hundreds of published CFD studies, and a well-understood flow field with real engineering complexity — transonic relative flow, shock-boundary layer interaction, tip leakage, and spanwise mixing. If your CFD matches the data, you've demonstrated the full turbomachinery simulation workflow end to end.
