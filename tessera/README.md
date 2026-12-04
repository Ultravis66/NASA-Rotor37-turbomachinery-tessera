# NASA Rotor 37 with Tessera: mesh, flow and validation

Phases 3 and 4 of this project (meshing and CFD) done with [Tessera](https://github.com/Ultravis66/tessera), a
cfMesh-based Cartesian mesher with boundary layers, a GUI and case setup for OpenFOAM 13 and 14. This folder
holds the case as it was run, the pictures, the numbers and how to download, open and rebuild everything.

The case: a 20 degree sector of Rotor 37 (two of its 36 blades) **with the tip clearance of 0.356 mm**, 17 188.7
rpm, air from 101 325 Pa and 288.15 K total, steady in the rotating frame, the two periodic sides joined by a
rotational non-conformal couple. Solver: OpenFOAM 14 with Tessera's density-based solver add-on `densityFluid`
(HLLC face flux, implicit steps, automatic Courant number between 1 and 20), k-omega SST with wall functions.
The surface is `Rotor37_cfmesh_gap.stl` (in [case/constant/triSurface](case/constant/triSurface)), the
two-blade version with the gap; the single-passage `Rotor37_cfmesh.stl` in the folder above has no gap.

## Design-speed validation

The 1,296,963-cell mesh with layers on the blade tips met all three pre-set criteria against the NASA isolated-rotor measurements. The speed line uses mass-weighted totals at stations 1 and 4. Pressure ratio and efficiency are interpolated between settled points at 98% of the computed choking flow.

| Quantity | Measured | Tessera | Difference | Acceptance |
| --- | ---: | ---: | ---: | ---: |
| Choking flow | 20.93 kg/s | 20.9218 kg/s | −0.04% | ±1.5% |
| Total pressure ratio at 98% choke | 2.0844 | 2.0633 | −1.01% | ±5% |
| Adiabatic efficiency at 98% choke | 87.88% | 84.91% | −2.97 percentage points | ±3 points |

![Measured and computed Rotor 37 design-speed pressure ratio and efficiency against mass flow](images/speedline_design.png)

Five of ten back-pressure settings met the settling and mass-balance criteria, at 110, 116, 120, 124 and 128 kPa. The 124 and 128 kPa points bracket the 98% comparison. The higher-back-pressure attempts did not settle and eventually diverged. Stall margin and the full speed line remain open. The plot includes only accepted CFD points. The CSV identifies every attempt, and unavailable numerical values appear as null in the JSON.

[Recreate the figure](speedline/plot.py) · [Operating points (CSV)](speedline/operating-points.csv) · [Full speed-line record](speedline/result.json) · [Validation archive and case inputs](https://github.com/Ultravis66/tessera-validation/tree/main/benchmarks/rotor37)

### Open the mesh and solved flow

For the **1,296,963-cell tip-layer mesh**, [download the mesh and settled 110 kPa solution](https://github.com/Ultravis66/tessera-validation/releases/download/rotor37-tip-layers-v1/rotor37-tip-layers-4693.zip). Unzip it, open `rotor37.foam` in ParaView, click Apply and select time **4693**. The five native mesh files are identical to those used for the later speed-line run.

For the **earlier 1,165,162-cell fine choke case**, use iteration **4641**. This is the settled 110 kPa flow shown in the blade-to-blade and meridional pictures below. The blade-surface pictures, the tip-gap section and the pressure on the blade are drawn from the 1,296,963-cell tip-layer mesh and its settled flow at iteration 4693. Download both archives from the [mesh and results release](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/releases/tag/tessera-rotor37-v1) and follow the extraction instructions below. The later 1,296,963-cell speed-line case retained scalar measurements at every operating point. Its last saved field at iteration 26000 diverged.

The coarse mesh delivered 18.77 kg/s at 110 kPa. The first fine mesh delivered 20.97 kg/s in deep choke, and the tip-layer mesh reproduced 20.92 kg/s in a separate choke-only run before the speed-line comparison. The earlier two-point fine case and figures remain available here.

## Earlier fine mesh at two choked operating points

![Choked points against the measured speed line](images/speedline_choke.png)

*The measured 100 % speed line (circles) with the computed points: fine mesh (squares) and coarse mesh
(triangles), each at 100 and 110 kPa back pressure. The dashed line is the best estimate of the measured
choking flow, 20.93 kg/s.*

| Back pressure | Mass flow at station 1 | at station 4 | Pressure ratio | Temperature ratio | Efficiency | Settled at iteration |
|---|---|---|---|---|---|---|
| 100 kPa | 20.969 kg/s | 20.983 kg/s | 1.844 | 1.229 | 0.834 | 3 478 |
| 110 kPa | 20.959 kg/s | 20.947 kg/s | 1.923 | 1.243 | 0.845 | 4 641 |

Both points lie on the vertical, choked part of the line, deeper in choke than any measured point: there the
pressure ratio rises with the back pressure at the same flow, so these ratios and efficiencies are not compared
with a measured point (the measured point with the highest flow, 20.88 kg/s, has pressure ratio 1.995 and
efficiency 0.890 at a higher back pressure). The compared ratios come from the speed line at 98 % of choke.

Stations 1 and 4 are 4.19 cm upstream and 10.67 cm downstream of the hub leading edge (as in the experiment);
totals are mass-flow weighted over slabs 8 mm thick; the mass flow is for the whole annulus (18 sectors).
Run: 4 641 iterations (speed raised 20, 50, 76, 100 %, then 100 kPa and 110 kPa), 1.8 hours on 16 cores.
Each point ended when the monitored flows changed by less than 0.05 % over 300 iterations.

## Coarse against fine mesh: why the first run missed

The first run (`coarse_mesh/`, 842 245 cells: 8 mm cells in the passage, 2 mm on the blades) passed only
19.69 kg/s at 100 kPa and 18.77 kg/s at 110 kPa, 6 to 10 % less than measured, with a pressure ratio of
1.78/1.83 and an efficiency of 0.76/0.75. Its suction sides separate from 50 to 90 % span (reversed flow on 15 to
21 % of the blade area) and the separated layer blocks the passage. Its blade surfaces are stepped where the
separation starts: 6.3 % of the blade area is tilted more than 30 degrees from the surface, against 1.7 % on an
earlier mesh with the fine sizes. Leaks, the periodic couple, the tip gap, the boundary settings and the
averaging were checked and ruled out.

The fine mesh (1 165 162 cells: 4 mm in the passage, 1 mm on the blades, 0.25 mm along the blade edges, the
same wall layers and solver settings) gives 20.97 kg/s with the flow attached. So the miss was the mesh.

![Coarse against fine mesh at 80 % span](images/compare_coarse_fine_span80.png)

*Relative Mach number at 80 % span, both meshes at 110 kPa back pressure. Inside the white line the axial
velocity is negative (reversed flow). Left: the coarse mesh, a thick separated layer on every suction side, the
passage shock pushed forward to the leading edge. Right: the fine mesh, the passage shock inside the passage and
only a thin layer of reversed flow at the wall near the trailing edge.*

## The mesh

| | Fine mesh (this run) |
|---|---|
| Cells | 1 165 162 (cut cells, polyhedra at the walls), meshed in 80 s on 16 threads |
| Cell sizes | 4 mm in the passage, 2 mm on hub and casing, 1 mm on the blades (2 mm deep), 0.5 mm on the blade tip, 0.25 mm along the sharp blade edges |
| Wall layers | offset layers on blades, hub and casing: 5 layers, first cell 0.05 mm, growth 1.3, stack 0.45 mm |
| Layer coverage | all 5 layers on 90 % of the blade area (some layers on 97 %); hub 99.6 %, casing 99.7 % |
| Tip gap (0.356 mm) | filled with at least 3 cells (`gapFill`), plus the casing layers: 7 to 14 cells from tip to casing on 87 % of the tip faces (median 10) |
| y+ (final iteration, face average) | blades 26 to 41, hub 20, casing 10 (wall functions) |
| Against the surface | volume +0.004 %; inlet, outlet and periodic areas within 0.05 %; periodic couple covers 99.996 % / 99.96 % of the two sides |
| checkMesh (mesher, before the couple was added) | Mesh OK: max skewness 3.5, max non-orthogonality 80.0 (3 244 faces above 70 degrees) |

Two things a visitor will see and should know:

* **Faces standing off the surface at sharp edges.** Along the leading and trailing edges and round the tip,
  some wall faces stand off the surface: 0.6 to 0.8 % of each blade side's area lies more than 0.2 mm off it
  (distance from the face centre to the plane of the nearest surface triangles). They show as small tabs in the
  close-up pictures. They are a known limit of the cut-cell mesher at sharp edges.
* **checkMesh on the published mesh reports 60 highly skewed faces** (max skewness 98.6) while the mesher's own
  check, before the periodic couple was added, passed with max skewness 3.5; the smallest face area also
  changed (5.0e-24 to 2.4e-22 m2). The non-orthogonality is unchanged. The faces are not on the couple (removing
  the couple's data does not change the count). The solver ran on the published mesh. The cause is not yet
  found.

The four blade-surface pictures and the tip-gap section below show the later 1,296,963-cell tip-layer mesh, where the wall follows the blade's edges and the tip carries layers. On the 1,165,162-cell mesh described above, faces stood off the surface along the edges.

![Blade surface mesh, suction side](images/blade3d_suction.png)

*One whole blade (assembled from the patches of the sector and its periodic neighbour), suction side, with the
hub around its root. Finer faces along the leading edge, trailing edge and tip. The thin line near the trailing
edge is the periodic plane, where the two pieces of the blade meet.*

![Blade surface mesh, pressure side](images/blade3d_pressure.png)

*The same blade from the pressure side.*

![Leading edge](images/blade3d_le.png)

*Leading edge between 45 and 70 % span seen from the suction side: the 0.25 mm edge refinement. A few
faces still stand off the surface, at the blade root and one on this edge.*

![Blade tip](images/blade3d_tip.png)

*The front half of the blade tip seen from outside (tip faces 0.5 mm, sand colour; blade side blue).*

![Mesh at mid span](images/mesh_b2b_span50.png)

*The mesh on the blade-to-blade surface at 50 % span (a surface of constant span unrolled: axial position against
radius times angle). Red: the blade walls. The octree steps from 4 mm in the passage to 1 mm round the blades and
0.25 mm at the edges; the thin band round each blade is the wall layers. Long curved cell edges are where the
curved surface grazes flat cell faces.*

![Layers at the leading edge](images/mesh_layers_le.png)

*Leading edge at 50 % span: the 5 offset layers (first cell 0.05 mm, growth 1.3) wrap round the edge; grey is the
blade.*

![Layers at mid chord](images/mesh_layers_midchord.png)

*Mid chord at 50 % span: the layers on both sides of the blade and the jump to the 1 mm cells beyond them.*

![Layers at the trailing edge](images/mesh_layers_te.png)

*Trailing edge at 50 % span.*

![Tip gap](images/mesh_tip_gap.png)

*The tip gap in a plane across the blade at z = 20 mm: layers on the casing and on the tip, the gap cells between them.
The casing appears sloped because the plane is inclined to the axis and the casing radius falls along it.*

![Blade-hub corner](images/mesh_hub_corner.png)

*The blade root in the same kind of plane: hub and blade layers meet in the corner.*

## The flow field

All flow pictures are from the final iteration (4 641) at 110 kPa back pressure, choked. The relative Mach number
is the Mach number of the velocity seen by the blade (in the rotating frame); it shows the shocks best.

![Relative Mach number, blade to blade](images/flow_mach_b2b.png)

*Relative Mach number on blade-to-blade surfaces at 10, 50 and 90 % span, three passages (the sector repeated
periodically), contour lines every 0.1. The inflow is supersonic relative to the blades over almost the whole
span (10 mm ahead of the blades about 1.2 near the hub, 1.4 near the tip); the passage shock stands inside the
passage, as expected at choke.*

![Static pressure, blade to blade](images/flow_pressure_b2b.png)

*Static pressure on the same surfaces, contour lines every 10 kPa.*

![Meridional view](images/flow_meridional.png)

*Relative Mach number and static pressure averaged over the pitch (volume weighted) in the axial-radial plane,
with the measuring stations 1 and 4.*

![Pressure on the suction side](images/flow_blade_pressure_suction.png)

*Static pressure on the blade, suction side (tip-layer mesh, iteration 4 693): low pressure over the front, the passage shock's foot as the sharp
rise across the span.*

![Pressure on the pressure side](images/flow_blade_pressure_pressure.png)

*Static pressure on the blade, pressure side (tip-layer mesh, iteration 4 693).*

## Flow through the tip gap

The blade tips run 0.356 mm under the casing. The pressure side of a blade is at a higher pressure than its suction side, so gas is driven over the tip. This section shows that flow and checks it in three ways. It uses a separate run at 124 kPa back pressure, the settled speed-line point nearest to NASA's peak-efficiency point: started from the 110 kPa solution, settled after 3 807 more iterations at 20.51 kg/s, pressure ratio 2.063 and efficiency 0.849, the same as the speed-line record for that point.

![Flow through the tip gap](images/flow_tip_gap.png)

*A plane across the blade at z = 20 mm, the same plane as the mesh picture above. The gas crosses the tip at 276 m/s on average (361 m/s at most) and leaves along the casing as a jet on the suction side.*

![Flow over the blade tips](images/flow_tip_surface.png)

*Relative Mach number and velocity on the surface in the middle of the gap. Over the tips the arrows turn across the blade.*

![Paths of the leakage flow](images/flow_tip_paths.png)

*Paths of the gas that crosses the tip, followed in the rotating frame from 90 starting points in the gap. The gas from the front of the blade rolls up into the tip vortex and crosses the passage towards the next blade.*

### Check 1: how much leaks

| | |
| --- | ---: |
| Gap height in the mesh (design 0.356 mm) | 0.355 to 0.390 mm, median 0.374 mm |
| Cells in the gap, per sector | 147 721 |
| Leakage per blade | 0.00509 kg/s |
| Leakage as a share of the rotor flow | 0.89 % |
| Mean pressure difference across the tip | 50.6 kPa |
| Leakage over a loss-free estimate from that pressure difference | 0.74 (incompressible), 0.86 (compressible) |

The leakage is the mass flow across the tip's middle line, summed over the gap cells. The loss-free estimate lets the full gap area pass gas at the speed the pressure difference across the tip would give without friction. A real gap passes less, because the jet contracts and the walls slow it; a ratio somewhat below one is what is expected. There is no measurement of the leakage flow itself for this rotor, so this is a check of plausibility, not a comparison. At 110 kPa (choked) the same sums give 0.83 % and ratios of 0.75 and 0.87.

### Check 2: the path of the tip vortex

NASA measured the flow near the tip with a laser. At peak efficiency the core of the tip vortex leaves the leading edge at about 18 degrees from the blade; Chima's computation gave 17 degrees and Chen's model 16.7 degrees (Chima, NASA TM-107216). In this solution the gas that crosses the first 12 % of the chord leaves at 18.1 degrees, measured on its mean path between 10 and 50 % of the chord. Taking the first 8 % or the first 20 % of the chord instead gives 18.6 and 19.3 degrees. So the path agrees with the measurement within about one degree. The paths use the velocity of the nearest cell, without interpolation.

### Check 3: the profiles behind the rotor

![Spanwise profiles at station 4](images/exit_profiles.png)

*Total pressure ratio, total temperature ratio, efficiency and flow angle at station 4 against span, with NASA's measurements at peak efficiency (18 spans, in `reference_data/rotor37_exp_data.xlsx`). The computed values are mass-flow weighted over the pitch.*

| Span | Pressure ratio, measured | Tessera | Temperature ratio, measured | Tessera |
| ---: | ---: | ---: | ---: | ---: |
| 85 % | 2.032 | 2.036 | 1.274 | 1.275 |
| 90 % | 2.010 | 2.017 | 1.278 | 1.284 |
| 94 % | 1.991 | 1.969 | 1.284 | 1.303 |
| 97 % | 1.959 | 1.904 | 1.284 | 1.321 |

From 60 to 90 % span the pressure ratio is within 0.4 % of the measurement. In the outer 6 % of the span, where the leakage flow ends up, the computation loses too much: at 97 % span the pressure ratio is 2.8 % low and the temperature ratio 2.9 % high, so the efficiency there is 0.63 against a measured 0.75. Between 25 and 50 % span the pressure ratio is 2 to 3 % low (the measured bulge near 37 % span is missing) and the flow angle is about 1.5 degrees low. Over all 18 spans the pressure ratio is 0.9 % low on average.

![Total-pressure loss on three planes](images/flow_loss.png)

*Where the loss is made: total-pressure loss (one minus the total pressure over the total pressure a loss-free flow would have at the same total temperature) inside the passage, just behind the blades and at station 4. The dark band under the casing is the leakage flow and the casing layer; the stripes are the blade wakes.*

### What this does and does not show

* The gap is in the mesh at the right height, gas goes through it in the right direction, and the amount is plausible.
* The tip vortex leaves the blade at the measured angle within about one degree.
* The loss near the casing is too high. The cells beside the gap and in the outer passage are 1 mm and larger, so the leakage jet and the vortex are smeared; the cell pattern shows in the loss picture. Wall functions and the k-omega SST model are a second possible cause. Neither was separated here.
* One mesh, one operating point for the profiles. No mesh refinement study of the tip region was made, and the vortex angle was read from one solution.

The numbers are in [tip_leakage/](tip_leakage).

## Download and view

The finished case (mesh, start fields, final iteration, dictionaries, shortened logs, `result.json`) comes in two
zips, release assets of this repository (GitHub does not take files over 100 MB in the repository itself):

| Download | What | Size | sha256 |
|---|---|---|---|
| [rotor37_tessera_mesh_and_setup.zip](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/releases/download/tessera-rotor37-v1/rotor37_tessera_mesh_and_setup.zip) | mesh, `0/`, `system/`, `constant/` with the surface, logs, `result.json`, `VIEW.md` | 61.4 MB | `e6f08d45a8af939de649cedebc5864b9afee748a5f222c1c0be34fbeb781027a` |
| [rotor37_tessera_results_4641.zip](https://github.com/Ultravis66/NASA-Rotor37-turbomachinery-tessera/releases/download/tessera-rotor37-v1/rotor37_tessera_results_4641.zip) | the final iteration `4641/` (110 kPa, choked) | 136.3 MB | `f6fe6a1b30be188e2f206af1d09d2398670ce46cdff63ccd46d3754c8410d9d3` |

To look at it:

1. Unzip both into the same folder; both fill `rotor37_tessera/` (the mesh zip alone is enough to look at the
   mesh).
2. Open `rotor37_tessera/layers_choke.foam` in [ParaView](https://www.paraview.org) (5.6 or newer), tick the
   walls you want, press Apply, go to the last time and colour by `p`, `U` or `T`.
3. Blade-to-blade view: Slice with "Slice Type: Cylinder", axis (0 0 1), radius 0.216 m (mid span).
   Relative Mach number with the Calculator:
   `mag(U + 1800*(-coordsY*iHat + coordsX*jHat))/sqrt(1.4*287*T)` (the rotor turns about -z at 1800 rad/s, `U`
   is the absolute velocity).

`VIEW.md` in the mesh zip says more (OpenFOAM's own tools, the full annulus). The mesh is OpenFOAM ASCII, the
fields binary; OpenFOAM 13 and 14 read them.

## Rebuild the mesh and run it again

What the run was made from is in [case/](case): `system/meshDict` (mesher settings), the surface and the blade
edge lines in `constant/triSurface/`, `system/createNonConformalCouplesDict` (the periodic couple), the solver
dictionaries, `system/solverSetup.json` (the setup Tessera wrote them from), `0/` and `result.json`.
[definition.py](definition.py) is the case as Tessera's validation runner defines it (geometry, mesh, solver
stages, the comparison). [coarse_mesh/](coarse_mesh) has the coarse run's `meshDict` and `result.json`.

With OpenFOAM 14 (or 13) from openfoam.org and a checkout of Tessera:

```bash
# in the Tessera checkout
OPENFOAM_VERSION=14 ./build.sh                          # the mesher, into build-of14/
OPENFOAM_VERSION=14 tools/solver/openfoam/build.sh      # the solver add-ons, into work/of_models/lib-of14

# the mesh: a copy of case/ from this folder
cp -r <this repository>/tessera/case rotor37 && cd rotor37
mv system/controlDict system/controlDict.solver
cp system/controlDict.mesh system/controlDict           # mesh with the mesh-only controlDict
<Tessera>/tests/tools/run_mesher.sh . <Tessera>/build-of14 16    # cartesianMesh + checkMesh; STATUS says PASS
mv system/controlDict.solver system/controlDict
source /opt/openfoam14/etc/bashrc
createNonConformalCouples                               # joins periodic_2 (turned +20 degrees) to periodic_1
```

The solver dictionaries name the add-ons without a path: put their folder on the library path before running,
`export LD_LIBRARY_PATH=<Tessera>/work/of_models/lib-of$WM_PROJECT_VERSION:$LD_LIBRARY_PATH`. The run itself
went in stages (speed 20, 50, 76, 100 %, then 100 and 110 kPa back pressure); `case/system` holds the last
stage's settings as the run left them (`stopAt writeNow` was set by the steady stop: set `stopAt endTime` to go
on). To repeat the whole run, mesh, stages and comparison included, use Tessera's runner (16 cores, about 2 hours):

```bash
cd <Tessera> && python3 tools/validation/runner.py rotor37 layers_choke --root <results folder> --cores 16
```

## Settings that matter

* The patch names of the surface are the other way round from the flow: the gas **enters** through the patch
  named `outlet` (z = -0.08 m, total pressure and temperature) and **leaves** through `inlet` (z = +0.13 m, back
  pressure). With the names taken literally the rotor runs backwards (pressure ratio 1.3).
* The rotor turns about -z (flow along +z). The periodic sides are coupled with periodic_2 turned +20 degrees
  about +z onto periodic_1 (-20 finds no couplings).
* `cutCell { exactFlatBoundaries yes; }` keeps the periodic planes flat to the corners (otherwise the couple
  covers less of them).
* Inflow: total pressure and temperature with Tessera's total-conditions inlet velocity. Casing: a standing wall
  in the rotating frame (`MRFstationaryWall`); blades and hub turn with the frame.
* A start at full speed crashed: the speed is raised in steps. The local time step may grow by half from cell to
  cell (`rDeltaTSmoothingCoeff 0.5`).
* Results are taken at the measuring stations, not at the boundaries.

## References and data

* Suder, K. L., *Experimental Investigation of the Flow Field in a Transonic, Axial Flow Compressor With Respect
  to the Development of Blockage and Loss*, NASA TM-107310, 1996: the measured speed line (via NASA's
  "rotor 37 exp data.xlsx", NASA Turbulence Modeling Resource), the choking flow 20.93 kg/s (p. 59), the
  measurement uncertainties (pp. 28-29).
* Chima, R. V., *SWIFT Code Assessment for Two Similar Transonic Compressors*, NASA/TM-2009-215520: the
  measuring stations (p. 2) and the blind-test scatter (p. 3).
* Reid, L. and Moore, R. D., NASA TP-1337, 1978: the design values.
* Chima, R. V., *Calculation of Tip Clearance Effects in a Transonic Compressor Rotor*, NASA TM-107216, 1996: the
  measured and computed tip-vortex angles.

The measured data are in [reference_data/](reference_data) with their source statement
([SOURCES.txt](reference_data/SOURCES.txt)); they stay under the terms of their source.

Made with Tessera on OpenFOAM 14 (build 14-a4867fc914c1), runs of 2026-11-26 (coarse) and 2026-11-27 (fine).
