"""
================================================================================
NASA Rotor 37 — Blade Geometry & CFD Domain Builder
================================================================================
Author: Mitchell R. Stolk
License: MIT

Reads Rotor 37 blade, hub, and shroud curve files and builds a single-passage
CFD surface geometry for cfMesh + OpenFOAM.

Required input files, placed in the same directory as this script:
    profile.curve   — 6 spanwise blade profiles: 0%, 20%, 40%, 60%, 80%, 100%
    hub.curve       — hub endwall meridional curve
    shroud.curve    — shroud endwall meridional curve

Input units:
    Source curve files are in centimeters. Coordinates are converted to meters
    during import.

Output files:
    rotor37_blade.stl             — open blade wall surface for CFD domain
    rotor37_blade_capped.stl      — capped blade solid, visualization only
    rotor37_hub_surface.stl       — hub endwall over one passage
    rotor37_shroud_surface.stl    — shroud endwall over one passage
    rotor37_inlet.stl             — inlet face
    rotor37_outlet.stl            — outlet face
    rotor37_periodic1.stl         — first periodic side face
    rotor37_periodic2.stl         — second periodic side face
    rotor37_cfmesh.stl            — named multi-region STL for cfMesh
    rotor37_blade_sections.png    — diagnostic geometry plot

Passage geometry:
    36 blades -> 10 degree passage sector
    Zero tip clearance for initial validation runs

Reference:
    Reid, L. and Moore, R.D. (1978). Design and Overall Performance of Four
    Highly Loaded, High-Speed Inlet Stages for an Advanced High-Pressure-Ratio
    Core Compressor. NASA Technical Paper 1337.
================================================================================
"""

from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from stl import mesh as stl_mesh
from scipy.spatial import Delaunay
from matplotlib.path import Path as MplPath

# =============================================================================
# USER SETTINGS
# =============================================================================

ROTOR_BLADE_COUNT = 36      # Real Rotor 37 blade count
N_PASSAGES = 2             # Computational sector contains 2 real passages

PITCH = 2.0 * np.pi / ROTOR_BLADE_COUNT      # 10 degrees
SECTOR_ANGLE = N_PASSAGES * PITCH            # 20 degrees

# Keep THETA only if old functions still expect an angle variable.
# From here forward, THETA means computational sector angle, not blade pitch.
THETA = SECTOR_ANGLE

N_ENDWALL_PTS = 250
N_END_FACE_RADIAL = 2
N_THETA_PTS = 41
N_RADIAL_PTS = 30

BLADE_ENDWALL_CLEARANCE = 0.0015  # 1.5 mm artificial meshing clearance
CUTTER_RADIAL_OVERCUT = 0.010  # 10 mm radial overcut for boolean cutters only

Z_INLET_EXTENSION  = -0.08   # extend upstream to this Z [m]
Z_OUTLET_EXTENSION =  0.13   # extend downstream to this Z [m]

blade_center_angles = [
    -0.5 * PITCH,   # blade 1 centered at -5 deg
     0.5 * PITCH,   # blade 2 centered at +5 deg
]


PROFILE_FILE = "profile.curve"
HUB_FILE = "hub.curve"
SHROUD_FILE = "shroud.curve"

OUTPUT_BLADE = "rotor37_blade.stl"
OUTPUT_BLADE_CAPPED = "rotor37_blade_capped.stl"
OUTPUT_HUB = "rotor37_hub_surface.stl"
OUTPUT_SHROUD = "rotor37_shroud_surface.stl"
OUTPUT_INLET = "rotor37_inlet.stl"
OUTPUT_OUTLET = "rotor37_outlet.stl"
OUTPUT_PERIODIC1 = "rotor37_periodic1.stl"
OUTPUT_PERIODIC2 = "rotor37_periodic2.stl"
OUTPUT_CFMESH = "rotor37_cfmesh.stl"
OUTPUT_PLOT = "rotor37_blade_sections.png"


# =============================================================================
# GENERAL UTILITIES
# =============================================================================

def print_banner(title):
    print("\n" + "=" * 60)
    print(f"  {title}")
    print("=" * 60)


def radius_xy(points):
    return np.sqrt(points[:, 0] ** 2 + points[:, 1] ** 2)


def theta_xy(points):
    return np.arctan2(points[:, 1], points[:, 0])


def rotate_about_z(points, angle):
    """Rotate an array of XYZ points about the Z axis."""
    c = np.cos(angle)
    s = np.sin(angle)

    rotated = points.copy()
    rotated[:, 0] = points[:, 0] * c - points[:, 1] * s
    rotated[:, 1] = points[:, 0] * s + points[:, 1] * c

    return rotated


def resample_curve_by_z(points, n_points):
    """
    Resample a meridional curve to a fixed number of points using Z as the
    interpolation coordinate.

    This gives hub and shroud matching point counts so the periodic and end-face
    patches can share clean edge topology.
    """
    points_sorted = points[np.argsort(points[:, 2])]

    z_old = points_sorted[:, 2]
    x_old = points_sorted[:, 0]
    y_old = points_sorted[:, 1]

    z_new = np.linspace(z_old[0], z_old[-1], n_points)
    x_new = np.interp(z_new, z_old, x_old)
    y_new = np.interp(z_new, z_old, y_old)

    return np.column_stack([x_new, y_new, z_new])

def resample_meridional_curve_by_z(points, n_points, theta_value):
    """
    Resample hub/shroud as an axisymmetric meridional radius-vs-Z curve
    and place it at one fixed theta angle.

    This avoids carrying unintended theta twist from the source curve.
    """
    points_sorted = points[np.argsort(points[:, 2])]

    z_old = points_sorted[:, 2]
    r_old = radius_xy(points_sorted)

    z_new = np.linspace(z_old[0], z_old[-1], n_points)
    r_new = np.interp(z_new, z_old, r_old)

    x_new = r_new * np.cos(theta_value)
    y_new = r_new * np.sin(theta_value)

    return np.column_stack([x_new, y_new, z_new])

def extend_curve(points, z_inlet, z_outlet):
    """
    Extend hub or shroud curve to new inlet/outlet Z positions by
    extrapolating the radius linearly from the first/last two points.
    """
    points_sorted = points[np.argsort(points[:, 2])]
    
    # Extrapolate upstream
    dz = points_sorted[1, 2] - points_sorted[0, 2]
    dr = np.sqrt(points_sorted[1,0]**2 + points_sorted[1,1]**2) - \
         np.sqrt(points_sorted[0,0]**2 + points_sorted[0,1]**2)
    drdz = dr / dz
    
    z_new_inlet = np.linspace(z_inlet, points_sorted[0, 2], 20)[:-1]
    r_new_inlet = np.sqrt(points_sorted[0,0]**2 + points_sorted[0,1]**2) + \
                  drdz * (z_new_inlet - points_sorted[0, 2])
    theta_start = np.arctan2(points_sorted[0,1], points_sorted[0,0])
    inlet_pts = np.column_stack([r_new_inlet * np.cos(theta_start),
                                  r_new_inlet * np.sin(theta_start),
                                  z_new_inlet])
    
    # Extrapolate downstream
    dz = points_sorted[-1, 2] - points_sorted[-2, 2]
    dr = np.sqrt(points_sorted[-1,0]**2 + points_sorted[-1,1]**2) - \
         np.sqrt(points_sorted[-2,0]**2 + points_sorted[-2,1]**2)
    drdz = dr / dz
    
    z_new_outlet = np.linspace(points_sorted[-1, 2], z_outlet, 20)[1:]
    r_new_outlet = np.sqrt(points_sorted[-1,0]**2 + points_sorted[-1,1]**2) + \
                   drdz * (z_new_outlet - points_sorted[-1, 2])
    theta_end = np.arctan2(points_sorted[-1,1], points_sorted[-1,0])
    outlet_pts = np.column_stack([r_new_outlet * np.cos(theta_end),
                                   r_new_outlet * np.sin(theta_end),
                                   z_new_outlet])
    
    return np.vstack([inlet_pts, points_sorted, outlet_pts])

def radius_from_curve_at_z(curve_points, z_query):
    """Interpolate radius from a hub or shroud meridional curve at query Z values."""
    order = np.argsort(curve_points[:, 2])
    z_curve = curve_points[order, 2]
    r_curve = radius_xy(curve_points[order])

    return np.interp(z_query, z_curve, r_curve)

def apply_blade_endwall_clearance(blade_profiles, hub_points, shroud_points, clearance):
    """
    Move blade points slightly away from hub and shroud to avoid zero-clearance
    contact between a separate capped blade solid and the outer passage shell.
    """
    adjusted = {}
    profile_items = list(blade_profiles.items())

    for label, points in profile_items:
        new_points = points.copy()

        r = radius_xy(new_points)
        theta = theta_xy(new_points)
        z = new_points[:, 2]

        r_hub = radius_from_curve_at_z(hub_points, z)
        r_shroud = radius_from_curve_at_z(shroud_points, z)

        eta = (r - r_hub) / (r_shroud - r_hub)

        eta_min = clearance / (r_shroud - r_hub)
        eta_max = 1.0 - clearance / (r_shroud - r_hub)

        eta_new = np.clip(eta, eta_min, eta_max)

        r_new = r_hub + eta_new * (r_shroud - r_hub)

        new_points[:, 0] = r_new * np.cos(theta)
        new_points[:, 1] = r_new * np.sin(theta)

        adjusted[label] = new_points

    return adjusted

def extend_blade_radially_for_boolean(blade_profiles, hub_points, shroud_points, overcut):
    """
    Radially oversize blade profiles for boolean subtraction.

    This is for cutter geometry only. It pushes the blade root below the hub
    and the blade tip above the shroud so the boolean cutter fully penetrates
    the fluid sector.

    Do NOT use this for the normal blade wall STL. Use it only for
    rotor37_blade_cutters.stl.
    """
    extended = {}

    for label, points in blade_profiles.items():
        new_points = points.copy()

        r = radius_xy(new_points)
        theta = theta_xy(new_points)
        z = new_points[:, 2]

        r_hub = radius_from_curve_at_z(hub_points, z)
        r_shroud = radius_from_curve_at_z(shroud_points, z)

        span = r_shroud - r_hub
        eta = (r - r_hub) / span

        r_inner_cut = r_hub - overcut
        r_outer_cut = r_shroud + overcut

        r_new = r_inner_cut + eta * (r_outer_cut - r_inner_cut)

        new_points[:, 0] = r_new * np.cos(theta)
        new_points[:, 1] = r_new * np.sin(theta)

        extended[label] = new_points

    return extended

# =============================================================================
# FILE READERS
# =============================================================================

def read_curve_file(filepath):
    """
    Read a .curve file and return a dict of named profiles.

    Handles files with section headers beginning with '#'. If a file has no
    section headers, the entire file is treated as one profile. Coordinates are
    converted from centimeters to meters.
    """
    profiles = {}
    current_label = None
    current_points = []

    filepath = Path(filepath)

    with filepath.open("r") as f:
        for line in f:
            line = line.strip()

            if not line:
                continue

            if line.startswith("#"):
                if current_label is not None and current_points:
                    profiles[current_label] = np.array(current_points, dtype=float) / 100.0

                current_label = line[1:].strip()
                current_points = []
                continue

            try:
                values = [float(v) for v in line.split()]
            except ValueError:
                continue

            if len(values) == 3:
                current_points.append(values)

    if current_label is None and current_points:
        profiles[filepath.name] = np.array(current_points, dtype=float) / 100.0
    elif current_label is not None and current_points:
        profiles[current_label] = np.array(current_points, dtype=float) / 100.0

    return profiles


# =============================================================================
# STL WRITERS
# =============================================================================

def save_mesh(mesh_obj, filename, message=None):
    mesh_obj.update_normals()
    mesh_obj.save(filename)

    if message:
        print(message)


def blade_profiles_to_stl(profiles_dict, filename):
    """Triangulate an open blade wall surface from ordered spanwise profiles."""
    profile_list = list(profiles_dict.values())
    n_profiles = len(profile_list)
    n_points = len(profile_list[0])
    n_triangles = (n_profiles - 1) * (n_points - 1) * 2

    blade_mesh = stl_mesh.Mesh(np.zeros(n_triangles, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0
    for i in range(n_profiles - 1):
        p0 = profile_list[i]
        p1 = profile_list[i + 1]

        for j in range(n_points - 1):
            blade_mesh.vectors[tri_idx] = [p0[j], p1[j], p0[j + 1]]
            tri_idx += 1

            blade_mesh.vectors[tri_idx] = [p1[j], p1[j + 1], p0[j + 1]]
            tri_idx += 1

    save_mesh(blade_mesh, filename, f"  Saved: {filename} ({n_triangles} triangles)")

def triangulate_profile_cap(profile_points):
    """
    Triangulate a closed blade profile section using a 2D Delaunay triangulation.

    The profile is projected to its best-fit local 2D plane, triangulated, and
    triangles outside the profile polygon are removed.
    """
    points = np.asarray(profile_points)

    # Use the profile centroid as local origin
    origin = points.mean(axis=0)
    centered = points - origin

    # Build a local 2D basis using SVD/PCA
    _, _, vh = np.linalg.svd(centered, full_matrices=False)
    e1 = vh[0]
    e2 = vh[1]

    # Project 3D profile points to local 2D coordinates
    points_2d = np.column_stack([
        centered @ e1,
        centered @ e2,
    ])

    # Delaunay triangulation in local 2D space
    delaunay = Delaunay(points_2d)

    # Keep only triangles whose centroids are inside the profile polygon
    polygon = MplPath(points_2d)
    kept_triangles = []

    for tri in delaunay.simplices:
        tri_centroid = points_2d[tri].mean(axis=0)

        if polygon.contains_point(tri_centroid):
            kept_triangles.append(tri)

    return np.array(kept_triangles, dtype=int)

def capped_blade_to_stl(profiles_dict, filename):
    """
    Build a capped blade STL using triangulated profile caps.

    This avoids the poor-quality single-center fan caps that produced extremely
    skinny cap triangles and caused cfMesh boundary-region problems.
    """
    profile_list = list(profiles_dict.values())
    hub_section = profile_list[0]
    tip_section = profile_list[-1]
    n_points = len(hub_section)

    # Blade side surface
    n_blade_tris = (len(profile_list) - 1) * (n_points - 1) * 2

    # Better triangulated caps
    hub_cap_tris = triangulate_profile_cap(hub_section)
    tip_cap_tris = triangulate_profile_cap(tip_section)

    n_hub_cap_tris = len(hub_cap_tris)
    n_tip_cap_tris = len(tip_cap_tris)
    n_total = n_blade_tris + n_hub_cap_tris + n_tip_cap_tris

    full_mesh = stl_mesh.Mesh(np.zeros(n_total, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0

    # Blade side surface
    for i in range(len(profile_list) - 1):
        p0 = profile_list[i]
        p1 = profile_list[i + 1]

        for j in range(n_points - 1):
            full_mesh.vectors[tri_idx] = [p0[j], p1[j], p0[j + 1]]
            tri_idx += 1

            full_mesh.vectors[tri_idx] = [p1[j], p1[j + 1], p0[j + 1]]
            tri_idx += 1

    # Hub cap
    # Reverse winding relative to tip cap so the closed blade has consistent normals.
    for tri in hub_cap_tris:
        full_mesh.vectors[tri_idx] = [
            hub_section[tri[0]],
            hub_section[tri[2]],
            hub_section[tri[1]],
        ]
        tri_idx += 1

    # Tip cap
    for tri in tip_cap_tris:
        full_mesh.vectors[tri_idx] = [
            tip_section[tri[0]],
            tip_section[tri[1]],
            tip_section[tri[2]],
        ]
        tri_idx += 1

    save_mesh(
        full_mesh,
        filename,
        f"  Saved: {filename} ({n_total} triangles, capped: "
        f"{n_hub_cap_tris} hub cap, {n_tip_cap_tris} tip cap)"
    )

def two_passage_blades_to_stl(centered_blade_profiles, blade_center_angles,
                              output_blade, output_blade_capped):
    """
    Build two real Rotor 37 blade copies inside a two-passage sector.

    The blade spacing is controlled by blade_center_angles, which should use
    the real blade pitch, not the full sector angle.
    """
    open_blade_meshes = []
    capped_blade_meshes = []

    for i, angle in enumerate(blade_center_angles):
        blade_copy = rotate_blade_profiles(centered_blade_profiles, angle)

        temp_open = f"_temp_blade_{i+1}.stl"
        temp_capped = f"_temp_blade_{i+1}_capped.stl"

        blade_profiles_to_stl(blade_copy, temp_open)
        capped_blade_to_stl(blade_copy, temp_capped)

        open_blade_meshes.append(stl_mesh.Mesh.from_file(temp_open))
        capped_blade_meshes.append(stl_mesh.Mesh.from_file(temp_capped))

    merged_open = merge_stl_meshes(open_blade_meshes)
    merged_capped = merge_stl_meshes(capped_blade_meshes)

    save_mesh(merged_open, output_blade, f"  Saved: {output_blade} with 2 blade copies")
    save_mesh(merged_capped, output_blade_capped, f"  Saved: {output_blade_capped} with 2 capped blade copies")

def grid_to_stl(grid, filename):
    """
    Convert a structured point grid of shape (n_i, n_j, 3) into STL triangles.
    """
    n_i, n_j, _ = grid.shape
    n_triangles = (n_i - 1) * (n_j - 1) * 2

    surface = stl_mesh.Mesh(np.zeros(n_triangles, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0
    for i in range(n_i - 1):
        for j in range(n_j - 1):
            p00 = grid[i, j]
            p10 = grid[i + 1, j]
            p01 = grid[i, j + 1]
            p11 = grid[i + 1, j + 1]

            surface.vectors[tri_idx] = [p00, p10, p01]
            tri_idx += 1

            surface.vectors[tri_idx] = [p10, p11, p01]
            tri_idx += 1

    save_mesh(surface, filename, f"  Saved: {filename} ({n_triangles} triangles)")

def curve_to_revolved_surface_stl(points_start, angle, filename, n_theta=N_THETA_PTS):
    """
    Create a structured hub/shroud surface by rotating the meridional curve
    through multiple theta stations.
    """
    theta_values = np.linspace(0.0, angle, n_theta)

    grid = np.zeros((len(points_start), n_theta, 3))

    for j, theta in enumerate(theta_values):
        grid[:, j, :] = rotate_about_z(points_start, theta)

    grid_to_stl(grid, filename)

def end_face_to_stl(hub_point, shroud_point, angle, filename,
                    n_radial=N_RADIAL_PTS, n_theta=N_THETA_PTS):
    """
    Create a structured inlet or outlet face.

    The face spans:
      - radially from hub to shroud
      - circumferentially through the passage angle
    """
    alpha_values = np.linspace(0.0, 1.0, n_radial)
    theta_values = np.linspace(0.0, angle, n_theta)

    grid = np.zeros((n_radial, n_theta, 3))

    radial_line_start = np.array([
        hub_point + alpha * (shroud_point - hub_point)
        for alpha in alpha_values
    ])

    for j, theta in enumerate(theta_values):
        grid[:, j, :] = rotate_about_z(radial_line_start, theta)

    grid_to_stl(grid, filename)

def periodic_face_to_stl(hub_edge, shroud_edge, filename, n_radial=N_RADIAL_PTS):
    """
    Create a structured periodic side face by connecting matching hub and shroud
    edge points with multiple radial divisions.
    """
    if len(hub_edge) != len(shroud_edge):
        raise ValueError(
            "Hub and shroud point counts must match for periodic faces. "
            f"Got hub={len(hub_edge)}, shroud={len(shroud_edge)}."
        )

    alpha_values = np.linspace(0.0, 1.0, n_radial)

    grid = np.zeros((len(hub_edge), n_radial, 3))

    for j, alpha in enumerate(alpha_values):
        grid[:, j, :] = hub_edge + alpha * (shroud_edge - hub_edge)

    grid_to_stl(grid, filename)

def write_named_ascii_stl(meshes_dict, filename, flip_winding=True):
    """
    Write a named multi-region ASCII STL for cfMesh.

    cfMesh reads each 'solid name' block as a separate boundary patch.
    """
    with open(filename, "w") as f:
        for patch_name, mesh_obj in meshes_dict.items():
            f.write(f"solid {patch_name}\n")

            for tri in mesh_obj.vectors:
                if flip_winding:
                    v0, v1, v2 = tri[0], tri[2], tri[1]
                else:
                    v0, v1, v2 = tri[0], tri[1], tri[2]

                normal = np.cross(v1 - v0, v2 - v0)
                norm = np.linalg.norm(normal)
                if norm > 0.0:
                    normal = normal / norm

                f.write(f"  facet normal {normal[0]:.6e} {normal[1]:.6e} {normal[2]:.6e}\n")
                f.write("    outer loop\n")
                f.write(f"      vertex {v0[0]:.6e} {v0[1]:.6e} {v0[2]:.6e}\n")
                f.write(f"      vertex {v1[0]:.6e} {v1[1]:.6e} {v1[2]:.6e}\n")
                f.write(f"      vertex {v2[0]:.6e} {v2[1]:.6e} {v2[2]:.6e}\n")
                f.write("    endloop\n")
                f.write("  endfacet\n")

            f.write(f"endsolid {patch_name}\n")

    print(f"  Saved: {filename}")


# =============================================================================
# DIAGNOSTICS
# =============================================================================

def plot_blade_sections(blade_profiles, hub_profile, shroud_profile, filename):
    fig = plt.figure(figsize=(14, 8))
    ax = fig.add_subplot(111, projection="3d")

    colors = plt.cm.viridis(np.linspace(0, 1, len(blade_profiles)))

    for (label, points), color in zip(blade_profiles.items(), colors):
        ax.plot(points[:, 2], points[:, 1], points[:, 0], color=color, linewidth=1.5, label=label)

    for points in hub_profile.values():
        ax.plot(points[:, 2], points[:, 1], points[:, 0], "k-", linewidth=2.0, label="Hub")

    for points in shroud_profile.values():
        ax.plot(points[:, 2], points[:, 1], points[:, 0], "r-", linewidth=2.0, label="Shroud")

    ax.set_xlabel("Z — Axial [m]")
    ax.set_ylabel("Y — Tangential [m]")
    ax.set_zlabel("X — Radial [m]")
    ax.set_title("NASA Rotor 37 — Blade Sections with Hub and Shroud")
    ax.view_init(elev=25, azim=-50)
    ax.legend(fontsize=7, loc="upper left")

    plt.tight_layout()
    plt.savefig(filename, dpi=150)
    plt.show()

    print(f"\n  Plot saved: {filename}")


def print_geometry_loaded_summary(blade_profiles, hub_profile, shroud_profile):
    print_banner("Geometry Files Loaded")
    print(f"  Blade profiles: {len(blade_profiles)}")

    for label, points in blade_profiles.items():
        print(f"    {label}: {len(points)} points")

    print(f"  Hub sections:    {len(hub_profile)}")
    print(f"  Shroud sections: {len(shroud_profile)}")


def print_edge_compatibility(hub_points, shroud_points):
    print("\n=== Hub/Shroud Edge Compatibility Check ===")
    print(f"Hub points:    {len(hub_points)}")
    print(f"Shroud points: {len(shroud_points)}")

    print(f"Hub inlet Z:    {hub_points[0, 2]:.8f}")
    print(f"Shroud inlet Z: {shroud_points[0, 2]:.8f}")

    print(f"Hub outlet Z:    {hub_points[-1, 2]:.8f}")
    print(f"Shroud outlet Z: {shroud_points[-1, 2]:.8f}")

    print(f"Inlet Z difference:  {abs(hub_points[0, 2] - shroud_points[0, 2]):.8e}")
    print(f"Outlet Z difference: {abs(hub_points[-1, 2] - shroud_points[-1, 2]):.8e}")


def print_surface_extents(filenames):
    print_banner("Angular Alignment Diagnostic")

    for filename in filenames:
        mesh_obj = stl_mesh.Mesh.from_file(filename)
        points = mesh_obj.vectors.reshape(-1, 3)
        angles = np.degrees(theta_xy(points))

        print(f"  {filename}")
        print(f"    Z:     {points[:, 2].min():.4f} to {points[:, 2].max():.4f} m")
        print(f"    Theta: {angles.min():.2f} to {angles.max():.2f} deg")


def print_topology_check(blade_profiles, hub_points, shroud_points, theta_outlet):
    print_banner("Coordinate Summary")

    blade_hub_profile = list(blade_profiles.values())[0]
    blade_tip_profile = list(blade_profiles.values())[-1]

    r_blade_hub = radius_xy(blade_hub_profile)
    r_blade_tip = radius_xy(blade_tip_profile)
    r_hub_curve = radius_xy(hub_points)
    r_shroud_curve = radius_xy(shroud_points)

    print(f"  Hub    X: {hub_points[:, 0].min():.4f} to {hub_points[:, 0].max():.4f} m  |  Z: {hub_points[:, 2].min():.4f} to {hub_points[:, 2].max():.4f} m")
    print(f"  Shroud X: {shroud_points[:, 0].min():.4f} to {shroud_points[:, 0].max():.4f} m  |  Z: {shroud_points[:, 2].min():.4f} to {shroud_points[:, 2].max():.4f} m")
    print(f"  Blade  Z: {blade_hub_profile[:, 2].min():.4f} to {blade_hub_profile[:, 2].max():.4f} m")
    print(f"  Hub outlet theta: {np.degrees(theta_outlet):.3f} deg")

    r_hub_at_blade_z = radius_from_curve_at_z(hub_points, blade_hub_profile[:, 2])
    r_shroud_at_blade_z = radius_from_curve_at_z(shroud_points, blade_tip_profile[:, 2])

    hub_gap = r_blade_hub - r_hub_at_blade_z
    tip_gap = r_shroud_at_blade_z - r_blade_tip

    print("\n=== Blade-to-Endwall Gap Check ===")
    print(f"  Hub/root gap min:  {hub_gap.min(): .8e} m")
    print(f"  Hub/root gap max:  {hub_gap.max(): .8e} m")
    print(f"  Hub/root gap mean: {hub_gap.mean(): .8e} m")

    print(f"  Tip/shroud gap min:  {tip_gap.min(): .8e} m")
    print(f"  Tip/shroud gap max:  {tip_gap.max(): .8e} m")
    print(f"  Tip/shroud gap mean: {tip_gap.mean(): .8e} m")

    print("\n=== Topology Check ===")
    print(f"  Blade hub profile radius:  {r_blade_hub.min():.4f} to {r_blade_hub.max():.4f} m")
    print(f"  Hub curve radius:          {r_hub_curve.min():.4f} to {r_hub_curve.max():.4f} m")
    print(f"  Blade tip profile radius:  {r_blade_tip.min():.4f} to {r_blade_tip.max():.4f} m")
    print(f"  Shroud curve radius:       {r_shroud_curve.min():.4f} to {r_shroud_curve.max():.4f} m")

    print(f"\n  Blade hub Z: {blade_hub_profile[:, 2].min():.4f} to {blade_hub_profile[:, 2].max():.4f} m")
    print(f"  Hub curve Z: {hub_points[:, 2].min():.4f} to {hub_points[:, 2].max():.4f} m")
    print(f"\n  Blade tip Z: {blade_tip_profile[:, 2].min():.4f} to {blade_tip_profile[:, 2].max():.4f} m")
    print(f"  Shroud Z:    {shroud_points[:, 2].min():.4f} to {shroud_points[:, 2].max():.4f} m")

def rotate_blade_profiles(blade_profiles, angle):
    """
    Rotate every spanwise profile in a blade-profile dictionary.
    """
    rotated = {}

    for label, pts in blade_profiles.items():
        rotated[label] = rotate_about_z(pts, angle)

    return rotated


def merge_stl_meshes(mesh_list):
    """
    Merge multiple numpy-stl mesh objects into one mesh object.
    """
    total_triangles = sum(len(m.vectors) for m in mesh_list)

    merged = stl_mesh.Mesh(np.zeros(total_triangles, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0
    for m in mesh_list:
        n = len(m.vectors)
        merged.vectors[tri_idx:tri_idx + n] = m.vectors
        tri_idx += n

    merged.update_normals()
    return merged

# =============================================================================
# MAIN WORKFLOW
# =============================================================================

def main():
    blade_profiles = read_curve_file(PROFILE_FILE)
    hub_profile = read_curve_file(HUB_FILE)
    shroud_profile = read_curve_file(SHROUD_FILE)
    print_geometry_loaded_summary(blade_profiles, hub_profile, shroud_profile)
    plot_blade_sections(blade_profiles, hub_profile, shroud_profile, OUTPUT_PLOT)
    print_banner("Building Passage Domain")
    hub_points_raw = list(hub_profile.values())[0]
    shroud_points_raw = list(shroud_profile.values())[0]
    blade_hub_profile = list(blade_profiles.values())[0]

    # ------------------------------------------------------------
    # Define the real Rotor 37 single-passage sector
    # 36 blades -> 10 degrees total
    # Center the passage around theta = 0
    # ------------------------------------------------------------
    domain_theta_start = -0.5 * THETA
    domain_theta_end   =  0.5 * THETA
    domain_theta_mid   =  0.0

    print(f"  Physical passage angle: {np.degrees(THETA):.3f} deg")
    print(f"  Domain theta start:     {np.degrees(domain_theta_start):.3f} deg")
    print(f"  Domain theta end:       {np.degrees(domain_theta_end):.3f} deg")

        # ------------------------------------------------------------
    # Rotate blade so its angular midpoint sits at theta = 0
    # ------------------------------------------------------------
    all_blade_points = np.vstack(list(blade_profiles.values()))
    blade_angles = theta_xy(all_blade_points)

    blade_theta_min = blade_angles.min()
    blade_theta_max = blade_angles.max()
    blade_theta_mid = 0.5 * (blade_theta_min + blade_theta_max)

    blade_rotation = domain_theta_mid - blade_theta_mid

    print(f"  Original blade theta min:    {np.degrees(blade_theta_min):.3f} deg")
    print(f"  Original blade theta max:    {np.degrees(blade_theta_max):.3f} deg")
    print(f"  Original blade theta center: {np.degrees(blade_theta_mid):.3f} deg")
    print(f"  Rotating blade by:           {np.degrees(blade_rotation):.3f} deg")

    rotated = {}
    for label, pts in blade_profiles.items():
        rotated[label] = rotate_about_z(pts, blade_rotation)

    blade_profiles = rotated

        # ------------------------------------------------------------
    # Confirm centered blade fits inside the 10-degree passage
    # ------------------------------------------------------------
    all_blade_points = np.vstack(list(blade_profiles.values()))
    blade_angles = theta_xy(all_blade_points)

    blade_theta_min = blade_angles.min()
    blade_theta_max = blade_angles.max()
    blade_theta_width = blade_theta_max - blade_theta_min

    clearance_to_p1 = blade_theta_min - domain_theta_start
    clearance_to_p2 = domain_theta_end - blade_theta_max

    print("\n=== Centered Blade Containment Check ===")
    print(f"  Blade theta min:      {np.degrees(blade_theta_min): .3f} deg")
    print(f"  Blade theta max:      {np.degrees(blade_theta_max): .3f} deg")
    print(f"  Blade angular width:  {np.degrees(blade_theta_width): .3f} deg")
    print(f"  Domain theta start:   {np.degrees(domain_theta_start): .3f} deg")
    print(f"  Domain theta end:     {np.degrees(domain_theta_end): .3f} deg")
    print(f"  Clearance to p1:      {np.degrees(clearance_to_p1): .3f} deg")
    print(f"  Clearance to p2:      {np.degrees(clearance_to_p2): .3f} deg")

    if clearance_to_p1 <= 0.0 or clearance_to_p2 <= 0.0:
        raise RuntimeError(
            "Blade does not fit inside the computational sector after centering. "
            "Increase N_PASSAGES or inspect the blade angular envelope."
        )
    
    # ------------------------------------------------------------
    # Rotate hub and shroud so their starting meridional edge is
    # exactly on periodic1 = domain_theta_start
    # ------------------------------------------------------------
    hub_correction = domain_theta_start - np.arctan2(hub_points_raw[0, 1], hub_points_raw[0, 0])
    shroud_correction = domain_theta_start - np.arctan2(shroud_points_raw[0, 1], shroud_points_raw[0, 0])

    print(f"\n  Hub correction:     {np.degrees(hub_correction):.3f} deg")
    print(f"  Shroud correction:  {np.degrees(shroud_correction):.3f} deg")

    hub_points = resample_meridional_curve_by_z(
        hub_points_raw,
        N_ENDWALL_PTS,
        domain_theta_start,
    )

    shroud_points = resample_meridional_curve_by_z(
        shroud_points_raw,
        N_ENDWALL_PTS,
        domain_theta_start,
    )

    hub_points    = extend_curve(hub_points,    Z_INLET_EXTENSION, Z_OUTLET_EXTENSION)
    shroud_points = extend_curve(shroud_points, Z_INLET_EXTENSION, Z_OUTLET_EXTENSION)

    blade_profiles_for_mesh = apply_blade_endwall_clearance(
        blade_profiles,
        hub_points,
        shroud_points,
        BLADE_ENDWALL_CLEARANCE,
    )

    print_banner("Exporting Two-Passage Blade STL")

    two_passage_blades_to_stl(
        blade_profiles_for_mesh,
        blade_center_angles,
        OUTPUT_BLADE,
        OUTPUT_BLADE_CAPPED,
    )
    
    # ------------------------------------------------------------
    # Export blade cutter solids for boolean subtraction
    # Includes ghost blades outside the sector so the periodic
    # boundary intersections are cut cleanly.
    # ------------------------------------------------------------
    print_banner("Exporting Blade Cutter STL for Boolean")

    blade_cutter_angles = [
        -1.5 * PITCH,   # ghost blade at -15 deg
        -0.5 * PITCH,   # real blade at -5 deg
        0.5 * PITCH,   # real blade at +5 deg
        1.5 * PITCH,   # ghost blade at +15 deg
    ]

    blade_profiles_for_cutters = extend_blade_radially_for_boolean(
        blade_profiles,
        hub_points,
        shroud_points,
        CUTTER_RADIAL_OVERCUT,
    )

    two_passage_blades_to_stl(
        blade_profiles_for_cutters,
        blade_cutter_angles,
        "rotor37_blade_cutters_open.stl",
        "rotor37_blade_cutters.stl",
    )

    hub_points_rotated = rotate_about_z(hub_points, THETA)
    shroud_points_rotated = rotate_about_z(shroud_points, THETA)

    print_edge_compatibility(hub_points, shroud_points)

    curve_to_revolved_surface_stl(hub_points, THETA, OUTPUT_HUB)
    curve_to_revolved_surface_stl(shroud_points, THETA, OUTPUT_SHROUD)

    r_hub_inlet = radius_xy(hub_points[[0]])[0]
    r_shroud_inlet = radius_xy(shroud_points[[0]])[0]
    r_hub_outlet = radius_xy(hub_points[[-1]])[0]
    r_shroud_outlet = radius_xy(shroud_points[[-1]])[0]

    theta_inlet = theta_xy(hub_points[[0]])[0]
    theta_outlet = theta_xy(hub_points[[-1]])[0]

    print(f"  Inlet:  r_hub={r_hub_inlet:.4f}  r_tip={r_shroud_inlet:.4f}  theta={np.degrees(theta_inlet):.3f} deg")
    print(f"  Outlet: r_hub={r_hub_outlet:.4f}  r_tip={r_shroud_outlet:.4f}  theta={np.degrees(theta_outlet):.3f} deg")

    end_face_to_stl(
        hub_points[0],
        shroud_points[0],
        THETA,
        OUTPUT_INLET,
    )

    end_face_to_stl(
        hub_points[-1],
        shroud_points[-1],
        THETA,
        OUTPUT_OUTLET,
    )

    periodic_face_to_stl(hub_points, shroud_points, OUTPUT_PERIODIC1)
    periodic_face_to_stl(hub_points_rotated, shroud_points_rotated, OUTPUT_PERIODIC2)

    print("\n  Passage domain complete.")

    print_banner("Exporting named multi-region STL for cfMesh")

    # ------------------------------------------------------------
    # Sector-only shell for boolean subtraction
    # This does NOT include blades.
    # ------------------------------------------------------------
    sector_meshes = {
        "hub": stl_mesh.Mesh.from_file(OUTPUT_HUB),
        "shroud": stl_mesh.Mesh.from_file(OUTPUT_SHROUD),
        "inlet": stl_mesh.Mesh.from_file(OUTPUT_INLET),
        "outlet": stl_mesh.Mesh.from_file(OUTPUT_OUTLET),
        "periodic1": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC1),
        "periodic2": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC2),
    }

    write_named_ascii_stl(
        sector_meshes,
        "rotor37_sector_shell.stl",
        flip_winding=False,
    )

    # ------------------------------------------------------------
    # Single-region sector shell for CAD boolean testing
    # FreeCAD usually handles this better than multi-solid named STL.
    # ------------------------------------------------------------
    sector_shell_single = merge_stl_meshes([
        stl_mesh.Mesh.from_file(OUTPUT_HUB),
        stl_mesh.Mesh.from_file(OUTPUT_SHROUD),
        stl_mesh.Mesh.from_file(OUTPUT_INLET),
        stl_mesh.Mesh.from_file(OUTPUT_OUTLET),
        stl_mesh.Mesh.from_file(OUTPUT_PERIODIC1),
        stl_mesh.Mesh.from_file(OUTPUT_PERIODIC2),
    ])

    save_mesh(
        sector_shell_single,
        "rotor37_sector_shell_single.stl",
        "  Saved: rotor37_sector_shell_single.stl for boolean"
    )

    # ------------------------------------------------------------
    # Combined named STL for cfMesh/debug viewing
    # This DOES include the blade patch.
    # ------------------------------------------------------------
    named_meshes = {
        "blade": stl_mesh.Mesh.from_file(OUTPUT_BLADE_CAPPED),
        "hub": stl_mesh.Mesh.from_file(OUTPUT_HUB),
        "shroud": stl_mesh.Mesh.from_file(OUTPUT_SHROUD),
        "inlet": stl_mesh.Mesh.from_file(OUTPUT_INLET),
        "outlet": stl_mesh.Mesh.from_file(OUTPUT_OUTLET),
        "periodic1": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC1),
        "periodic2": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC2),
    }

    write_named_ascii_stl(
        named_meshes,
        OUTPUT_CFMESH,
        flip_winding=False,
    )

    print_surface_extents([OUTPUT_BLADE_CAPPED, OUTPUT_HUB, OUTPUT_SHROUD])
    print_topology_check(blade_profiles_for_mesh, hub_points, shroud_points, theta_outlet)

    # Check blade angular extent vs periodic face angles
    print("\n=== Blade Angular Extent ===")
    for label, pts in blade_profiles_for_mesh.items():
        angles = np.degrees(theta_xy(pts))
        print(f"  {label}: theta {angles.min():.3f} to {angles.max():.3f} deg")

    print(f"\n  Periodic 1 at: {np.degrees(theta_inlet):.3f} deg")
    print(f"  Periodic 2 at: {np.degrees(theta_inlet + THETA):.3f} deg")

    print("\n=== Blade Angular Width ===")
    for label, pts in blade_profiles_for_mesh.items():
        angles = np.degrees(theta_xy(pts))
        print(f"  {label}: span = {angles.max() - angles.min():.3f} deg")

    print("\n=== Profile 1 start/end points ===")
    p = list(blade_profiles.values())[0]
    for i in [0, 1, 2, -3, -2, -1]:
        print(f"  [{i:3d}] X={p[i,0]:.4f} Y={p[i,1]:.4f} Z={p[i,2]:.4f}")

    import matplotlib.pyplot as plt
    p = list(blade_profiles.values())[0]
    plt.figure(figsize=(10,6))
    plt.plot(p[:,2], p[:,1], 'b.-', markersize=2)
    plt.xlabel('Z axial')
    plt.ylabel('Y tangential')
    plt.title('Profile 1 - Z vs Y')
    plt.grid(True)
    plt.axis('equal')
    plt.savefig('profile1_shape.png', dpi=150)
    plt.show()
    p = list(blade_profiles.values())[0]
    angles = np.degrees(theta_xy(p))
    print(f"Blade mean theta: {angles.mean():.3f} deg")
    print(f"Blade mid theta:  {(angles.min() + angles.max()) / 2:.3f} deg")


if __name__ == "__main__":
    main()
