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


# =============================================================================
# USER SETTINGS
# =============================================================================

N_BLADES = 36
THETA = 2.0 * np.pi / N_BLADES
N_ENDWALL_PTS = 250
N_END_FACE_RADIAL = 30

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


def radius_from_curve_at_z(curve_points, z_query):
    """Interpolate radius from a hub or shroud meridional curve at query Z values."""
    order = np.argsort(curve_points[:, 2])
    z_curve = curve_points[order, 2]
    r_curve = radius_xy(curve_points[order])

    return np.interp(z_query, z_curve, r_curve)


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


def capped_blade_to_stl(profiles_dict, filename):
    """
    Build a capped blade STL for visualization only.

    The capped blade is not used in the final cfMesh fluid-domain STL because
    the fluid domain should use the open blade wall surface.
    """
    profile_list = list(profiles_dict.values())
    hub_section = profile_list[0]
    tip_section = profile_list[-1]
    n_points = len(hub_section)

    hub_center = hub_section.mean(axis=0)
    tip_center = tip_section.mean(axis=0)

    n_blade_tris = (len(profile_list) - 1) * (n_points - 1) * 2
    n_cap_tris = (n_points - 1) * 2
    n_total = n_blade_tris + 2 * n_cap_tris

    full_mesh = stl_mesh.Mesh(np.zeros(n_total, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0

    for i in range(len(profile_list) - 1):
        p0 = profile_list[i]
        p1 = profile_list[i + 1]

        for j in range(n_points - 1):
            full_mesh.vectors[tri_idx] = [p0[j], p1[j], p0[j + 1]]
            tri_idx += 1

            full_mesh.vectors[tri_idx] = [p1[j], p1[j + 1], p0[j + 1]]
            tri_idx += 1

    for j in range(n_points - 1):
        full_mesh.vectors[tri_idx] = [hub_center, hub_section[j + 1], hub_section[j]]
        tri_idx += 1

    for j in range(n_points - 1):
        full_mesh.vectors[tri_idx] = [tip_center, tip_section[j], tip_section[j + 1]]
        tri_idx += 1

    save_mesh(full_mesh, filename, f"  Saved: {filename} ({n_total} triangles, capped)")


def curve_to_revolved_surface_stl(points_start, angle, filename):
    """Create a ruled surface by rotating a meridional curve through one passage angle."""
    points_end = rotate_about_z(points_start, angle)
    n = len(points_start)
    n_triangles = (n - 1) * 2

    surface = stl_mesh.Mesh(np.zeros(n_triangles, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0
    for j in range(n - 1):
        surface.vectors[tri_idx] = [points_start[j], points_start[j + 1], points_end[j]]
        tri_idx += 1

        surface.vectors[tri_idx] = [points_end[j], points_start[j + 1], points_end[j + 1]]
        tri_idx += 1

    save_mesh(surface, filename, f"  Saved: {filename} ({n_triangles} triangles)")


def end_face_to_stl(hub_start, hub_end, shroud_start, shroud_end, filename, n_radial=N_END_FACE_RADIAL):
    """
    Create an inlet or outlet face from exact neighboring patch corner points.

    The face is built from two radial edges:
        periodic1 side: hub_start -> shroud_start
        periodic2 side: hub_end   -> shroud_end
    """
    n = n_radial
    n_triangles = (n - 1) * 2
    surface = stl_mesh.Mesh(np.zeros(n_triangles, dtype=stl_mesh.Mesh.dtype))

    alpha = np.linspace(0.0, 1.0, n)
    edge_1 = np.array([hub_start + a * (shroud_start - hub_start) for a in alpha])
    edge_2 = np.array([hub_end + a * (shroud_end - hub_end) for a in alpha])

    tri_idx = 0
    for i in range(n - 1):
        p00 = edge_1[i]
        p10 = edge_1[i + 1]
        p01 = edge_2[i]
        p11 = edge_2[i + 1]

        surface.vectors[tri_idx] = [p00, p10, p01]
        tri_idx += 1

        surface.vectors[tri_idx] = [p10, p11, p01]
        tri_idx += 1

    save_mesh(surface, filename, f"  Saved: {filename} ({n_triangles} triangles)")


def periodic_face_to_stl(hub_edge, shroud_edge, filename):
    """Create a periodic side face by connecting matching hub and shroud edge points."""
    if len(hub_edge) != len(shroud_edge):
        raise ValueError(
            "Hub and shroud point counts must match for watertight periodic faces. "
            f"Got hub={len(hub_edge)}, shroud={len(shroud_edge)}."
        )

    n = len(hub_edge)
    n_triangles = (n - 1) * 2
    surface = stl_mesh.Mesh(np.zeros(n_triangles, dtype=stl_mesh.Mesh.dtype))

    tri_idx = 0
    for j in range(n - 1):
        surface.vectors[tri_idx] = [hub_edge[j], shroud_edge[j], hub_edge[j + 1]]
        tri_idx += 1

        surface.vectors[tri_idx] = [shroud_edge[j], shroud_edge[j + 1], hub_edge[j + 1]]
        tri_idx += 1

    save_mesh(surface, filename, f"  Saved: {filename} ({n_triangles} triangles)")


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


# =============================================================================
# MAIN WORKFLOW
# =============================================================================

def main():
    blade_profiles = read_curve_file(PROFILE_FILE)
    hub_profile = read_curve_file(HUB_FILE)
    shroud_profile = read_curve_file(SHROUD_FILE)

    print_geometry_loaded_summary(blade_profiles, hub_profile, shroud_profile)
    plot_blade_sections(blade_profiles, hub_profile, shroud_profile, OUTPUT_PLOT)

    print_banner("Exporting Blade STL")
    blade_profiles_to_stl(blade_profiles, OUTPUT_BLADE)
    capped_blade_to_stl(blade_profiles, OUTPUT_BLADE_CAPPED)

    print_banner("Building Passage Domain")

    hub_points_raw = list(hub_profile.values())[0]
    shroud_points_raw = list(shroud_profile.values())[0]
    blade_hub_profile = list(blade_profiles.values())[0]

    blade_theta_start = np.arctan2(blade_hub_profile[0, 1], blade_hub_profile[0, 0])
    hub_correction = blade_theta_start - np.arctan2(hub_points_raw[0, 1], hub_points_raw[0, 0])
    shroud_correction = blade_theta_start - np.arctan2(shroud_points_raw[0, 1], shroud_points_raw[0, 0])

    print(f"  Blade reference angle: {np.degrees(blade_theta_start):.3f} deg")
    print(f"  Hub correction:        {np.degrees(hub_correction):.3f} deg")
    print(f"  Shroud correction:     {np.degrees(shroud_correction):.3f} deg")

    hub_points = rotate_about_z(hub_points_raw, hub_correction)
    shroud_points = rotate_about_z(shroud_points_raw, shroud_correction)

    hub_points = resample_curve_by_z(hub_points, N_ENDWALL_PTS)
    shroud_points = resample_curve_by_z(shroud_points, N_ENDWALL_PTS)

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
        hub_points_rotated[0],
        shroud_points[0],
        shroud_points_rotated[0],
        OUTPUT_INLET,
    )

    end_face_to_stl(
        hub_points[-1],
        hub_points_rotated[-1],
        shroud_points[-1],
        shroud_points_rotated[-1],
        OUTPUT_OUTLET,
    )

    periodic_face_to_stl(hub_points, shroud_points, OUTPUT_PERIODIC1)
    periodic_face_to_stl(hub_points_rotated, shroud_points_rotated, OUTPUT_PERIODIC2)

    print("\n  Passage domain complete.")

    print_banner("Exporting named multi-region STL for cfMesh")

    named_meshes = {
        "blade": stl_mesh.Mesh.from_file(OUTPUT_BLADE),
        "hub": stl_mesh.Mesh.from_file(OUTPUT_HUB),
        "shroud": stl_mesh.Mesh.from_file(OUTPUT_SHROUD),
        "inlet": stl_mesh.Mesh.from_file(OUTPUT_INLET),
        "outlet": stl_mesh.Mesh.from_file(OUTPUT_OUTLET),
        "periodic1": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC1),
        "periodic2": stl_mesh.Mesh.from_file(OUTPUT_PERIODIC2),
    }

    write_named_ascii_stl(named_meshes, OUTPUT_CFMESH, flip_winding=True)

    print_surface_extents([OUTPUT_BLADE_CAPPED, OUTPUT_HUB, OUTPUT_SHROUD])
    print_topology_check(blade_profiles, hub_points, shroud_points, theta_outlet)


if __name__ == "__main__":
    main()
