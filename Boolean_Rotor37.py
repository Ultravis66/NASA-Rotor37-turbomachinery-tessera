import bpy
from pathlib import Path

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------
# folder with the STL files: start Blender from that folder, or put its path here
case_dir = Path(".").resolve()

sector_stl = case_dir / "rotor37_sector_shell.stl"
cutters_stl = case_dir / "rotor37_blade_cutters.stl"
output_stl = case_dir / "rotor37_fluid_boolean.stl"

# ------------------------------------------------------------
# Clear Blender scene
# ------------------------------------------------------------
bpy.ops.object.select_all(action="SELECT")
bpy.ops.object.delete()

# ------------------------------------------------------------
# Import sector shell
# ------------------------------------------------------------
bpy.ops.wm.stl_import(filepath=str(sector_stl))
sector = bpy.context.object
sector.name = "fluid_sector"

# ------------------------------------------------------------
# Import blade cutters
# ------------------------------------------------------------
bpy.ops.wm.stl_import(filepath=str(cutters_stl))
cutters = bpy.context.object
cutters.name = "blade_cutters"

# ------------------------------------------------------------
# Clean imported meshes
# ------------------------------------------------------------
for obj in [sector, cutters]:
    bpy.context.view_layer.objects.active = obj
    obj.select_set(True)

    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.select_all(action="SELECT")

    # Merge nearly duplicate vertices
    bpy.ops.mesh.remove_doubles(threshold=1e-6)

    # Fix normals
    bpy.ops.mesh.normals_make_consistent(inside=False)

    bpy.ops.object.mode_set(mode="OBJECT")
    obj.select_set(False)

# ------------------------------------------------------------
# Boolean cut: fluid sector minus blade cutters
# ------------------------------------------------------------
bpy.context.view_layer.objects.active = sector
sector.select_set(True)

bool_mod = sector.modifiers.new(name="subtract_blades", type="BOOLEAN")
bool_mod.operation = "DIFFERENCE"
bool_mod.object = cutters
bool_mod.solver = "EXACT"

bpy.ops.object.modifier_apply(modifier=bool_mod.name)

# ------------------------------------------------------------
# Delete cutter body so only fluid remains
# ------------------------------------------------------------
bpy.data.objects.remove(cutters, do_unlink=True)

# ------------------------------------------------------------
# Export final boolean-cut fluid volume
# ------------------------------------------------------------
bpy.ops.object.select_all(action="DESELECT")
sector.select_set(True)
bpy.context.view_layer.objects.active = sector

bpy.ops.wm.stl_export(
    filepath=str(output_stl),
    export_selected_objects=True,
)

print(f"Saved boolean result: {output_stl}")