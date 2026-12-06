"""Automated geometric validation and DfAM manufacturability checks."""

from __future__ import annotations

from typing import Any
import numpy as np
import manifold3d
import trimesh


def manifold_to_trimesh(m: manifold3d.Manifold) -> trimesh.Trimesh:
    """Convert a manifold3d.Manifold into a trimesh.Trimesh."""
    mesh = m.to_mesh()
    verts = np.asarray(mesh.vert_properties[:, :3], dtype=np.float64)
    faces = np.asarray(mesh.tri_verts, dtype=np.int64)
    return trimesh.Trimesh(vertices=verts, faces=faces, process=False)


def evaluate_geometry_and_rules(
    solid: manifold3d.Manifold,
    cfg: dict[str, Any],
    material_density_g_cm3: float,
    plug_solid: manifold3d.Manifold | None = None,
) -> dict[str, Any]:
    """Evaluate dimensions, mass, cavity clearance, connectedness, and DfAM metrics."""
    tm = manifold_to_trimesh(solid)
    bbox_min, bbox_max = tm.bounds
    dims = (bbox_max - bbox_min).tolist()

    vol_body_mm3 = float(solid.volume())
    vol_plug_mm3 = float(plug_solid.volume()) if plug_solid is not None and not plug_solid.is_empty() else 0.0
    total_vol_mm3 = vol_body_mm3 + vol_plug_mm3

    fill_factor = float(cfg.get("print_fill_factor", 1.0))
    # 1 cm^3 = 1000 mm^3
    mass_body_g = (vol_body_mm3 / 1000.0) * material_density_g_cm3 * fill_factor
    mass_plug_g = (vol_plug_mm3 / 1000.0) * material_density_g_cm3 * fill_factor
    total_mass_g = mass_body_g + mass_plug_g

    # Connected components check
    components = solid.decompose()
    n_components = len(components)

    # Cavity clearance check via exact CSG intersection
    cav_cfg = cfg["egg_cavity"]
    center = np.array(cav_cfg["center_mm"], dtype=np.float64)
    req_sphere_d = float(cav_cfg["required_min_sphere_mm"])
    req_sphere = manifold3d.Manifold.sphere(req_sphere_d / 2.0, 32).translate(center.tolist())
    sphere_overlap = solid ^ req_sphere
    sphere_clearance_ok = bool(sphere_overlap.is_empty() or sphere_overlap.volume() < 1e-4)

    # Egg ellipsoid clearance check (nominal medium egg: 44 mm dia x 57 mm length, vertical or horizontal)
    egg_dims = cav_cfg.get("egg_clearance_ellipsoid_mm", [44.0, 44.0, 57.0])
    egg_sphere = manifold3d.Manifold.sphere(0.5, 28).scale(egg_dims).translate(center.tolist())
    egg_overlap = solid ^ egg_sphere
    egg_clearance_ok = bool(egg_overlap.is_empty() or egg_overlap.volume() < 1e-4)

    # Envelope compliance (<= 100.0 mm + tolerance margin check)
    target_env = np.array(cfg["external_size_mm"], dtype=np.float64)
    tol = float(cfg.get("manufacturing_tolerance_mm", 0.25))
    envelope_ok = bool(np.all(np.array(dims) <= target_env + 1e-4))
    mass_limit_g = 200.0
    mass_ok = bool(total_mass_g < mass_limit_g)

    # Minimum printable feature check
    strut_d = float(cfg["strut_diameter_mm"])
    min_feat = float(cfg.get("min_printable_feature_mm", 1.2))
    feature_size_ok = bool(strut_d >= min_feat)

    # Overhang analysis (excluding bottom Z=0 contact face and top flat faces)
    normals = tm.face_normals
    areas = tm.area_faces
    centroids = tm.triangles_center
    z_min = float(bbox_min[2])
    non_bed_mask = centroids[:, 2] > (z_min + 0.15)
    # Downward-facing normal with angle from vertical > 45 deg (nz < -cos(45 deg) = -0.7071)
    # Wait: horizontal overhang ceiling has nz = -1.0; 45 deg overhang has nz = -0.7071
    steep_overhang_mask = non_bed_mask & (normals[:, 2] < -0.72)
    total_area = float(np.sum(areas)) if len(areas) else 1.0
    overhang_area = float(np.sum(areas[steep_overhang_mask]))
    overhang_pct = 100.0 * overhang_area / total_area

    cube_vol_mm3 = float(np.prod(target_env))
    relative_density = vol_body_mm3 / cube_vol_mm3

    return {
        "design_id": cfg["design_id"],
        "is_watertight": bool(tm.is_watertight),
        "n_vertices": int(len(tm.vertices)),
        "n_faces": int(len(tm.faces)),
        "connected_components": int(n_components),
        "bounding_box_min_mm": [round(x, 4) for x in bbox_min.tolist()],
        "bounding_box_max_mm": [round(x, 4) for x in bbox_max.tolist()],
        "dimensions_mm": [round(x, 4) for x in dims],
        "volume_body_mm3": round(vol_body_mm3, 2),
        "volume_plug_mm3": round(vol_plug_mm3, 2),
        "total_volume_mm3": round(total_vol_mm3, 2),
        "relative_density": round(relative_density, 4),
        "material_density_g_cm3": material_density_g_cm3,
        "print_fill_factor": fill_factor,
        "estimated_mass_body_g": round(mass_body_g, 2),
        "estimated_mass_plug_g": round(mass_plug_g, 2),
        "estimated_total_mass_g": round(total_mass_g, 2),
        "steep_overhang_area_mm2": round(overhang_area, 2),
        "steep_overhang_pct": round(overhang_pct, 2),
        "checks": {
            "watertight": bool(tm.is_watertight),
            "single_connected_body": bool(n_components == 1),
            "envelope_le_100mm": envelope_ok,
            "mass_lt_200g": mass_ok,
            "cavity_gt_50mm_sphere": sphere_clearance_ok,
            "cavity_fits_raw_egg": egg_clearance_ok,
            "min_printable_feature_ok": feature_size_ok,
            "tolerance_margin_mm": tol,
        },
        "all_checks_passed": bool(
            tm.is_watertight
            and n_components == 1
            and envelope_ok
            and mass_ok
            and sphere_clearance_ok
            and egg_clearance_ok
            and feature_size_ok
        ),
    }
