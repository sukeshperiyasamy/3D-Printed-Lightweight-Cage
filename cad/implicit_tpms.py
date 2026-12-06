"""Vectorized SDF + VTK FlyingEdges3D + Manifold3D generator for TPMS and Hybrid architectures.

Supports:
  - gyroid_tpms
  - diamond_tpms
  - schwarz_p_tpms
  - hybrid_truss_shell (reinforced vertical columns + BCCZ/shell + smooth egg cradle)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import math
import numpy as np
import pyvista as pv
from scipy import ndimage
import manifold3d
import trimesh

from cad.topology_graphs import build_bearing_plates_and_plug


def _eval_tpms_sdf_mm(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    arch: str,
    cell_size_mm: float,
    wall_thickness_mm: float,
    radial_grade: float = 0.0,
    z_grade: float = 0.0,
) -> np.ndarray:
    """Evaluate approximate signed distance (mm, positive=solid) for sheet TPMS."""
    k = 2.0 * math.pi / cell_size_mm
    kx, ky, kz = k * X, k * Y, k * Z

    if arch == "gyroid_tpms":
        phi = np.sin(kx) * np.cos(ky) + np.sin(ky) * np.cos(kz) + np.sin(kz) * np.cos(kx)
        grad_scale = 1.25 * k
    elif arch == "diamond_tpms":
        phi = (
            np.sin(kx) * np.sin(ky) * np.sin(kz)
            + np.sin(kx) * np.cos(ky) * np.cos(kz)
            + np.cos(kx) * np.sin(ky) * np.cos(kz)
            + np.cos(kx) * np.cos(ky) * np.sin(kz)
        )
        grad_scale = 1.414 * k
    elif arch == "schwarz_p_tpms":
        phi = np.cos(kx) + np.cos(ky) + np.cos(kz)
        grad_scale = 1.35 * k
    else:
        raise ValueError(f"Unknown TPMS architecture: {arch}")

    # Convert signed level-set to local thickness in mm
    t_local = np.full_like(phi, wall_thickness_mm, dtype=np.float64)
    if abs(radial_grade) > 1e-6:
        r_xy = np.hypot(X - 50.0, Y - 50.0) / (50.0 * math.sqrt(2.0))
        t_local = t_local * np.clip(1.0 + radial_grade * (2.0 * r_xy - 1.0), 0.65, 1.45)
    if abs(z_grade) > 1e-6:
        z_norm = Z / 100.0
        t_local = t_local * np.clip(1.0 + z_grade * (1.0 - 2.0 * z_norm), 0.65, 1.45)

    half_t = 0.5 * t_local
    return half_t - np.abs(phi) / grad_scale


def _eval_hybrid_sdf_mm(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    cfg: dict[str, Any],
) -> np.ndarray:
    """Evaluate SDF for Hybrid Truss-Shell: continuous Gyroid shell + perimeter Z-columns + cavity cradle."""
    cell_size = float(cfg.get("tpms_cell_size_mm", 25.0))
    t_wall = float(cfg.get("wall_thickness_mm", 1.15))
    sdf_shell = _eval_tpms_sdf_mm(
        X, Y, Z,
        arch=cfg.get("hybrid_shell_type", "gyroid_tpms"),
        cell_size_mm=cell_size,
        wall_thickness_mm=t_wall,
        radial_grade=float(cfg.get("radial_grade", 0.20)),
    )

    # Add reinforced vertical corner & edge perimeter columns inset cleanly inside [0, 100]
    r_col = 0.5 * float(cfg.get("d_vert_mm", 3.0))
    inset = r_col + 0.25
    xs_col = np.linspace(inset, 100.0 - inset, int(cfg.get("n_cells", [4, 4, 4])[0]) + 1)
    ys_col = np.linspace(inset, 100.0 - inset, int(cfg.get("n_cells", [4, 4, 4])[1]) + 1)
    sdf_cols = np.full_like(X, -10.0)
    for xc in xs_col:
        for yc in ys_col:
            # Skip interior columns passing through central 58 mm cavity
            if math.hypot(xc - 50.0, yc - 50.0) < 31.0:
                continue
            d_col = r_col - np.hypot(X - xc, Y - yc)
            sdf_cols = np.maximum(sdf_cols, d_col)

    # Smooth inner cavity rim shell (thickens around egg sphere r in [29, 30.8] for stress transfer)
    r_sph = np.sqrt((X - 50.0) ** 2 + (Y - 50.0) ** 2 + (Z - 50.0) ** 2)
    cradle_t = float(cfg.get("cavity_rim_thickness_mm", 1.2))
    r_cav = 0.5 * float(cfg["egg_cavity"]["sphere_diameter_mm"])
    sdf_cradle = np.minimum(r_sph - r_cav, (r_cav + cradle_t) - r_sph)
    # Perforate cradle above z=50 shaft and keep open lattice vents
    sdf_cradle = np.minimum(sdf_cradle, sdf_shell + 0.5)

    # Smooth union (smin-like soft blend with k=0.8 mm reduces junction stress risers)
    k_blend = float(cfg.get("fillet_radius_mm", 0.8))
    h = np.clip(0.5 + 0.5 * (sdf_cols - sdf_shell) / max(1e-3, k_blend), 0.0, 1.0)
    sdf_union = sdf_cols * h + sdf_shell * (1.0 - h) + k_blend * h * (1.0 - h)
    return np.maximum(sdf_union, sdf_cradle)


def evaluate_implicit_sdf_grid(
    cfg: dict[str, Any],
    nx: int = 101,
    ny: int = 101,
    nz: int = 101,
    x_range: tuple[float, float] = (0.0, 100.0),
    y_range: tuple[float, float] = (0.0, 100.0),
    z_range: tuple[float, float] = (0.0, 100.0),
) -> tuple[np.ndarray, tuple[float, float, float]]:
    """Evaluate SDF (positive inside solid) on a regular 3D voxel grid."""
    xs = np.linspace(x_range[0], x_range[1], nx)
    ys = np.linspace(y_range[0], y_range[1], ny)
    zs = np.linspace(z_range[0], z_range[1], nz)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    arch = cfg["architecture"]

    if arch in ("gyroid_tpms", "diamond_tpms", "schwarz_p_tpms"):
        sdf = _eval_tpms_sdf_mm(
            X, Y, Z,
            arch=arch,
            cell_size_mm=float(cfg.get("tpms_cell_size_mm", 25.0)),
            wall_thickness_mm=float(cfg.get("wall_thickness_mm", 1.25)),
            radial_grade=float(cfg.get("radial_grade", 0.0)),
            z_grade=float(cfg.get("z_grade", 0.0)),
        )
    elif arch == "hybrid_truss_shell":
        sdf = _eval_hybrid_sdf_mm(X, Y, Z, cfg)
    else:
        raise ValueError(f"Unsupported implicit SDF architecture: {arch}")

    # Enforce outer thin perimeter wall framing if requested (optional) & bearing plates in SDF
    bot_t = float(cfg.get("bottom_plate_thickness_mm", 1.6))
    top_t = float(cfg.get("top_plate_thickness_mm", 1.6))
    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav = 0.5 * float(cav["sphere_diameter_mm"])
    opening = cfg.get("egg_insertion_opening", {})
    r_open = 0.5 * float(opening.get("opening_diameter_mm", 51.0))

    # Optional outer corner frame pillars for TPMS if specified
    if cfg.get("tpms_corner_pillars", False):
        r_p = 1.6
        for px in (2.2, 97.8):
            for py in (2.2, 97.8):
                sdf = np.maximum(sdf, r_p - np.hypot(X - px, Y - py))

    # Apply central sphere and top shaft void subtraction cleanly in SDF
    r_sph = np.sqrt((X - cx) ** 2 + (Y - cy) ** 2 + (Z - cz) ** 2)
    sdf = np.minimum(sdf, r_sph - r_cav)
    if opening.get("mode") == "top_access_shaft":
        r_xy = np.hypot(X - cx, Y - cy)
        shaft_d = np.where(Z >= cz, r_xy - r_open, 100.0)
        sdf = np.minimum(sdf, shaft_d)

    # Top/bottom plates in SDF space (matched to build_bearing_plates_and_plug for FEA consistency)
    if bot_t > 0.0:
        bot_hole_r = 0.5 * float(cfg.get("bottom_hole_diameter_mm", 38.0))
        r_xy = np.hypot(X - cx, Y - cy)
        bot_sdf = np.minimum(bot_t - Z, r_xy - bot_hole_r)
        sdf = np.maximum(sdf, bot_sdf)
    if top_t > 0.0:
        r_xy = np.hypot(X - cx, Y - cy)
        top_sdf = np.minimum(Z - (100.0 - top_t), r_xy - r_open)
        sdf = np.maximum(sdf, top_sdf)

    spacing = ((x_range[1] - x_range[0]) / (nx - 1), (y_range[1] - y_range[0]) / (ny - 1), (z_range[1] - z_range[0]) / (nz - 1))
    return sdf, spacing


def build_implicit_solids(
    cfg: dict[str, Any],
    grid_n: int = 101,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None, np.ndarray]:
    """Extract watertight Manifold3D solid + stepped plug from implicit SDF."""
    sdf, spacing = evaluate_implicit_sdf_grid(cfg, nx=grid_n, ny=grid_n, nz=grid_n)

    # Keep only 6-connected main load-bearing component before meshing
    occ = sdf >= 0.0
    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        main_mask = labeled == int(np.argmax(sizes))
        sdf = np.where(main_mask, sdf, -0.5)

    # Cap boundary planes slightly negative so FlyingEdges3D produces closed watertight surface inside [0, 100]^3
    sdf_closed = sdf.copy()
    sdf_closed[0, :, :] = -0.2; sdf_closed[-1, :, :] = -0.2
    sdf_closed[:, 0, :] = -0.2; sdf_closed[:, -1, :] = -0.2
    sdf_closed[:, :, 0] = -0.2; sdf_closed[:, :, -1] = -0.2

    grid = pv.ImageData(dimensions=(grid_n, grid_n, grid_n), spacing=spacing, origin=(0.0, 0.0, 0.0))
    grid.point_data["sdf"] = sdf_closed.ravel(order="F")
    surf = grid.contour([0.0], scalars="sdf").triangulate()
    verts = np.asarray(surf.points, dtype=np.float64)
    faces = np.asarray(surf.faces, dtype=np.int64).reshape(-1, 4)[:, 1:4]

    # Snap near-boundary vertices cleanly to [0, 100] and build Manifold
    tm = trimesh.Trimesh(vertices=verts, faces=faces, process=True)
    tm.fix_normals()
    m_mesh = manifold3d.Mesh(
        vert_properties=np.asarray(tm.vertices, dtype=np.float32),
        tri_verts=np.asarray(tm.faces, dtype=np.uint32),
    )
    m_core = manifold3d.Manifold(m_mesh)

    # Union with exact CAD stepped bearing collar & plates so stepped counterbore is exact
    plate_parts, plug = build_bearing_plates_and_plug(cfg)
    body = manifold3d.Manifold.batch_boolean([m_core] + plate_parts, manifold3d.OpType.Add)
    body = body ^ manifold3d.Manifold.cube([100.0, 100.0, 100.0], center=False)

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    void = manifold3d.Manifold.sphere(0.5 * float(cav["sphere_diameter_mm"]), 48).translate([cx, cy, cz])
    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening.get("opening_diameter_mm", 51.0))
        void = void + manifold3d.Manifold.cylinder(102.0 - cz, r_open, r_open, 48, center=False).translate([cx, cy, cz])

    body = body - void
    comps = body.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        body = comps[0]

    return body, plug, sdf
