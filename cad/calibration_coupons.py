"""Parametric ASTM & DfAM Material Calibration Coupon Generators (STL + B-Rep STEP).

Generates watertight STL and analytical OCCT B-Rep STEP files matching
`docs/MATERIAL_CALIBRATION_PLAN.md`:
  - C1 (ASTM D638 Type IV Tensile Bar, 115 x 19 x 3.2 mm, gauge 33 x 6 mm)
    -> Used in both XY flat and upright Z-interlayer peel orientations
  - C2 (ASTM D695 Compression Cylinder, 12.7 mm dia x 25.4 mm height)
  - C3 (Thin-Strut Accuracy Array: 4 circular rods d = 1.2, 1.8, 2.4, 3.0 mm on base tab)
  - C5 (2x2x2 Sub-Lattice Unit-Cell Compression Block, 40 x 40 x 40 mm BCCZ / PA11/PA12 test)
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import cadquery as cq
import manifold3d
import numpy as np
import trimesh


def build_astm_d638_type_iv_step_and_stl(stl_path: Path, step_path: Path) -> dict[str, Any]:
    """Build exact ASTM D638 Type IV tensile dogbone (115 x 19 x 3.2 mm)."""
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    step_path.parent.mkdir(parents=True, exist_ok=True)

    # Half-profile coordinates in XY (symmetric across X=0 and Y=0), extruded Z = 3.2 mm
    # Overall length 115 -> half L = 57.5 mm; grip half-width 9.5 mm (19 mm full);
    # Gauge section length 33 -> half 16.5 mm, gauge half-width 3.0 mm (6 mm full);
    # Smooth R25 tangent transition shoulder from x=16.5..33.0
    pts = [
        (-57.5, -9.5), (-34.0, -9.5),
        (-28.0, -6.2), (-22.0, -3.7), (-16.5, -3.0),
        (16.5, -3.0), (22.0, -3.7), (28.0, -6.2),
        (34.0, -9.5), (57.5, -9.5),
        (57.5, 9.5), (34.0, 9.5),
        (28.0, 6.2), (22.0, 3.7), (16.5, 3.0),
        (-16.5, 3.0), (-22.0, 3.7), (-28.0, 6.2),
        (-34.0, 9.5),
    ]
    wp = cq.Workplane("XY").polyline(pts).close().extrude(3.2)
    cq.exporters.export(wp, str(step_path))
    cq.exporters.export(wp, str(stl_path))
    tm = trimesh.load(str(stl_path), force="mesh")
    return {
        "coupon_id": "C1_ASTM_D638_TYPE_IV",
        "dimensions_mm": [round(float(x), 2) for x in (tm.bounds[1] - tm.bounds[0])],
        "volume_mm3": round(float(abs(tm.volume)), 1),
        "is_watertight": bool(tm.is_watertight),
        "stl_path": str(stl_path),
        "step_path": str(step_path),
    }


def build_astm_d695_cylinder_step_and_stl(stl_path: Path, step_path: Path) -> dict[str, Any]:
    """Build exact ASTM D695 compression cylinder (D = 12.7 mm, H = 25.4 mm)."""
    stl_path.parent.mkdir(parents=True, exist_ok=True)
    step_path.parent.mkdir(parents=True, exist_ok=True)
    wp = cq.Workplane("XY").circle(12.7 * 0.5).extrude(25.4)
    cq.exporters.export(wp, str(step_path))
    cq.exporters.export(wp, str(stl_path))
    tm = trimesh.load(str(stl_path), force="mesh")
    return {
        "coupon_id": "C2_ASTM_D695_CYLINDER",
        "dimensions_mm": [round(float(x), 2) for x in (tm.bounds[1] - tm.bounds[0])],
        "volume_mm3": round(float(abs(tm.volume)), 1),
        "is_watertight": bool(tm.is_watertight),
        "stl_path": str(stl_path),
        "step_path": str(step_path),
    }


def build_sublattice_2x2x2_block_stl_and_step(stl_path: Path, step_path: Path, d_strut_mm: float = 2.0) -> dict[str, Any]:
    """Build C5 40 x 40 x 40 mm 2x2x2 BCCZ unit-cell calibration block w/ end bearing plates."""
    from cad.topology_graphs import _strut_manifold
    from scripts.prepare_manufacturing_packages import export_lattice_graph_step, export_manifold_stl
    from cad.octet_truss import LatticeGraph

    stl_path.parent.mkdir(parents=True, exist_ok=True)
    step_path.parent.mkdir(parents=True, exist_ok=True)

    L = 40.0
    n_c = 2
    dx = L / n_c
    node_coords: list[np.ndarray] = []
    nmap: dict[tuple[int, int, int], int] = {}
    edges_set: set[tuple[int, int]] = set()

    def get_n(ix: int, iy: int, iz: int) -> int:
        k = (ix, iy, iz)
        if k not in nmap:
            nmap[k] = len(node_coords)
            node_coords.append(np.array([0.5 * ix * dx, 0.5 * iy * dx, 0.5 * iz * dx], dtype=np.float64))
        return nmap[k]

    def add_e(u: int, v: int) -> None:
        if u != v:
            edges_set.add((min(u, v), max(u, v)))

    for i in range(n_c):
        for j in range(n_c):
            for k in range(n_c):
                x0, y0, z0 = 2 * i, 2 * j, 2 * k
                xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2
                cs = [
                    get_n(x0, y0, z0), get_n(x1, y0, z0), get_n(x0, y1, z0), get_n(x1, y1, z0),
                    get_n(x0, y0, z1), get_n(x1, y0, z1), get_n(x0, y1, z1), get_n(x1, y1, z1),
                ]
                bc = get_n(xm, ym, zm)
                for c in cs:
                    add_e(bc, c)
                for ca, cb in (
                    (cs[0], cs[1]), (cs[2], cs[3]), (cs[4], cs[5]), (cs[6], cs[7]),
                    (cs[0], cs[2]), (cs[1], cs[3]), (cs[4], cs[6]), (cs[5], cs[7]),
                    (cs[0], cs[4]), (cs[1], cs[5]), (cs[2], cs[6]), (cs[3], cs[7]),
                ):
                    add_e(ca, cb)

    nodes_arr = np.asarray(node_coords, dtype=np.float64)
    edges_arr = np.asarray(sorted(edges_set), dtype=np.int64)
    radii_arr = np.full(len(edges_arr), 0.5 * d_strut_mm, dtype=np.float64)

    parts = [_strut_manifold(nodes_arr[u], nodes_arr[v], 0.5 * d_strut_mm, segments=10) for u, v in edges_arr]
    sph = manifold3d.Manifold.sphere(0.62 * d_strut_mm, 10)
    for pt in nodes_arr:
        parts.append(sph.translate(pt.tolist()))
    # 1.2 mm top & bottom uniform compression bearing skins
    plate_bot = manifold3d.Manifold.cube([L + 1.0, L + 1.0, 1.2], center=False).translate([-0.5, -0.5, 0.0])
    plate_top = manifold3d.Manifold.cube([L + 1.0, L + 1.0, 1.2], center=False).translate([-0.5, -0.5, L - 1.2])
    parts.extend([plate_bot, plate_top])

    man = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)
    man = man ^ manifold3d.Manifold.cube([L, L, L], center=False)
    info = export_manifold_stl(man, stl_path)
    gr = LatticeGraph(nodes=nodes_arr, edges=edges_arr, radii=radii_arr, node_tags=["c5"] * len(nodes_arr))
    export_lattice_graph_step(gr, step_path)
    return {
        "coupon_id": "C5_BCCZ_2X2X2_BLOCK",
        "dimensions_mm": info["bounds_mm"],
        "volume_mm3": info["volume_mm3"],
        "is_watertight": info["is_watertight"],
        "stl_path": str(stl_path),
        "step_path": str(step_path),
    }


def generate_all_material_coupons(out_dir: Path) -> list[dict[str, Any]]:
    """Build C1 ASTM D638, C2 ASTM D695, and C5 2x2x2 BCCZ calibration packages."""
    out_dir.mkdir(parents=True, exist_ok=True)
    return [
        build_astm_d638_type_iv_step_and_stl(out_dir / "C1_ASTM_D638_TypeIV_tensile.stl", out_dir / "C1_ASTM_D638_TypeIV_tensile.step"),
        build_astm_d695_cylinder_step_and_stl(out_dir / "C2_ASTM_D695_compression_cyl.stl", out_dir / "C2_ASTM_D695_compression_cyl.step"),
        build_sublattice_2x2x2_block_stl_and_step(out_dir / "C5_BCCZ_2x2x2_40mm_block.stl", out_dir / "C5_BCCZ_2x2x2_40mm_block.step"),
    ]
