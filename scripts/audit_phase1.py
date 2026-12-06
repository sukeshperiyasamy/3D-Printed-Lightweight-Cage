"""Independent Phase 1 engineering audit for OCT-BASE-001 geometry, mesh, and FEA."""

from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
import sys
import time
import os
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.octet_truss import LatticeGraph, build_octet_graph, build_octet_solids
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from simulations.beam_fea import run_beam_compression_fea
from simulations.calculix_fea import (
    find_ccx_executable,
    run_calculix_beam_fea,
    run_calculix_quarter_hex_fea,
    _parse_ccx_dat_reaction,
    _parse_ccx_buckle_factors,
)


def _ccx_env(n_threads: int = 12) -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(n_threads)
    py_dir = Path(sys.executable).parent
    extra_paths = [
        str(py_dir),
        str(py_dir / "Library" / "mingw-w64" / "bin"),
        str(py_dir / "Library" / "usr" / "bin"),
        str(py_dir / "Library" / "bin"),
        str(py_dir / "Scripts"),
    ]
    env["PATH"] = os.pathsep.join(extra_paths) + os.pathsep + env.get("PATH", "")
    return env


def audit_cantilever_and_unit_cell(E_mpa: float, poisson: float) -> dict:
    """Compare Python 3D Euler-Bernoulli vs CalculiX B32 on cantilever bending and 1x1x1 octet cell."""
    work_dir = PROJECT_ROOT / "simulations" / "compression" / "audit"
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()

    # 1. Single strut cantilever bending: L=17.6777 mm, d=2.4 mm (r=1.2), tip uz = -1.0 mm
    L_cant = 25.0 / math.sqrt(2.0)
    r = 1.2
    I = 0.25 * math.pi * (r**4)
    # Euler-Bernoulli fixed-free tip stiffness: 3*E*I / L^3; Timoshenko adds shear deflection L/(k*G*A)
    k_eb = 3.0 * E_mpa * I / (L_cant**3)
    # Build INP for single B32 cantilever along +X
    inp_c = work_dir / "audit_cantilever_B32.inp"
    inp_c.write_text(
        f"""*HEADING
Cantilever B32 Audit
*NODE
1, 0.0, 0.0, 0.0
2, {0.5*L_cant:.6f}, 0.0, 0.0
3, {L_cant:.6f}, 0.0, 0.0
*ELEMENT, TYPE=B32, ELSET=E1
1, 1, 2, 3
*MATERIAL, NAME=MAT
*ELASTIC
{E_mpa:.3f}, {poisson:.4f}
*BEAM SECTION, ELSET=E1, MATERIAL=MAT, SECTION=CIRC
{2*r:.5f}, {2*r:.5f}
0.0, 0.0, 1.0
*NSET, NSET=TOP
3
*STEP
*STATIC
*BOUNDARY
1, 1, 6, 0.0
3, 3, 3, -1.0
*NODE PRINT, NSET=TOP, TOTALS=ONLY
RF
*END STEP
""",
        encoding="utf-8",
    )
    subprocess.run([ccx_exe, "-i", "audit_cantilever_B32"], cwd=str(work_dir), env=_ccx_env(), check=True, capture_output=True)
    rf_cant, _ = _parse_ccx_dat_reaction(work_dir / "audit_cantilever_B32.dat")

    # 2. Single 1x1x1 octet unit cell (25 x 25 x 25 mm, no plates, no cavity)
    unit_cfg = {
        "design_id": "UNIT_OCTET",
        "external_size_mm": [25.0, 25.0, 25.0],
        "n_cells": [1, 1, 1],
        "strut_diameter_mm": 2.4,
        "strut_segments": 12,
        "junction_node_scale": 1.18,
        "gradient_distribution": "uniform",
        "egg_cavity": {"shape": "sphere", "sphere_diameter_mm": 0.0, "center_mm": [12.5, 12.5, 12.5]},
        "egg_insertion_opening": {"mode": "none"},
        "top_plate_thickness_mm": 0.0,
        "bottom_plate_thickness_mm": 0.0,
        "outer_boundary_frame": True,
        "prune_dangling_struts": False,
    }
    ug = build_octet_graph(unit_cfg)
    py_fric = run_beam_compression_fea(
        ug, E_mpa=E_mpa, poisson=poisson, sigma_yield_comp_mpa=58.0, sigma_tensile_z_mpa=30.0,
        cube_size_mm=(25.0, 25.0, 25.0), applied_disp_mm=-0.25, platen_friction="frictionless",
    )
    py_bond = run_beam_compression_fea(
        ug, E_mpa=E_mpa, poisson=poisson, sigma_yield_comp_mpa=58.0, sigma_tensile_z_mpa=30.0,
        cube_size_mm=(25.0, 25.0, 25.0), applied_disp_mm=-0.25, platen_friction="bonded",
    )
    ccx_u = run_calculix_beam_fea(
        ug, work_dir=work_dir, job_name="audit_unit_B32", E_mpa=E_mpa, poisson=poisson,
        cube_size_mm=(25.0, 25.0, 25.0), applied_disp_mm=-0.25,
    )

    return {
        "cantilever_L_mm": round(L_cant, 4),
        "cantilever_analytical_EB_stiffness_N_per_mm": round(k_eb, 3),
        "cantilever_ccx_B32_stiffness_N_per_mm": round(abs(rf_cant), 3),
        "cantilever_ratio_ccx_over_EB": round(abs(rf_cant) / k_eb, 4),
        "unit_cell_nodes": int(len(ug.nodes)),
        "unit_cell_struts": int(len(ug.edges)),
        "unit_cell_python_fric_N_per_mm": py_fric["effective_stiffness_n_per_mm"],
        "unit_cell_python_bond_N_per_mm": py_bond["effective_stiffness_n_per_mm"],
        "unit_cell_ccx_B32_N_per_mm": ccx_u["effective_stiffness_n_per_mm"],
    }


def audit_calculix_beam_buckling(graph: LatticeGraph, E_mpa: float, poisson: float) -> dict:
    """Run CalculiX *BUCKLE on the B32 OCT-BASE-001 model to audit Python global eigenvalue buckling."""
    work_dir = PROJECT_ROOT / "simulations" / "compression" / "audit"
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()
    job = "audit_OCT_B32_buckle"

    bot_nodes = [i + 1 for i, p in enumerate(graph.nodes) if p[2] <= 1e-4]
    top_nodes = [i + 1 for i, p in enumerate(graph.nodes) if abs(p[2] - 100.0) <= 1e-4]
    d_nom = 2.0 * float(np.mean(graph.radii))

    el_nonvert, el_vert = [], []
    for e_idx, (u, v) in enumerate(graph.edges):
        vec = graph.nodes[v] - graph.nodes[u]
        vec /= np.linalg.norm(vec)
        if abs(vec[2]) > 0.92:
            el_vert.append(e_idx + 1)
        else:
            el_nonvert.append(e_idx + 1)

    all_coords = list(graph.nodes)
    mid_map = {}
    for eid in range(1, len(graph.edges) + 1):
        u, v = graph.edges[eid - 1]
        all_coords.append(0.5 * (graph.nodes[u] + graph.nodes[v]))
        mid_map[eid] = len(all_coords)

    b0 = bot_nodes[0]
    b1 = max(bot_nodes, key=lambda nid: abs(graph.nodes[nid - 1, 0] - graph.nodes[b0 - 1, 0]))

    # Apply uniform -1000 N total load distributed evenly across top nodes for *BUCKLE
    f_per_top = -1000.0 / len(top_nodes)
    lines = ["*HEADING", "CalculiX B32 Buckling Audit", "*NODE"]
    for idx, pt in enumerate(all_coords, start=1):
        lines.append(f"{idx}, {pt[0]:.6f}, {pt[1]:.6f}, {pt[2]:.6f}")
    if el_nonvert:
        lines.append("*ELEMENT, TYPE=B32, ELSET=E_DIAG")
        for eid in el_nonvert:
            u, v = graph.edges[eid - 1]
            lines.append(f"{eid}, {u+1}, {mid_map[eid]}, {v+1}")
    if el_vert:
        lines.append("*ELEMENT, TYPE=B32, ELSET=E_VERT")
        for eid in el_vert:
            u, v = graph.edges[eid - 1]
            lines.append(f"{eid}, {u+1}, {mid_map[eid]}, {v+1}")
    lines.append("*NSET, NSET=BOT")
    for k in range(0, len(bot_nodes), 12):
        lines.append(", ".join(str(n) for n in bot_nodes[k : k + 12]))
    lines.append("*MATERIAL, NAME=MAT")
    lines.append("*ELASTIC")
    lines.append(f"{E_mpa:.3f}, {poisson:.4f}")
    if el_nonvert:
        lines.extend(["*BEAM SECTION, ELSET=E_DIAG, MATERIAL=MAT, SECTION=CIRC", f"{d_nom:.5f}, {d_nom:.5f}", "0.0, 0.0, 1.0"])
    if el_vert:
        lines.extend(["*BEAM SECTION, ELSET=E_VERT, MATERIAL=MAT, SECTION=CIRC", f"{d_nom:.5f}, {d_nom:.5f}", "1.0, 0.0, 0.0"])
    lines.extend(["*STEP", "*BUCKLE", "4", "*BOUNDARY", "BOT, 3, 3, 0.0", f"{b0}, 1, 2, 0.0", f"{b1}, 2, 2, 0.0", "*CLOAD"])
    for nid in top_nodes:
        lines.append(f"{nid}, 3, {f_per_top:.6f}")
    lines.append("*END STEP")

    (work_dir / f"{job}.inp").write_text("\n".join(lines) + "\n", encoding="utf-8")
    proc = subprocess.run([ccx_exe, "-i", job], cwd=str(work_dir), env=_ccx_env(), capture_output=True, text=True, timeout=180)
    if proc.returncode != 0:
        return {"error": proc.stdout[-500:] + proc.stderr[-500:]}
    factors = _parse_ccx_buckle_factors(work_dir / f"{job}.dat")
    return {
        "ref_total_load_N": 1000.0,
        "ccx_B32_1elem_cload_buckling_factors": factors,
        "ccx_B32_1elem_cload_critical_N": round(1000.0 * factors[0], 2) if factors else None,
        "python_1elem_per_strut_buckle_N": run_beam_compression_fea(graph, E_mpa, poisson, 58.0, 30.0)["load_global_eigen_buckle_n"],
        "python_2elem_per_strut_buckle_N": _subdivide_and_buckle(graph, E_mpa, poisson, 2),
        "python_3elem_per_strut_buckle_N": _subdivide_and_buckle(graph, E_mpa, poisson, 3),
    }


def _subdivide_and_buckle(graph: LatticeGraph, E_mpa: float, poisson: float, n_sub: int) -> float | None:
    nodes = list(graph.nodes)
    tags = list(graph.node_tags)
    edges, radii = [], []
    for (u, v), r in zip(graph.edges, graph.radii):
        prev = u
        for s in range(1, n_sub):
            t = s / n_sub
            pt = (1.0 - t) * graph.nodes[u] + t * graph.nodes[v]
            idx = len(nodes)
            nodes.append(pt)
            tags.append("interior")
            edges.append([prev, idx])
            radii.append(r)
            prev = idx
        edges.append([prev, v])
        radii.append(r)
    g_sub = LatticeGraph(np.array(nodes), np.array(edges), np.array(radii), tags)
    res = run_beam_compression_fea(g_sub, E_mpa, poisson, 58.0, 30.0)
    return res["load_global_eigen_buckle_n"]


def audit_full_vs_quarter_symmetry(graph: LatticeGraph, cfg: dict, E_mpa: float, poisson: float) -> dict:
    """Verify full-cube C3D8I (1.6667 mm) vs 1/4-symmetry C3D8I (1.6667 mm) load scaling."""
    import meshio
    from scipy import ndimage

    work_dir = PROJECT_ROOT / "simulations" / "compression" / "audit"
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()
    pitch = 50.0 / 30.0  # 60x60x60 full vs 30x30x60 quarter -> exact divisor of 50 and 100, fits under Windows Spooles limit!

    q_res = run_calculix_quarter_hex_fea(
        graph=graph, cfg=cfg, work_dir=work_dir,
        mesh_out_path=PROJECT_ROOT / "meshes" / "audit_q_167.vtu",
        job_name="audit_q_167", E_mpa=E_mpa, poisson=poisson,
        sigma_yield_comp_mpa=58.0, pitch_mm=pitch, element_type="C3D8I",
    )

    # Now build FULL 100x100x100 grid at exact same pitch = 1.6667 mm
    nx = ny = nz = 60
    dx = dy = dz = pitch
    xs = (np.arange(nx) + 0.5) * dx
    ys = (np.arange(ny) + 0.5) * dy
    zs = (np.arange(nz) + 0.5) * dz
    GX, GY = np.meshgrid(xs, ys, indexing="ij")
    node_r = 0.5 * float(cfg["strut_diameter_mm"]) * float(cfg.get("junction_node_scale", 1.18))
    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav2 = (0.5 * float(cav["sphere_diameter_mm"])) ** 2
    r_open2 = (0.5 * float(cfg["egg_insertion_opening"]["opening_diameter_mm"])) ** 2
    bot_t = float(cfg["bottom_plate_thickness_mm"])
    top_t = float(cfg["top_plate_thickness_mm"])
    bot_hole_r2 = (0.5 * min(38.0, float(cfg["plate_inner_hole_diameter_mm"]))) ** 2
    top_hole_r2 = (0.5 * float(cfg["plate_inner_hole_diameter_mm"])) ** 2

    occ = np.zeros((nx, ny, nz), dtype=bool)
    r_xy2 = (GX - cx) ** 2 + (GY - cy) ** 2
    for k, z in enumerate(zs):
        sl = np.zeros((nx, ny), dtype=bool)
        if z <= bot_t:
            sl |= r_xy2 >= bot_hole_r2
        if z >= 100.0 - top_t:
            sl |= r_xy2 >= top_hole_r2
        for (u, v), r in zip(graph.edges, graph.radii):
            p1, p2 = graph.nodes[u], graph.nodes[v]
            if z < min(p1[2], p2[2]) - r - 0.5 or z > max(p1[2], p2[2]) + r + 0.5:
                continue
            ab = p2 - p1
            ab2 = float(np.dot(ab, ab))
            t = np.clip(((GX - p1[0]) * ab[0] + (GY - p1[1]) * ab[1] + (z - p1[2]) * ab[2]) / ab2, 0.0, 1.0)
            dd2 = (GX - (p1[0] + t * ab[0])) ** 2 + (GY - (p1[1] + t * ab[1])) ** 2 + (z - (p1[2] + t * ab[2])) ** 2
            sl |= dd2 <= (r * r)
        for pt in graph.nodes:
            if abs(z - pt[2]) <= node_r + 0.1:
                sl |= ((GX - pt[0]) ** 2 + (GY - pt[1]) ** 2 + (z - pt[2]) ** 2) <= (node_r * node_r)
        sl &= (r_xy2 + (z - cz) ** 2) >= r_cav2
        if z >= cz:
            sl &= r_xy2 >= r_open2
        occ[:, :, k] = sl

    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        occ = labeled == int(np.argmax(sizes))

    ii, jj, kk = np.nonzero(occ)
    def cid(ix, iy, iz):
        return ix * ((ny + 1) * (nz + 1)) + iy * (nz + 1) + iz
    hex_raw = np.stack([
        cid(ii, jj, kk), cid(ii + 1, jj, kk), cid(ii + 1, jj + 1, kk), cid(ii, jj + 1, kk),
        cid(ii, jj, kk + 1), cid(ii + 1, jj, kk + 1), cid(ii + 1, jj + 1, kk + 1), cid(ii, jj + 1, kk + 1),
    ], axis=1)
    used = np.unique(hex_raw.ravel())
    remap = np.full((nx + 1) * (ny + 1) * (nz + 1), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    hex_conn = remap[hex_raw] + 1
    nix = used // ((ny + 1) * (nz + 1))
    rem = used % ((ny + 1) * (nz + 1))
    niy = rem // (nz + 1)
    niz = rem % (nz + 1)
    coords = np.column_stack([nix * dx, niy * dy, niz * dz])

    bot_nodes = (np.where(niz == 0)[0] + 1).tolist()
    top_nodes = (np.where(niz == nz)[0] + 1).tolist()
    b0 = bot_nodes[0]
    b1 = max(bot_nodes, key=lambda nid: abs(coords[nid - 1, 0] - coords[b0 - 1, 0]))

    job = "audit_full_167"
    with (work_dir / f"{job}.inp").open("w", encoding="utf-8") as f:
        f.write("*HEADING\nFull-Cube C3D8I Symmetry Verification\n*NODE\n")
        for idx, pt in enumerate(coords, start=1):
            f.write(f"{idx}, {pt[0]:.4f}, {pt[1]:.4f}, {pt[2]:.4f}\n")
        f.write("*ELEMENT, TYPE=C3D8I, ELSET=EALL\n")
        for eid, h in enumerate(hex_conn, start=1):
            f.write(f"{eid}, {h[0]}, {h[1]}, {h[2]}, {h[3]}, {h[4]}, {h[5]}, {h[6]}, {h[7]}\n")
        for name, nl in [("BOT", bot_nodes), ("TOP", top_nodes)]:
            f.write(f"*NSET, NSET={name}\n")
            for k in range(0, len(nl), 12):
                f.write(", ".join(str(n) for n in nl[k : k + 12]) + "\n")
        f.write(f"*MATERIAL, NAME=MAT\n*ELASTIC\n{E_mpa:.3f}, {poisson:.4f}\n*SOLID SECTION, ELSET=EALL, MATERIAL=MAT\n")
        f.write(f"*STEP\n*STATIC\n*BOUNDARY\nBOT, 3, 3, 0.0\n{b0}, 1, 2, 0.0\n{b1}, 2, 2, 0.0\nTOP, 3, 3, -1.0\n")
        f.write("*NODE PRINT, NSET=TOP, TOTALS=ONLY\nRF\n*END STEP\n")

    t0 = time.perf_counter()
    subprocess.run([ccx_exe, "-i", job], cwd=str(work_dir), env=_ccx_env(), check=True, capture_output=True, timeout=240)
    rf3_full, _ = _parse_ccx_dat_reaction(work_dir / f"{job}.dat")
    return {
        "pitch_mm": pitch,
        "quarter_hex_elements": q_res["n_hex_elements_quarter"],
        "full_hex_elements": int(len(ii)),
        "quarter_times_4_N": q_res["full_cube_reaction_force_n"],
        "actual_full_cube_N": round(abs(rf3_full), 3),
        "symmetry_error_pct": round(100.0 * abs(abs(rf3_full) - q_res["full_cube_reaction_force_n"]) / abs(rf3_full), 4),
        "full_solve_time_s": round(time.perf_counter() - t0, 2),
    }


def audit_consistent_mesh_convergence(graph: LatticeGraph, cfg: dict, E_mpa: float, poisson: float) -> list[dict]:
    """Consistent element-type mesh convergence for C3D8I (1.25, 1.00, 0.8065 mm) and C3D8 (1.25, 1.00, 0.8065, 0.625 mm)."""
    work_dir = PROJECT_ROOT / "simulations" / "compression" / "audit"
    rows = []
    # Note exact divisors of 50.0 / 100.0 for zero boundary bias
    for etype, pitches in [("C3D8I", [50.0 / 30.0, 1.25, 1.00, 50.0 / 62.0]), ("C3D8", [1.25, 1.00, 50.0 / 62.0, 0.625])]:
        for p in pitches:
            tag = f"{etype}_{str(round(p, 3)).replace('.', '')}"
            res = run_calculix_quarter_hex_fea(
                graph=graph, cfg=cfg, work_dir=work_dir,
                mesh_out_path=PROJECT_ROOT / "meshes" / f"audit_{tag}.vtu",
                job_name=f"audit_{tag}", E_mpa=E_mpa, poisson=poisson,
                sigma_yield_comp_mpa=58.0, pitch_mm=p, element_type=etype,
            )
            rows.append({
                "element_type": etype,
                "pitch_mm": res["pitch_mm"],
                "n_hex_quarter": res["n_hex_elements_quarter"],
                "meshed_vol_mm3": res["meshed_full_volume_mm3"],
                "vol_error_pct": round(100.0 * (res["meshed_full_volume_mm3"] - 109033.12) / 109033.12, 2),
                "reaction_N": res["full_cube_reaction_force_n"],
                "stiffness_normalized_to_cad_vol_N_per_mm": round(
                    res["full_cube_reaction_force_n"] * (109033.12 / res["meshed_full_volume_mm3"]), 2
                ),
                "p99_vm_mpa": res["p99_von_mises_mpa"],
                "max_vm_mpa": res["max_von_mises_mpa"],
                "solve_s": res["solve_time_s"],
            })
    return rows


def audit_cavity_deformation_and_plug(cfg: dict) -> dict:
    """Audit deformed cavity clearance from 3D C3D8I VTU and inspect plug geometry clearance."""
    import meshio
    import trimesh

    vtu_path = PROJECT_ROOT / "simulations" / "compression" / "OCT_BASE_001_hex_080.vtu"
    out = {}
    if vtu_path.exists():
        m = meshio.read(str(vtu_path))
        pts = np.asarray(m.points, dtype=np.float64)
        disp = np.asarray(m.point_data["displacement_mm"], dtype=np.float64)
        center = np.array(cfg["egg_cavity"]["center_mm"], dtype=np.float64)

        # Near-cavity shell nodes (within 40 mm of center)
        r_undeformed = np.linalg.norm(pts - center, axis=1)
        mask = r_undeformed < 40.0
        pts_c = pts[mask]
        disp_c = disp[mask]

        r_after_1mm = np.linalg.norm((pts_c + disp_c) - center, axis=1)
        min_r_undeformed = float(np.min(r_undeformed[mask]))
        min_r_1mm = float(np.min(r_after_1mm))
        max_inward_1mm = float(np.max(r_undeformed[mask] - r_after_1mm))

        # Check egg ellipsoid clearance (rx=22, ry=22, rz=28.5 mm) at 1 mm compression
        def ellip_ratio(p_arr: np.ndarray) -> np.ndarray:
            return ((p_arr[:, 0] - center[0]) / 22.0) ** 2 + ((p_arr[:, 1] - center[1]) / 22.0) ** 2 + (
                (p_arr[:, 2] - center[2]) / 28.5
            ) ** 2

        min_ellip_1mm = float(np.min(ellip_ratio(pts_c + disp_c)))
        out["cavity_3d_solid"] = {
            "min_undeformed_radius_mm": round(min_r_undeformed, 3),
            "min_deformed_radius_at_1mm_comp_mm": round(min_r_1mm, 3),
            "max_inward_radial_disp_at_1mm_comp_mm": round(max_inward_1mm, 4),
            "gauge_sphere_50_5mm_clearance_at_1mm_mm": round(min_r_1mm - 25.25, 3),
            "min_egg_ellipsoid_normalized_dist_at_1mm": round(min_ellip_1mm, 4),
            "egg_clearance_safe_at_1mm": bool(min_ellip_1mm > 1.0),
        }

    # Audit plug geometry & load path
    plug_stl = PROJECT_ROOT / "outputs" / "stl" / "baseline_octet_truss_plug.stl"
    if plug_stl.exists():
        tm_plug = trimesh.load(str(plug_stl))
        bmin, bmax = tm_plug.bounds
        outer_r = float(np.max(np.linalg.norm(tm_plug.vertices[:, :2] - 50.0, axis=1)))
        shaft_r = 0.5 * float(cfg["egg_insertion_opening"]["opening_diameter_mm"])
        # Check if plug has a flange > shaft_r to keep it from dropping through!
        out["plug_audit"] = {
            "plug_z_bounds_mm": [round(float(bmin[2]), 3), round(float(bmax[2]), 3)],
            "plug_outer_radius_mm": round(outer_r, 3),
            "shaft_radius_mm": round(shaft_r, 3),
            "radial_gap_mm": round(shaft_r - outer_r, 3),
            "has_seating_ledge_or_flange": bool(outer_r > shaft_r),
            "audit_finding": (
                "PASS: Plug seats on top lip"
                if outer_r > shaft_r
                else "DEFECT FOUND: Plug outer radius (25.75 mm) < shaft radius (26.00 mm) with NO seating shoulder/flange — would drop straight into cavity unless rested on egg or redesigned with bayonet/stepped flange!"
            ),
        }
    return out


def main() -> int:
    cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    mat = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"][cfg["material_id"]]
    npz = np.load(PROJECT_ROOT / "geometry" / f"{cfg['design_id']}_graph.npz", allow_pickle=False)
    graph = LatticeGraph(npz["nodes"], npz["edges"], npz["radii"], npz["node_tags"].tolist())

    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])

    print("[1/4] Auditing single cantilever & 1x1x1 octet unit cell (Python vs CalculiX B32)...")
    unit_audit = audit_cantilever_and_unit_cell(E_z, nu)
    print(json.dumps(unit_audit, indent=2))

    print("[2/4] Auditing CalculiX B32 global buckling vs Python frame buckling...")
    buckle_audit = audit_calculix_beam_buckling(graph, E_z, nu)
    print(json.dumps(buckle_audit, indent=2))

    print("[3/4] Auditing full-cube vs 1/4-symmetry C3D8I load scaling (1.25 mm)...")
    sym_audit = audit_full_vs_quarter_symmetry(graph, cfg, E_z, nu)
    print(json.dumps(sym_audit, indent=2))

    print("[4/5] Running consistent C3D8I & C3D8 mesh convergence...")
    conv_rows = audit_consistent_mesh_convergence(graph, cfg, E_z, nu)
    print(json.dumps(conv_rows, indent=2))

    print("[5/5] Auditing deformed egg-cavity clearance & top plug load transfer...")
    cav_plug_audit = audit_cavity_deformation_and_plug(cfg)
    print(json.dumps(cav_plug_audit, indent=2))

    report = {
        "unit_and_cantilever_audit": unit_audit,
        "buckling_audit": buckle_audit,
        "full_vs_quarter_symmetry_audit": sym_audit,
        "consistent_mesh_convergence": conv_rows,
        "cavity_and_plug_audit": cav_plug_audit,
    }
    out_path = PROJECT_ROOT / "simulations" / "compression" / "phase1_audit_results.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved audit report to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
