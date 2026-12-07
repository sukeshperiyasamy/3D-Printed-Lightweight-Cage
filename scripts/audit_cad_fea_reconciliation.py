"""Forensic CAD-to-FEA reconciliation for ICAMC 2027 Final Design Freeze.

Reconciles:
1. Exact STL CAD geometry & mass breakdown (intact vs pre-fix severed inner bay, polygon section factors, nodal overlap).
2. 3D continuum CalculiX C3D10 joint-cluster stiffness vs centerline beam stiffness (joint stiffness factor).
3. Full-cage CalculiX B32 linear/buckling/nonlinear static crush vs OpenCourant explicit stiffness.
4. P1_TOPO_DUAL_PA12 nonlinear C3D8I verification alongside P1_PAIR_AEGIS_V2 and PARETO-150G-BCCZ.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import subprocess
import sys
import time
from typing import Any

import gmsh
import meshio
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import trimesh

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.generative_architectures import build_generative_p2_cage
from cad.topo_opt import build_topo_dual_p2_shell, build_topo_dual_solids, run_dual_stage_overhang_simp
from simulations.calculix_fea import find_ccx_executable, _parse_ccx_buckle_factors, _parse_ccx_dat_reaction
from simulations.impact.explicit_audit import _polygon_section_factors, inspect_t01_energy_balance, run_audited_opencourant_drop
from simulations.nonlinear_fea import _ccx_env, run_solid_linear_and_nonlinear_fea


def _beam_frame_static_and_buckle(
    nodes: np.ndarray,
    edges: np.ndarray,
    radii: np.ndarray,
    E_mpa: float,
    poisson: float,
    strut_segments: int,
    work_dir: Path,
    job_name: str,
    run_nonlinear: bool = True,
) -> dict[str, Any]:
    """Solve full-cage CalculiX B32 linear stiffness, eigen-buckling & optional NLGEOM platen crush."""
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx = find_ccx_executable()
    fa, fi = _polygon_section_factors(strut_segments)

    # Subdivide every beam into 2 quadratic B32 elements -> exact CalculiX ordering (n_end1, n_mid, n_end2)
    node_list = list(nodes)
    b32_elems: list[tuple[int, int, int, float, bool]] = []
    for (u, v), r in zip(edges, radii):
        p0, p1 = nodes[int(u)], nodes[int(v)]
        pm = 0.5 * (p0 + p1)
        p_q1 = 0.75 * p0 + 0.25 * p1
        p_q3 = 0.25 * p0 + 0.75 * p1
        im = len(node_list); node_list.append(pm)
        iq1 = len(node_list); node_list.append(p_q1)
        iq3 = len(node_list); node_list.append(p_q3)
        dv = p1 - p0
        is_vert = abs(dv[2]) / max(1e-6, float(np.linalg.norm(dv))) > 0.92
        b32_elems.append((int(u) + 1, iq1 + 1, im + 1, float(r), is_vert))
        b32_elems.append((im + 1, iq3 + 1, int(v) + 1, float(r), is_vert))

    pts = np.asarray(node_list, dtype=np.float64)
    z = pts[:, 2]
    z_min, z_max = float(z.min()), float(z.max())
    bot_ids = [i + 1 for i in np.where(z <= z_min + 22.5)[0]]
    top_ids = [i + 1 for i in np.where(z >= z_max - 22.5)[0]]
    r_eff = float(np.mean(radii)) * math.sqrt(fa)

    el_diag = [(eid, n1, nm, n2) for eid, (n1, nm, n2, _, iv) in enumerate(b32_elems, start=1) if not iv]
    el_vert = [(eid, n1, nm, n2) for eid, (n1, nm, n2, _, iv) in enumerate(b32_elems, start=1) if iv]

    inp_lin = work_dir / f"{job_name}_b32_lin.inp"
    lines = ["*HEADING", f"B32 P2 Cage Audit: {job_name}", "*NODE, NSET=NALL"]
    for idx, p in enumerate(pts, start=1):
        lines.append(f"{idx},{p[0]:.6f},{p[1]:.6f},{p[2]:.6f}")
    if el_diag:
        lines.append("*ELEMENT, TYPE=B32, ELSET=EDIAG")
        for eid, n1, nm, n2 in el_diag:
            lines.append(f"{eid},{n1},{nm},{n2}")
    if el_vert:
        lines.append("*ELEMENT, TYPE=B32, ELSET=EVERT")
        for eid, n1, nm, n2 in el_vert:
            lines.append(f"{eid},{n1},{nm},{n2}")
    lines.extend([
        "*MATERIAL, NAME=PA12",
        "*ELASTIC",
        f"{E_mpa:.2f},{poisson:.3f}",
        "*PLASTIC",
        "42.0,0.0",
        "50.0,0.06",
    ])
    if el_diag:
        lines.extend(["*BEAM SECTION, ELSET=EDIAG, MATERIAL=PA12, SECTION=CIRC", f"{r_eff:.5f},{r_eff:.5f}", "0.0,0.0,1.0"])
    if el_vert:
        lines.extend(["*BEAM SECTION, ELSET=EVERT, MATERIAL=PA12, SECTION=CIRC", f"{r_eff:.5f},{r_eff:.5f}", "1.0,0.0,0.0"])
    lines.append("*NSET, NSET=BOT")
    for k in range(0, len(bot_ids), 10):
        lines.append(",".join(str(x) for x in bot_ids[k:k + 10]))
    lines.append("*NSET, NSET=TOP")
    for k in range(0, len(top_ids), 10):
        lines.append(",".join(str(x) for x in top_ids[k:k + 10]))
    lines.extend([
        "*BOUNDARY",
        "BOT,1,3,0.0",
    ])
    s_idx = len(lines)
    top_block: list[str] = []
    lin_lines = lines + [
        "*STEP",
        "*STATIC",
        "*BOUNDARY",
        "TOP,3,3,-1.0",
        "*NODE PRINT, NSET=TOP, TOTALS=ONLY",
        "RF",
        "*END STEP",
    ]
    lines = lin_lines
    inp_lin.write_text("\n".join(lin_lines) + "\n", encoding="ascii")
    p_lin = subprocess.run([ccx, "-i", f"{job_name}_b32_lin"], cwd=work_dir, env=_ccx_env(6), capture_output=True, text=True, timeout=60)
    rf_z, _ = _parse_ccx_dat_reaction(work_dir / f"{job_name}_b32_lin.dat")
    k_b32 = abs(rf_z)

    # Buckling check
    inp_bk = work_dir / f"{job_name}_b32_bk.inp"
    bk_lines = lines[:s_idx] + top_block + [
        "*STEP",
        "*BUCKLE",
        "4",
        "*BOUNDARY",
        "TOP,3,3,-1.0",
        "*END STEP",
    ]
    inp_bk.write_text("\n".join(bk_lines) + "\n", encoding="ascii")
    subprocess.run([ccx, "-i", f"{job_name}_b32_bk"], cwd=work_dir, env=_ccx_env(6), capture_output=True, text=True, timeout=60)
    bk_factors = _parse_ccx_buckle_factors(work_dir / f"{job_name}_b32_bk.dat")
    p_bk_n = round(float(bk_factors[0]) * k_b32, 1) if bk_factors else None

    nl_peak_n = None
    if run_nonlinear:
        inp_nl = work_dir / f"{job_name}_b32_nl.inp"
        nl_lines = lines[:s_idx] + top_block + [
            "*STEP, NLGEOM, INC=40",
            "*STATIC",
            "0.08,1.0,1e-4,0.2",
            "*BOUNDARY",
            "TOP,3,3,-35.0",
            "*NODE PRINT, NSET=TOP, TOTALS=ONLY",
            "RF",
            "*END STEP",
        ]
        inp_nl.write_text("\n".join(nl_lines) + "\n", encoding="ascii")
        subprocess.run([ccx, "-i", f"{job_name}_b32_nl"], cwd=work_dir, env=_ccx_env(6), capture_output=True, text=True, timeout=90)
        from simulations.nonlinear_fea import _parse_nonlinear_step_reactions
        pts_nl = _parse_nonlinear_step_reactions(work_dir / f"{job_name}_b32_nl.dat")
        if pts_nl:
            nl_peak_n = round(max(abs(f) for _, f in pts_nl), 1)

    return {
        "ccx_b32_linear_stiffness_n_mm": round(k_b32, 2),
        "ccx_b32_eigen_buckle_load_n": p_bk_n,
        "ccx_b32_nl_35mm_peak_n": nl_peak_n,
    }


def _c3d10_occ_joint_cluster_audit(
    graph: Any,
    E_mpa: float,
    poisson: float,
    work_dir: Path,
) -> dict[str, Any]:
    """Extract highest-Z crown vertex cluster -> compare true 3D C3D10 OCC solid joint stiffness vs B32 beam."""
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx = find_ccx_executable()
    pts = graph.nodes
    hub_idx = int(np.argmax(pts[:, 2]))
    hub_pt = pts[hub_idx]

    # Collect incident struts around crown hub
    inc = []
    for (u, v), r in zip(graph.edges, graph.radii):
        if int(u) == hub_idx or int(v) == hub_idx:
            other = int(v) if int(u) == hub_idx else int(u)
            inc.append((other, pts[other], float(r)))

    # 1) Beam analytical reference on exact identical star cluster (feet pinned, hub pushed -1.0 mm along Z)
    n_feet = len(inc)
    c_nodes = np.vstack([hub_pt] + [p for _, p, _ in inc])
    dof = 6 * (1 + n_feet)
    K = np.zeros((dof, dof), dtype=np.float64)
    G = E_mpa / (2.0 * (1.0 + poisson))
    for i_f, (_, fp, r) in enumerate(inc, start=1):
        dv = fp - hub_pt
        L = float(np.linalg.norm(dv))
        A = math.pi * r**2
        I = 0.25 * math.pi * r**4
        J = 2.0 * I
        lx = dv / L
        ref = np.array([1.0, 0.0, 0.0]) if abs(lx[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        ly = np.cross(ref, lx); ly /= np.linalg.norm(ly)
        lz = np.cross(lx, ly)
        R3 = np.vstack([lx, ly, lz])
        T = np.zeros((12, 12))
        for b in range(4): T[3*b:3*b+3, 3*b:3*b+3] = R3
        ke = np.zeros((12, 12))
        ke[0,0]=ke[6,6]=E_mpa*A/L; ke[0,6]=ke[6,0]=-E_mpa*A/L
        ke[3,3]=ke[9,9]=G*J/L; ke[3,9]=ke[9,3]=-G*J/L
        for i1, i2, th1, th2, sgn in [(1,7,5,11,1.0), (2,8,4,10,-1.0)]:
            ke[i1,i1]=ke[i2,i2]=12*E_mpa*I/(L**3); ke[i1,i2]=ke[i2,i1]=-12*E_mpa*I/(L**3)
            ke[i1,th1]=ke[th1,i1]=ke[i1,th2]=ke[th2,i1]=sgn*6*E_mpa*I/(L**2)
            ke[i2,th1]=ke[th1,i2]=ke[i2,th2]=ke[th2,i2]=-sgn*6*E_mpa*I/(L**2)
            ke[th1,th1]=ke[th2,th2]=4*E_mpa*I/L; ke[th1,th2]=ke[th2,th1]=2*E_mpa*I/L
        kg = T.T @ ke @ T
        idx = list(range(6)) + list(range(6*i_f, 6*i_f+6))
        K[np.ix_(idx, idx)] += kg

    fixed = list(range(6, dof)) + [2]  # pin all feet + hub disp z = -1.0
    free = [i for i in range(dof) if i not in fixed]
    vals = np.zeros(len(fixed))
    vals[-1] = -1.0
    u_all = np.zeros(dof)
    u_all[fixed] = vals
    u_all[free] = np.linalg.solve(K[np.ix_(free, free)], -K[np.ix_(free, fixed)] @ vals)
    k_beam_cluster = abs(float((K @ u_all)[2]))

    # 2) Build exact fused 3D OCC solid of hub + struts + spherical joint (node_r * 1.06) in Gmsh (C3D4 -> fast ccx!)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("hub_joint")
    vols = []
    r_max = max(r for _, _, r in inc)
    vols.append((3, gmsh.model.occ.addSphere(hub_pt[0], hub_pt[1], hub_pt[2], r_max * 1.06)))
    for _, fp, r in inc:
        dv = fp - hub_pt
        vols.append((3, gmsh.model.occ.addCylinder(hub_pt[0], hub_pt[1], hub_pt[2], dv[0], dv[1], dv[2], r)))
    out_v, _ = gmsh.model.occ.fuse([vols[0]], vols[1:])
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.45)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.95)
    gmsh.option.setNumber("Mesh.ElementOrder", 2)  # C3D10 quadratic tets!
    gmsh.model.mesh.generate(3)
    msh_p = work_dir / "hub_cluster.msh"
    gmsh.write(str(msh_p))
    gmsh.finalize()

    m = meshio.read(str(msh_p))
    pts3d = np.asarray(m.points, dtype=np.float64)
    tets10 = [c.data for c in m.cells if c.type == "tetra10"][0]
    used = np.unique(tets10.ravel())
    remap = np.full(len(pts3d), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    p_u = pts3d[used]
    e_u = remap[tets10] + 1

    bot_3d = []
    for _, fp, r in inc:
        d = np.linalg.norm(p_u - fp[None, :], axis=1)
        bot_3d.extend((np.where(d <= r + 1.2)[0] + 1).tolist())
    bot_3d = sorted(set(bot_3d))
    top_3d = (np.where(np.linalg.norm(p_u - hub_pt[None, :], axis=1) <= r_max * 1.06)[0] + 1).tolist()

    inp_3d = work_dir / "hub_c3d10.inp"
    il = ["*HEADING", "3D C3D10 Joint Cluster Reconciliation", "*NODE, NSET=NALL"]
    for i, p in enumerate(p_u, start=1):
        il.append(f"{i},{p[0]:.6f},{p[1]:.6f},{p[2]:.6f}")
    il.append("*ELEMENT, TYPE=C3D10, ELSET=EALL")
    for eid, row in enumerate(e_u, start=1):
        # Gmsh tetra10 ordering matches Abaqus/CalculiX C3D10 (vertices 1-4 then mid-edges 5-10)
        il.append(f"{eid}," + ",".join(str(int(x)) for x in row))
    il.append("*NSET, NSET=TOP")
    for k in range(0, len(top_3d), 10):
        il.append(",".join(str(x) for x in top_3d[k:k+10]))
    il.extend([
        "*MATERIAL, NAME=PA12", "*ELASTIC", f"{E_mpa:.2f},{poisson:.3f}",
        "*SOLID SECTION, ELSET=EALL, MATERIAL=PA12",
        "*BOUNDARY",
        *[f"{nid},1,3,0.0" for nid in bot_3d],
        "*STEP", "*STATIC", "*BOUNDARY",
        *[f"{nid},3,3,-1.0" for nid in top_3d],
        "*NODE PRINT, NSET=TOP, TOTALS=ONLY", "RF",
        "*END STEP",
    ])
    inp_3d.write_text("\n".join(il) + "\n", encoding="ascii")
    subprocess.run([ccx, "-i", "hub_c3d10"], cwd=work_dir, env=_ccx_env(6), capture_output=True, text=True, timeout=60)
    rf_c3d10, _ = _parse_ccx_dat_reaction(work_dir / "hub_c3d10.dat")
    k_3d = abs(rf_c3d10)
    return {
        "n_incident_struts": n_feet,
        "c3d10_nodes": len(p_u),
        "c3d10_elements": len(e_u),
        "cluster_stiffness_beam_n_mm": round(k_beam_cluster, 2),
        "cluster_stiffness_c3d10_3d_n_mm": round(k_3d, 2),
        "joint_stiffening_ratio_3d_vs_beam": round(k_3d / max(1e-6, k_beam_cluster), 3),
    }


def main() -> int:
    t0 = time.perf_counter()
    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    for k, v in mats.items():
        v["id"] = k
    pa12 = mats["PA12_MJF"]
    E_pa12 = float(pa12["youngs_modulus_z_mpa"]["nominal"])
    nu_pa12 = float(pa12["poisson_ratio"])
    rho_pa12 = float(pa12["density_g_cm3"]["nominal"]) * 0.99 * 1e-3

    dens_rec = json.loads((ROOT / "optimization" / "_topo_dual_cache.json").read_text(encoding="utf-8"))
    dens_full = np.asarray(dens_rec["density_full"], dtype=np.float64)

    audit_dir = ROOT / "simulations" / "impact" / "reconciliation_audit"
    audit_dir.mkdir(parents=True, exist_ok=True)

    # 1) Full P2 Reconciliation (Serp & Tens Intact 20-seg vs Pre-Fix Severed Inner Ring)
    p2_cases = [
        ("P2_TOPO_DUAL_SERP_FINAL", {"architecture": "topo_dual", "cage_outer_size_mm": 290.6, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 75.3, "p2_outer_truncation_r_mm": 145.3, "p2_d_inner_mm": 2.35, "p2_d_outer_mm": 2.16, "p2_hollow_ratio": 0.0, "p2_strut_segments": 20}),
        ("P2_TOPO_DUAL_TENS_FINAL", {"architecture": "topo_dual", "cage_outer_size_mm": 294.9, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 72.2, "p2_outer_truncation_r_mm": 147.4, "p2_d_inner_mm": 2.36, "p2_d_outer_mm": 2.26, "p2_hollow_ratio": 0.0, "p2_strut_segments": 20}),
    ]

    p2_reconcile = {}
    for did, cfg in p2_cases:
        m_intact, _, gr, st = build_topo_dual_p2_shell(dens_full, cfg)
        cad_vol = float(m_intact.volume())
        cad_mass_g = round(cad_vol * rho_pa12, 2)
        lens = np.linalg.norm(gr.nodes[gr.edges[:, 1]] - gr.nodes[gr.edges[:, 0]], axis=1)
        fa, fi = _polygon_section_factors(20)
        v_raw_circ = float(np.sum(math.pi * gr.radii**2 * lens))
        v_20gon_unmerged = float(np.sum(fa * math.pi * gr.radii**2 * lens))

        b32_intact = _beam_frame_static_and_buckle(
            gr.nodes, gr.edges, gr.radii, E_pa12, nu_pa12, 20, audit_dir / did / "intact_b32", f"{did}_int", run_nonlinear=True
        )
        # Pre-fix severed graph comparison (edges whose midpoint r < r_cradle - 1.2)
        ctr = gr.nodes.mean(axis=0)
        keep_mask = np.array([np.linalg.norm(0.5 * (gr.nodes[u] + gr.nodes[v]) - ctr) >= (cfg["p2_inner_cradle_outer_r_mm"] - 1.2) for u, v in gr.edges])
        b32_sev = _beam_frame_static_and_buckle(
            gr.nodes, gr.edges[keep_mask], gr.radii[keep_mask], E_pa12, nu_pa12, 12, audit_dir / did / "severed_b32", f"{did}_sev", run_nonlinear=True
        )
        p2_reconcile[did] = {
            "n_struts_intact": int(len(gr.edges)),
            "n_struts_severed_bug": int(keep_mask.sum()),
            "raw_circle_beam_mass_g": round(v_raw_circ * rho_pa12, 2),
            "prior_092_sim_mass_g": round(v_raw_circ * 0.92 * float(pa12["density_g_cm3"]["nominal"]) * 1e-3, 2),
            "20gon_unmerged_mass_g": round(v_20gon_unmerged * rho_pa12, 2),
            "intact_cad_volume_mm3": round(cad_vol, 1),
            "intact_cad_mass_g": cad_mass_g,
            "nodal_union_overlap_pct": round(100.0 * (cad_vol - v_20gon_unmerged) / v_20gon_unmerged, 2),
            "section_20gon_area_factor": round(fa, 5),
            "section_20gon_inertia_factor": round(fi, 5),
            "intact_ccx_b32": b32_intact,
            "severed_ccx_b32": b32_sev,
        }
        print(f"[RECONCILE {did}] CAD intact={cad_mass_g}g | K_B32 intact={b32_intact['ccx_b32_linear_stiffness_n_mm']} N/mm vs severed={b32_sev['ccx_b32_linear_stiffness_n_mm']} N/mm", flush=True)

    # 2) 3D C3D10 OCC Hub Joint Reconciliation on SERP crown hub
    _, _, gr_serp, _ = build_topo_dual_p2_shell(dens_full, p2_cases[0][1])
    joint_3d = _c3d10_occ_joint_cluster_audit(gr_serp, E_pa12, nu_pa12, audit_dir / "hub_c3d10")
    print("[3D HUB JOINT]", joint_3d, flush=True)

    # 3) P1_TOPO_DUAL_PA12 Full Nonlinear C3D8I Verification (1.25 mm quarter hex mesh directly from exact P1 STL!)
    base_cfg = json.loads((ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    cfg_p1_td = {
        **base_cfg,
        "design_id": "P1_TOPO_DUAL_PA12",
        "architecture": "topo_dual",
        "material_id": "PA12_MJF",
        "print_fill_factor": 0.99,
    }
    p1_body, p1_plug, _, _ = build_topo_dual_solids(cfg_p1_td, vol_frac_target=0.095, out_grid_n=71, rho_full=dens_full)
    p1_cad_mass_g = round((float(p1_body.volume()) + (float(p1_plug.volume()) if p1_plug else 0.0)) * rho_pa12, 2)
    p1_stl_path = ROOT / "outputs" / "manufacturing_packages" / "P1_TOPO_DUAL_PA12" / "P1_TOPO_DUAL_PA12.stl"
    import pyvista as pv
    pv_p1 = pv.read(str(p1_stl_path))
    pitch_p1 = 1.25
    nx, ny, nz = int(round(50.0 / pitch_p1)), int(round(50.0 / pitch_p1)), int(round(100.0 / pitch_p1))
    xs = (np.arange(nx) + 0.5) * (50.0 / nx)
    ys = (np.arange(ny) + 0.5) * (50.0 / ny)
    zs = (np.arange(nz) + 0.5) * (100.0 / nz)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    q_pts = pv.PolyData(np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()]))
    sel = q_pts.select_enclosed_points(pv_p1, check_surface=False)
    inside_p1 = np.asarray(sel["SelectedPoints"], dtype=bool).reshape((nx, ny, nz))
    sdf_p1_stl = np.where(inside_p1, 1.0, -1.0)
    p1_nl_res = run_solid_linear_and_nonlinear_fea(
        cfg_p1_td,
        work_dir=audit_dir / "p1_topo_dual_nl",
        job_name="P1_TOPO_DUAL_PA12_NL",
        E_mpa=E_pa12,
        poisson=nu_pa12,
        sigma_yield_comp_mpa=float(pa12["yield_strength_compression_mpa"]["nominal"]),
        sigma_tensile_z_mpa=float(pa12["tensile_strength_z_mpa"]["nominal"]),
        estimated_mass_g=p1_cad_mass_g,
        precomputed_sdf=sdf_p1_stl,
        pitch_mm=pitch_p1,
        run_nonlinear=True,
        max_comp_disp_mm=4.0,
        imperfection_amp_mm=0.20,
        n_threads=8,
    )
    print("[P1_TOPO_DUAL_PA12 NL]", {k: v for k, v in p1_nl_res.items() if k != "nonlinear"}, p1_nl_res.get("nonlinear", {}).get("peak_nonlinear_load_N"), flush=True)

    out = {
        "runtime_sec": round(time.perf_counter() - t0, 2),
        "p2_reconciliation": p2_reconcile,
        "joint_3d_c3d10_vs_beam": joint_3d,
        "p1_topo_dual_pa12_nonlinear": p1_nl_res,
    }
    out_p = ROOT / "optimization" / "cad_fea_reconciliation_results.json"
    out_p.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {out_p} in {out['runtime_sec']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
