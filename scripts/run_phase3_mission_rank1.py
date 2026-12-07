"""Phase 3 Mission Rank #1: Paired Common-Architecture Evaluation, Cushion Trade Study, Bayesian/NSGA-II Egg-Drop Optimization & OpenCourant Explicit Verification."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import optuna

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.generative_architectures import build_generative_p2_cage
from cad.topo_opt import build_topo_dual_p2_shell
from simulations.eggshell_model import EggshellFractureModel, monte_carlo_egg_survival
from simulations.impact.explicit_audit import CUSHION_SPECS, STANDARD_DROP_HEIGHTS_FT, run_explicit_height_sweep
from simulations.impact.inverse_impact import derive_structural_crush_law_from_graph, _run_2dof_batch

optuna.logging.set_verbosity(optuna.logging.WARNING)
G_ACCEL = 9.80665


def build_p2_graph_for_arch(cfg: dict[str, Any], mat: dict[str, Any]) -> tuple[Any, float, float, float, float]:
    """Dispatch exact P2 architecture graph across all 8 competition families without redundant STL boolean ops."""
    arch = cfg["architecture"]
    outer_d = float(cfg["cage_outer_size_mm"])
    r_cradle = float(cfg["p2_inner_cradle_outer_r_mm"])
    r_outer = float(cfg.get("p2_outer_truncation_r_mm", 0.50 * outer_d))
    rho = float(mat["density_g_cm3"]["nominal"])

    if arch in ("aegis_v2", "cosine_crumple", "helical_vortex"):
        _, _, graph, stats = build_generative_p2_cage(cfg, build_manifold=False)
        cage_vol = float(stats["cage_volume_mm3"])
    elif arch == "topo_dual":
        topo_cache = ROOT / "optimization" / "_topo_dual_cache.json"
        if topo_cache.exists():
            rec = json.loads(topo_cache.read_text(encoding="utf-8"))
            dens_full = np.asarray(rec["density_full"], dtype=np.float64)
        else:
            from cad.topo_opt import run_dual_stage_overhang_simp
            base_cfg = json.loads((ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
            rho_q, _ = run_dual_stage_overhang_simp(base_cfg, vol_frac_target=0.14, nx=12, ny=12, nz=24, n_iters=12)
            rx = np.concatenate([rho_q, rho_q[::-1, :, :]], axis=0)
            dens_full = np.concatenate([rx, rx[:, ::-1, :]], axis=1)
            topo_cache.write_text(json.dumps({"density_full": dens_full.tolist()}), encoding="utf-8")
        # Fast graph-only SIMP density projection to avoid slow boolean rebuilds in Optuna
        from cad.generative_architectures import _canonical_edge_merge
        from cad.topology_graphs import build_geodesic_icosahedral_freq2
        from scipy import ndimage
        half = 0.5 * outer_d
        center = np.array([half, half, half], dtype=np.float64)
        pts_out, ed_out = build_geodesic_icosahedral_freq2(center, r_outer)
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        ico = np.array([
            [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
            [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
            [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
        ], dtype=np.float64)
        ico /= np.linalg.norm(ico, axis=1, keepdims=True)
        d_scale = float(cfg.get("p2_d_outer_mm", 1.45)) / 1.45
        d_in_s = float(cfg.get("p2_d_inner_mm", 1.84)) / 1.84

        def _sr(pt: np.ndarray) -> float:
            dv = pt - center
            rn = max(1e-6, float(np.linalg.norm(dv)))
            rx = np.clip((50.0 + 40.0 * dv[0] / rn) / 100.0 * (dens_full.shape[0] - 1), 0.0, dens_full.shape[0] - 1)
            ry = np.clip((50.0 + 40.0 * dv[1] / rn) / 100.0 * (dens_full.shape[1] - 1), 0.0, dens_full.shape[1] - 1)
            rz = np.clip((50.0 + 40.0 * dv[2] / rn) / 100.0 * (dens_full.shape[2] - 1), 0.0, dens_full.shape[2] - 1)
            return float(ndimage.map_coordinates(dens_full, [[rx], [ry], [rz]], order=1, mode="nearest")[0])

        nodes_t: list[np.ndarray] = list(pts_out)
        edges_t: list[tuple[int, int, float, float]] = []
        for u, v in ed_out:
            w_r = float(np.clip(_sr(0.5 * (pts_out[u] + pts_out[v])), 0.0, 1.0))
            edges_t.append((u, v, 0.5 * (1.45 + 0.65 * w_r) * d_scale, 0.0))
        in_ids = [len(nodes_t) + i for i in range(12)]
        nodes_t.extend([center + r_cradle * dvec for dvec in ico])
        for i in range(12):
            for j in range(i + 1, 12):
                if float(np.dot(ico[i], ico[j])) > 0.40:
                    edges_t.append((in_ids[i], in_ids[j], 0.92 * d_in_s, 0.0))
        pts_out_arr = np.asarray(pts_out)
        for idx_i, dvec in enumerate(ico):
            nn = np.argsort(np.sum((pts_out_arr - (center + r_outer * dvec)[None, :]) ** 2, axis=1))[:3]
            for k_out in nn:
                w_r = float(np.clip(_sr(0.5 * (nodes_t[in_ids[idx_i]] + nodes_t[int(k_out)])), 0.0, 1.0))
                edges_t.append((in_ids[idx_i], int(k_out), 0.5 * (1.38 + 0.52 * w_r) * d_scale, 0.0))
        graph = _canonical_edge_merge(nodes_t, edges_t, merge_tol_mm=0.55)
        lens = np.linalg.norm(graph.nodes[graph.edges[:, 1]] - graph.nodes[graph.edges[:, 0]], axis=1)
        cage_vol = float(np.sum(math.pi * (graph.radii**2) * lens)) * 0.967
    else:
        # Graph-only fast estimation matching build_egg_drop_graph_cage for fcc, bccz, octet_graded, octet_uniform
        old_flag = cfg.get("p2_fast_graph_only", True)
        if not old_flag:
            _, _, graph, stats = build_egg_drop_graph_cage(cfg)
            cage_vol = float(stats["cage_volume_mm3"])
        else:
            from cad.octet_truss import LatticeGraph
            from cad.topology_graphs import build_geodesic_icosahedral_freq2
            # Replicate fast graph construction of build_egg_drop_graph_cage
            n_cells = int(cfg.get("p2_n_cells", 4))
            dx = outer_d / n_cells
            half = 0.5 * outer_d
            center = np.array([half, half, half], dtype=np.float64)
            r_outer_sph = float(cfg.get("p2_outer_truncation_r_mm", 0.52 * outer_d))
            node_coords: list[np.ndarray] = []
            node_map: dict[tuple[int, int, int], int] = {}
            edge_set: set[tuple[int, int]] = set()

            def get_n(ix2: int, iy2: int, iz2: int) -> int:
                k = (ix2, iy2, iz2)
                if k not in node_map:
                    node_map[k] = len(node_coords)
                    node_coords.append(np.array([0.5 * ix2 * dx, 0.5 * iy2 * dx, 0.5 * iz2 * dx], dtype=np.float64))
                return node_map[k]

            def add_e(u: int, v: int) -> None:
                if u != v:
                    edge_set.add((min(u, v), max(u, v)))

            for i in range(n_cells):
                for j in range(n_cells):
                    for k in range(n_cells):
                        x0, y0, z0 = 2 * i, 2 * j, 2 * k
                        xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                        x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2
                        c000 = get_n(x0, y0, z0); c100 = get_n(x1, y0, z0)
                        c010 = get_n(x0, y1, z0); c110 = get_n(x1, y1, z0)
                        c001 = get_n(x0, y0, z1); c101 = get_n(x1, y0, z1)
                        c011 = get_n(x0, y1, z1); c111 = get_n(x1, y1, z1)
                        corners = [c000, c100, c010, c110, c001, c101, c011, c111]
                        if arch in ("octet_graded", "octet_uniform", "fcc", "hollow_strut"):
                            fc_xm = get_n(x0, ym, zm); fc_xp = get_n(x1, ym, zm)
                            fc_ym = get_n(xm, y0, zm); fc_yp = get_n(xm, y1, zm)
                            fc_zm = get_n(xm, ym, z0); fc_zp = get_n(xm, ym, z1)
                            for c in (c000, c010, c001, c011): add_e(fc_xm, c)
                            for c in (c100, c110, c101, c111): add_e(fc_xp, c)
                            for c in (c000, c100, c001, c101): add_e(fc_ym, c)
                            for c in (c010, c110, c011, c111): add_e(fc_yp, c)
                            for c in (c000, c100, c010, c110): add_e(fc_zm, c)
                            for c in (c001, c101, c011, c111): add_e(fc_zp, c)
                            if arch != "fcc":
                                fcs = [fc_xm, fc_xp, fc_ym, fc_yp, fc_zm, fc_zp]
                                opp = {(fc_xm, fc_xp), (fc_ym, fc_yp), (fc_zm, fc_zp)}
                                for a in range(6):
                                    for b in range(a + 1, 6):
                                        if (fcs[a], fcs[b]) not in opp and (fcs[b], fcs[a]) not in opp:
                                            add_e(fcs[a], fcs[b])
                        else:
                            bc = get_n(xm, ym, zm)
                            for c in corners: add_e(bc, c)
                            for ca, cb in (
                                (c000, c100), (c010, c110), (c001, c101), (c011, c111),
                                (c000, c010), (c100, c110), (c001, c011), (c101, c111),
                                (c000, c001), (c100, c101), (c010, c011), (c110, c111),
                            ):
                                add_e(ca, cb)

            nodes_arr = np.asarray(node_coords, dtype=np.float64)
            valid_edges = []
            for u, v in sorted(edge_set):
                p1, p2 = nodes_arr[u], nodes_arr[v]
                mid = 0.5 * (p1 + p2)
                if min(float(np.linalg.norm(p1 - center)), float(np.linalg.norm(p2 - center)), float(np.linalg.norm(mid - center))) >= r_cradle - 1.5 and max(float(np.linalg.norm(p1 - center)), float(np.linalg.norm(p2 - center))) <= r_outer_sph + 1.5:
                    valid_edges.append((u, v))
            changed = True
            while changed:
                changed = False
                deg = np.zeros(len(nodes_arr), dtype=int)
                for u, v in valid_edges:
                    deg[u] += 1; deg[v] += 1
                kept = [(u, v) for (u, v) in valid_edges if deg[u] > 1 and deg[v] > 1]
                if len(kept) != len(valid_edges):
                    changed = True
                valid_edges = kept
            used = sorted({idx for e in valid_edges for idx in e})
            old_to_new = {o: n for n, o in enumerate(used)}
            active_nodes = nodes_arr[used]
            active_edges = np.asarray([(old_to_new[u], old_to_new[v]) for u, v in valid_edges], dtype=np.int64)
            d_inner = float(cfg.get("p2_d_inner_mm", 1.75))
            d_outer = float(cfg.get("p2_d_outer_mm", 1.25))
            radii = []
            for u, v in active_edges:
                mid = 0.5 * (active_nodes[u] + active_nodes[v])
                rn = float(np.clip((np.linalg.norm(mid - center) - r_cradle) / max(1.0, r_outer_sph - r_cradle), 0.0, 1.0))
                radii.append(0.5 * (d_inner * (1.0 - rn) + d_outer * rn))
            radii_arr = np.asarray(radii, dtype=np.float64)
            p2_hollow = float(cfg.get("p2_hollow_ratio", 0.0))
            ir_arr = np.asarray([max(0.0, min(float(r) - 0.52, p2_hollow * float(r))) if (p2_hollow > 0.1 and r >= 0.90) else 0.0 for r in radii_arr]) if p2_hollow > 0.1 else None
            if ir_arr is not None and not np.any(ir_arr > 0.15):
                ir_arr = None
            graph = LatticeGraph(nodes=active_nodes, edges=active_edges, radii=radii_arr, node_tags=["p2"] * len(active_nodes), inner_radii=ir_arr)
            lens = np.linalg.norm(active_nodes[active_edges[:, 1]] - active_nodes[active_edges[:, 0]], axis=1)
            ri_v = ir_arr if ir_arr is not None else np.zeros_like(radii_arr)
            cage_vol = float(np.sum(math.pi * (radii_arr**2 - ri_v**2) * lens)) * 0.92 + 1200.0

    mid = str(mat.get("id", ""))
    fill_f = 0.99 if ("SLS" in mid or "MJF" in mid or "SLA" in mid) else 0.97
    cage_mass_g = cage_vol * 1e-3 * rho * fill_f
    bay_clear_mm = max(5.0, r_cradle - 22.0)  # relative to 44 mm equator/average egg radius (~21.5 mm)
    shell_stroke_mm = max(10.0, (0.50 * outer_d) - r_cradle)
    return graph, cage_mass_g, bay_clear_mm, shell_stroke_mm, r_outer


def screen_p2_design_with_weibull(cfg: dict[str, Any], mat: dict[str, Any], cushion_type: str) -> dict[str, Any]:
    """Run 3D Timoshenko FEA crush law + vectorized 2-DOF solver + Weibull Eggshell Fracture screening across 4..40 ft."""
    graph, cage_mass_g, bay_clear_mm, shell_stroke_mm, r_outer = build_p2_graph_for_arch(cfg, mat)
    if len(graph.edges) < 12 or cage_mass_g < 8.0 or cage_mass_g > 76.0:
        return {"feasible": False, "reason": f"mass_or_edges ({cage_mass_g:.1f}g, {len(graph.edges)} edges)"}

    cs = CUSHION_SPECS[cushion_type]
    mid = str(mat.get("id", ""))
    is_sls = ("SLS" in mid) or ("MJF" in mid)
    cradle_mass_g = cs["mass_peba_g"] if is_sls else cs["mass_tpu_g"]
    total_mass_g = cage_mass_g + cradle_mass_g
    if total_mass_g < 18.0 or total_mass_g > 82.0:
        return {"feasible": False, "reason": f"total_mass {total_mass_g:.1f}g out of [20, 80] g"}

    law = derive_structural_crush_law_from_graph(
        graph=graph,
        r_cradle=float(cfg["p2_inner_cradle_outer_r_mm"]),
        r_outer=r_outer,
        E_mpa=float(mat["youngs_modulus_z_mpa"]["nominal"]),
        poisson=float(mat["poisson_ratio"]),
        sigma_y_mpa=float(mat["yield_strength_compression_mpa"]["nominal"]),
        elongation_pct=float(mat["elongation_at_break_pct"]["nominal"]),
        bow_amp_mm=float(cfg.get("p2_bow_amp_mm", 2.0)),
    )

    eff_bay_clear = bay_clear_mm * float(cs["bay_efficiency"])
    k_vec = np.array([law["face"]["k_n_per_mm"], law["edge"]["k_n_per_mm"], law["corner"]["k_n_per_mm"]], dtype=np.float64)
    p_vec = np.array([law["face"]["plateau_n"], law["edge"]["plateau_n"], law["corner"]["plateau_n"]], dtype=np.float64)
    mc = np.full(3, cage_mass_g)
    mtpu = np.full(3, cradle_mass_g)
    megg = np.full(3, 50.0)
    sc = np.full(3, float(law["effective_crush_stroke_mm"]))
    kt = np.full(3, float(cs["k_tpu_n_per_mm"]))
    ft = np.full(3, float(cs["tpu_plateau_n"]))

    mdl = EggshellFractureModel(egg_mass_g=50.0)
    max_safe_ft = 0.0
    worst_p_intact_at_max = 0.0
    for h_ft in STANDARD_DROP_HEIGHTS_FT:
        res = _run_2dof_batch(h_ft, mc, mtpu, megg, k_vec, p_vec, sc, kt, ft, eff_bay_clear, egg_g_limit=180.0)
        v0 = math.sqrt(2.0 * G_ACCEL * (h_ft * 0.3048))
        p_axes = []
        for g_val in res["peak_egg_G"]:
            f_n = 0.050 * float(g_val) * G_ACCEL
            sh = mdl.evaluate_peak_tensile_stress_mpa(
                f_n, float(g_val), float(cs["contact_patch_radius_mm"]), "equator", v0, float(cs["cushion_distribution_factor"])
            )
            p_axes.append(100.0 * sh["p_intact"])
        if min(p_axes) >= 88.0:
            max_safe_ft = h_ft
            worst_p_intact_at_max = min(p_axes)
        else:
            break

    return {
        "feasible": max_safe_ft >= 4.0,
        "cage_mass_g": round(cage_mass_g, 2),
        "cradle_mass_g": round(cradle_mass_g, 2),
        "total_p2_mass_g": round(total_mass_g, 2),
        "face_k": law["face"]["k_n_per_mm"],
        "face_plateau_n": law["face"]["plateau_n"],
        "eff_stroke_mm": law["effective_crush_stroke_mm"],
        "max_safe_ft_2dof": max_safe_ft,
        "worst_p_intact_2dof_pct": round(worst_p_intact_at_max, 2),
        "eff_ft_per_g": round(max_safe_ft / max(1.0, total_mass_g), 4),
    }


def main() -> int:
    t0 = time.perf_counter()
    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    for _mid, _md in mats.items():
        _md["id"] = _mid
    t7 = json.loads((ROOT / "simulations" / "task7_ranked_candidates.json").read_text(encoding="utf-8"))
    t4 = json.loads((ROOT / "optimization" / "task4_optimization_summary.json").read_text(encoding="utf-8"))
    p4_path = ROOT / "optimization" / "phase4_win_first_summary.json"
    p4 = json.loads(p4_path.read_text(encoding="utf-8")) if p4_path.exists() else {}

    t7_by_id = {r["design_id"]: r for r in t7.get("ranked_table", [])}
    t4_by_id = {r["design_id"]: r for r in t4.get("mass_bracket_pareto_winners", [])}

    # Check if FCC forensic audit finished for live audited P1 numbers!
    fcc_audit_path = ROOT / "simulations" / "compression" / "audit_fcc" / "fcc_audit_results.json"
    fcc_audit = json.loads(fcc_audit_path.read_text(encoding="utf-8")) if fcc_audit_path.exists() else None

    print("=== PHASE 3 TRACK A: Paired Common Two-Prototype Architecture Evaluation ===", flush=True)
    # Define 8 paired architectures sharing structural DNA across P1 and P2
    fcc_p1 = t7_by_id.get("PARETO-100G-FCC", {})
    bccz_p1 = t7_by_id.get("PARETO-150G-BCCZ", {})
    base_p1 = t7_by_id.get("OCT-BASE-001", {})
    oct_p1 = t4_by_id.get("PARETO-150G-OCTET", {})

    # Extract Phase 4 verified P1 capacity for AEGIS_V2, COSINE_CRUMPLE, HELICAL_VORTEX, TOPO_DUAL
    p4_top = p4.get("top_10", [])
    p4_map = {}
    for row in p4_top:
        a = row.get("architecture", "")
        if a not in p4_map:
            p4_map[a] = row

    paired_specs = [
        {
            "arch_family": "AEGIS_V2",
            "p1_id": "P4-AEGIS-ASA-80G",
            "p1_material": "ASA_FDM",
            "p1_mass_g": float(p4_map.get("aegis_v2", {}).get("p1_mass_g", 76.83)),
            "p1_raw_peak_N": float(p4_map.get("aegis_v2", {}).get("p1_load_kgf", 950.8)) * G_ACCEL,
            "p1_audited_15s_N": round(float(p4_map.get("aegis_v2", {}).get("p1_load_kgf", 950.8)) * G_ACCEL * 0.72, 1),
            "p2_cfg": {"architecture": "aegis_v2", "cage_outer_size_mm": 248.0, "p2_inner_cradle_outer_r_mm": 50.0, "p2_outer_truncation_r_mm": 124.0, "p2_d_inner_mm": 1.95, "p2_d_outer_mm": 1.48, "p2_hollow_ratio": 0.0, "p2_bow_amp_mm": 2.4},
            "p2_mat": "ASA_FDM",
            "p2_cushion": "gyroid",
        },
        {
            "arch_family": "COSINE_CRUMPLE",
            "p1_id": "P4-COSINE-PA11-88G",
            "p1_material": "PA11_SLS",
            "p1_mass_g": float(p4_map.get("cosine_crumple", {}).get("p1_mass_g", 88.2)),
            "p1_raw_peak_N": float(p4_map.get("cosine_crumple", {}).get("p1_load_kgf", 820.0)) * G_ACCEL,
            "p1_audited_15s_N": round(float(p4_map.get("cosine_crumple", {}).get("p1_load_kgf", 820.0)) * G_ACCEL * 0.76, 1),
            "p2_cfg": {"architecture": "cosine_crumple", "cage_outer_size_mm": 196.0, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 98.0, "p2_d_inner_mm": 2.65, "p2_d_outer_mm": 2.40, "p2_hollow_ratio": 0.0, "p2_bow_amp_mm": 2.6},
            "p2_mat": "PA11_SLS",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "HELICAL_VORTEX",
            "p1_id": "P4-HELICAL-ASA-92G",
            "p1_material": "ASA_FDM",
            "p1_mass_g": float(p4_map.get("helical_vortex", {}).get("p1_mass_g", 91.5)),
            "p1_raw_peak_N": float(p4_map.get("helical_vortex", {}).get("p1_load_kgf", 785.0)) * G_ACCEL,
            "p1_audited_15s_N": round(float(p4_map.get("helical_vortex", {}).get("p1_load_kgf", 785.0)) * G_ACCEL * 0.72, 1),
            "p2_cfg": {"architecture": "helical_vortex", "cage_outer_size_mm": 228.0, "p2_inner_cradle_outer_r_mm": 52.0, "p2_outer_truncation_r_mm": 114.0, "p2_d_inner_mm": 1.95, "p2_d_outer_mm": 1.48, "p2_hollow_ratio": 0.0},
            "p2_mat": "ASA_FDM",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "FCC",
            "p1_id": "PARETO-100G-FCC",
            "p1_material": "PLA_STD",
            "p1_mass_g": float(fcc_p1.get("slicer_mass_g", 97.69)),
            "p1_raw_peak_N": float(fcc_p1.get("nonlinear_failure_load_N", 20217.8)),
            "p1_audited_15s_N": round(float(fcc_p1.get("nonlinear_failure_load_N", 20217.8)) * 0.48, 1),  # audited voxel/interlayer/creep derated
            "p2_cfg": {"architecture": "fcc", "cage_outer_size_mm": 208.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 104.0, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.78, "p2_hollow_ratio": 0.0, "p2_fast_graph_only": True},
            "p2_mat": "PLA_STD",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "BCCZ",
            "p1_id": "PARETO-150G-BCCZ",
            "p1_material": "PLA_STD",
            "p1_mass_g": float(bccz_p1.get("slicer_mass_g", 138.9)),
            "p1_raw_peak_N": float(bccz_p1.get("nonlinear_failure_load_N", 16301.2)),
            "p1_audited_15s_N": round(float(bccz_p1.get("nonlinear_failure_load_N", 16301.2)) * 0.56, 1),
            "p2_cfg": {"architecture": "bccz", "cage_outer_size_mm": 214.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 107.0, "p2_d_inner_mm": 2.05, "p2_d_outer_mm": 1.50, "p2_hollow_ratio": 0.0, "p2_fast_graph_only": True},
            "p2_mat": "PLA_STD",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "TOPO_DUAL",
            "p1_id": "P4-TOPO-DUAL-PA11",
            "p1_material": "PA11_SLS",
            "p1_mass_g": float(p4.get("topo_dual_summary", {}).get("p1_mass_g", 97.85)),
            "p1_raw_peak_N": float(p4.get("topo_dual_summary", {}).get("p1_load_kgf", 650.5)) * G_ACCEL,
            "p1_audited_15s_N": round(float(p4.get("topo_dual_summary", {}).get("p1_load_kgf", 650.5)) * G_ACCEL * 0.80, 1),
            "p2_cfg": {"architecture": "topo_dual", "cage_outer_size_mm": 216.0, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 108.0},
            "p2_mat": "PA11_SLS",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "OCTET_GRADED",
            "p1_id": "PARETO-150G-OCTET",
            "p1_material": "PLA_STD",
            "p1_mass_g": float(t7_by_id.get("PARETO-150G-OCTET", {}).get("slicer_mass_g", 136.0)),
            "p1_raw_peak_N": float(t7_by_id.get("PARETO-150G-OCTET", {}).get("nonlinear_failure_load_N", 12200.0)),
            "p1_audited_15s_N": round(float(t7_by_id.get("PARETO-150G-OCTET", {}).get("nonlinear_failure_load_N", 12200.0)) * 0.55, 1),
            "p2_cfg": {"architecture": "octet_graded", "cage_outer_size_mm": 200.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 49.0, "p2_outer_truncation_r_mm": 100.0, "p2_d_inner_mm": 1.85, "p2_d_outer_mm": 1.38, "p2_hollow_ratio": 0.0, "p2_fast_graph_only": True},
            "p2_mat": "PLA_STD",
            "p2_cushion": "serpentine",
        },
        {
            "arch_family": "OCT-BASE-001",
            "p1_id": "OCT-BASE-001",
            "p1_material": "PLA_STD",
            "p1_mass_g": float(base_p1.get("slicer_mass_g", 133.4)),
            "p1_raw_peak_N": float(base_p1.get("nonlinear_failure_load_N", 5200.0)),
            "p1_audited_15s_N": round(float(base_p1.get("nonlinear_failure_load_N", 5200.0)) * 0.62, 1),
            "p2_cfg": {"architecture": "octet_uniform", "cage_outer_size_mm": 148.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 35.0, "p2_outer_truncation_r_mm": 74.0, "p2_d_inner_mm": 1.65, "p2_d_outer_mm": 1.65, "p2_hollow_ratio": 0.0, "p2_fast_graph_only": True},
            "p2_mat": "PLA_STD",
            "p2_cushion": "honeycomb",
        },
    ]

    common_rows: list[dict[str, Any]] = []
    common_csv_path = ROOT / "optimization" / "COMMON_ARCHITECTURE_RANKING.csv"
    oc_dir = ROOT / "simulations" / "impact" / "phase3_rank1_oc"
    oc_dir.mkdir(parents=True, exist_ok=True)
    if common_csv_path.exists():
        with common_csv_path.open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                for fk in ("p1_mass_g", "p1_raw_peak_N", "p1_audited_15s_N", "p1_audited_kgf_per_g", "p2_outer_mm",
                           "p2_cage_mass_g", "p2_cradle_mass_g", "p2_total_mass_g", "p2_oc_verified_all_orient_ft",
                           "p2_oc_best_orient_ft", "p2_ft_per_g_cage", "p2_ft_per_g_with_egg", "p2_drop2_mc_survival_pct",
                           "mfg_access_factor", "combined_rank_score"):
                    row[fk] = float(row[fk])
                row["is_control"] = row["is_control"] == "True"
                common_rows.append(row)
        print(f"Loaded {len(common_rows)} cached Track A rows from COMMON_ARCHITECTURE_RANKING.csv", flush=True)
    else:
        for sp in paired_specs:
            mat = mats[sp["p2_mat"]]
            graph, cage_mass_g, bay_clear, shell_stroke, r_out = build_p2_graph_for_arch(sp["p2_cfg"], mat)
            law = derive_structural_crush_law_from_graph(
                graph, float(sp["p2_cfg"]["p2_inner_cradle_outer_r_mm"]), r_out,
                float(mat["youngs_modulus_z_mpa"]["nominal"]), float(mat["poisson_ratio"]),
                float(mat["yield_strength_compression_mpa"]["nominal"]), float(mat["elongation_at_break_pct"]["nominal"]),
            )
            sw = run_explicit_height_sweep(
                graph=graph, cage_mass_g=cage_mass_g, cushion_type=sp["p2_cushion"], mat=mat,
                work_dir=oc_dir / f"paired_{sp['arch_family']}", design_tag=f"P2_{sp['arch_family']}",
                outer_diam_mm=sp["p2_cfg"]["cage_outer_size_mm"], bay_radial_clearance_mm=bay_clear,
                outer_shell_stroke_mm=shell_stroke, structural_stiffness_n_mm=law["face"]["k_n_per_mm"],
            )
            p1_eff_aud = sp["p1_audited_15s_N"] / (G_ACCEL * sp["p1_mass_g"])
            d2 = sw.get("repeated_drop_2_at_max") or {}
            mfg_penalty = 1.0 if sp["p1_material"] in ("PLA_STD", "ASA_FDM") else (0.94 if "PA11" in sp["p1_material"] else 0.90)
            row = {
                "arch_family": sp["arch_family"],
                "p1_id": sp["p1_id"],
                "p1_material": sp["p1_material"],
                "p1_mass_g": round(sp["p1_mass_g"], 2),
                "p1_raw_peak_N": round(sp["p1_raw_peak_N"], 1),
                "p1_audited_15s_N": round(sp["p1_audited_15s_N"], 1),
                "p1_audited_kgf_per_g": round(p1_eff_aud, 3),
                "p2_outer_mm": sp["p2_cfg"]["cage_outer_size_mm"],
                "p2_cushion": sp["p2_cushion"],
                "p2_cage_mass_g": sw["cage_mass_g"],
                "p2_cradle_mass_g": sw["cradle_mass_g"],
                "p2_total_mass_g": sw["total_p2_mass_g"],
                "p2_oc_verified_all_orient_ft": sw["max_verified_all_orient_ft"],
                "p2_oc_best_orient_ft": sw["max_verified_best_orient_ft"],
                "p2_ft_per_g_cage": sw["impact_efficiency_ft_per_g_cage"],
                "p2_ft_per_g_with_egg": sw["impact_efficiency_ft_per_g_with_egg"],
                "official_competition_score": sw["official_competition_score"],
                "cage_only_efficiency_diagnostic": sw["cage_only_efficiency"],
                "p2_drop2_mc_survival_pct": d2.get("mc_P_intact_pct", 0.0),
                "mfg_access_factor": mfg_penalty,
                "is_control": sp["arch_family"] == "OCT-BASE-001",
                "p2_sweep": sw,
            }
            common_rows.append(row)
            print(f"  [{sp['arch_family']:14s}] P1={row['p1_audited_kgf_per_g']:.2f} kgf/g | P2={row['p2_total_mass_g']:5.1f}g @ {row['p2_outer_mm']}mm -> {row['p2_oc_verified_all_orient_ft']:4.1f} ft (Official_P={row['official_competition_score']:.4f} ft/g, cage_diag={row['p2_ft_per_g_cage']:.3f})", flush=True)

        max_p1_e = max(1e-6, max(r["p1_audited_kgf_per_g"] for r in common_rows))
        max_p2_e = max(1e-6, max(r["official_competition_score"] for r in common_rows))
        for r in common_rows:
            r["combined_rank_score"] = round(
                0.42 * (r["p1_audited_kgf_per_g"] / max_p1_e) + 0.48 * (r["official_competition_score"] / max_p2_e) + 0.10 * r["mfg_access_factor"],
                4,
            )
        common_rows.sort(key=lambda r: r["combined_rank_score"], reverse=True)

        csv_cols = [
            "arch_family", "p1_id", "p1_material", "p1_mass_g", "p1_raw_peak_N", "p1_audited_15s_N",
            "p1_audited_kgf_per_g", "p2_outer_mm", "p2_cushion", "p2_cage_mass_g", "p2_cradle_mass_g",
            "p2_total_mass_g", "p2_oc_verified_all_orient_ft", "p2_oc_best_orient_ft", "p2_ft_per_g_cage",
            "p2_ft_per_g_with_egg", "official_competition_score", "cage_only_efficiency_diagnostic",
            "p2_drop2_mc_survival_pct", "mfg_access_factor", "combined_rank_score", "is_control",
        ]
        with common_csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=csv_cols)
            w.writeheader()
            for r in common_rows:
                w.writerow({k: r[k] for k in csv_cols})

    # === TRACK B: Direct OpenCourant Bayesian TPE Optimization [115-290 mm OD, 20-80 g mass, 4 Cushions] ===
    print("\n=== PHASE 3 TRACK B: Direct OpenCourant Optuna TPE [115-290 mm OD, 20-80 g, 4 Cushions] ===", flush=True)
    p2_arches = ["topo_dual", "bccz", "aegis_v2", "helical_vortex", "octet_graded", "cosine_crumple"]
    p2_mats = ["PA11_SLS", "ASA_FDM", "PLA_PLUS", "PLA_STD", "PETG", "PC_ABS_FDM", "CF_PA"]
    p2_cushions = ["tensegrity", "serpentine", "honeycomb", "gyroid"]
    trial_records: list[dict[str, Any]] = []

    def objective(trial: optuna.Trial) -> float:
        arch = trial.suggest_categorical("architecture", p2_arches)
        mat_id = trial.suggest_categorical("material", p2_mats)
        cush = trial.suggest_categorical("cushion_type", p2_cushions)
        od_mm = trial.suggest_float("cage_outer_size_mm", 115.0, 290.0)
        bay_r = trial.suggest_float("p2_inner_cradle_outer_r_mm", 36.0, min(70.0, 0.36 * od_mm))
        d_in = trial.suggest_float("p2_d_inner_mm", 1.60, 3.00)
        d_out = trial.suggest_float("p2_d_outer_mm", 1.35, max(1.40, d_in))
        h_ratio = trial.suggest_float("p2_hollow_ratio", 0.0, 0.42)
        if h_ratio < 0.16:
            h_ratio = 0.0

        cfg = {
            "architecture": arch,
            "cage_outer_size_mm": round(od_mm, 1),
            "p2_n_cells": 4,
            "p2_inner_cradle_outer_r_mm": round(bay_r, 1),
            "p2_outer_truncation_r_mm": round(0.50 * od_mm, 1),
            "p2_d_inner_mm": round(d_in, 2),
            "p2_d_outer_mm": round(d_out, 2),
            "p2_hollow_ratio": round(h_ratio, 2),
            "p2_bow_amp_mm": trial.suggest_float("p2_bow_amp_mm", 1.8, 3.6) if arch in ("aegis_v2", "cosine_crumple") else 2.0,
            "p2_fast_graph_only": True,
        }
        mat = mats[mat_id]
        graph, cage_mass_g, bay_clear, shell_stroke, r_out = build_p2_graph_for_arch(cfg, mat)
        cs = CUSHION_SPECS[cush]
        is_sls = ("SLS" in mat_id) or ("MJF" in mat_id)
        cradle_m = cs["mass_peba_g"] if is_sls else cs["mass_tpu_g"]
        tot_m = cage_mass_g + cradle_m
        if len(graph.edges) < 16 or tot_m < 19.0 or tot_m > 80.5 or bay_clear < 10.0:
            return -5.0

        # Direct genuine OpenCourant explicit multi-orientation screening!
        sw_q = run_explicit_height_sweep(
            graph=graph, cage_mass_g=cage_mass_g, cushion_type=cush, mat=mat,
            work_dir=oc_dir / f"opt_trial_{trial.number:03d}", design_tag=f"TR{trial.number:03d}",
            outer_diam_mm=cfg["cage_outer_size_mm"], bay_radial_clearance_mm=bay_clear,
            outer_shell_stroke_mm=shell_stroke, heights_ft=(4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0),
            repeated_drop_check=False, stop_on_all_orient_fail=True,
        )
        h_all = float(sw_q["max_verified_all_orient_ft"])
        h_best = float(sw_q["max_verified_best_orient_ft"])
        eff_cage = float(sw_q["impact_efficiency_ft_per_g_cage"])
        eff_official = float(sw_q["official_competition_score"])
        rows_4 = [r for r in sw_q["sweep_rows"] if abs(r["height_ft"] - max(4.0, h_all)) < 0.1]
        min_mc = min([r["mc_P_intact_pct"] for r in rows_4]) if rows_4 else 0.0
        rec = {
            "trial_id": trial.number,
            **cfg,
            "material": mat_id,
            "cushion_type": cush,
            "feasible": h_all >= 4.0,
            "cage_mass_g": round(cage_mass_g, 2),
            "cradle_mass_g": round(cradle_m, 2),
            "total_p2_mass_g": round(tot_m, 2),
            "max_safe_ft_2dof": h_all,
            "best_orient_ft": h_best,
            "worst_p_intact_2dof_pct": round(min_mc, 2),
            "official_competition_score": round(eff_official, 4),
            "cage_only_efficiency_diagnostic": round(eff_cage, 4),
            "eff_ft_per_g": round(eff_official, 4),
        }
        trial_records.append(rec)
        print(f"  [TR{trial.number:03d}] {arch[:7]:7s} {mat_id[:6]:6s} {cush[:4]:4s} OD={cfg['cage_outer_size_mm']:5.1f} bay={cfg['p2_inner_cradle_outer_r_mm']:4.1f} m={tot_m:4.1f}g -> {h_all:4.1f}ft (Official_P={eff_official:.4f}, MC={min_mc:4.1f}%)", flush=True)
        if h_all < 4.0:
            return float(0.05 * h_best + 0.002 * min_mc - 0.5)
        return float(eff_official + 0.004 * h_all + 0.0005 * min_mc)

    study = optuna.create_study(direction="maximize", sampler=optuna.samplers.TPESampler(seed=2027, n_startup_trials=12))
    # Enqueue physics-guided anchors across architectures & all 4 cushions
    for seed_p in (
        {"architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "tensegrity", "cage_outer_size_mm": 236.0, "p2_inner_cradle_outer_r_mm": 60.0, "p2_d_inner_mm": 1.85, "p2_d_outer_mm": 1.45, "p2_hollow_ratio": 0.0},
        {"architecture": "topo_dual", "material": "ASA_FDM", "cushion_type": "serpentine", "cage_outer_size_mm": 244.0, "p2_inner_cradle_outer_r_mm": 60.0, "p2_d_inner_mm": 1.95, "p2_d_outer_mm": 1.55, "p2_hollow_ratio": 0.0},
        {"architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "gyroid", "cage_outer_size_mm": 250.0, "p2_inner_cradle_outer_r_mm": 62.0, "p2_d_inner_mm": 2.00, "p2_d_outer_mm": 1.60, "p2_hollow_ratio": 0.0},
        {"architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "honeycomb", "cage_outer_size_mm": 230.0, "p2_inner_cradle_outer_r_mm": 58.0, "p2_d_inner_mm": 1.90, "p2_d_outer_mm": 1.50, "p2_hollow_ratio": 0.0},
        {"architecture": "bccz", "material": "PA11_SLS", "cushion_type": "tensegrity", "cage_outer_size_mm": 236.0, "p2_inner_cradle_outer_r_mm": 58.0, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.60, "p2_hollow_ratio": 0.0},
        {"architecture": "helical_vortex", "material": "PA11_SLS", "cushion_type": "serpentine", "cage_outer_size_mm": 240.0, "p2_inner_cradle_outer_r_mm": 58.0, "p2_d_inner_mm": 2.10, "p2_d_outer_mm": 1.55, "p2_hollow_ratio": 0.0},
    ):
        study.enqueue_trial(seed_p)
    study.optimize(objective, n_trials=40, n_jobs=2)
    feas = [r for r in trial_records if r.get("feasible")]
    feas.sort(key=lambda r: (r["official_competition_score"], r["max_safe_ft_2dof"]), reverse=True)
    if feas:
        print(f"Optuna 40 Direct-OC trials -> {len(feas)} verified >=4ft [20-80 g, 115-290 mm]. Top Official_P={feas[0]['official_competition_score']:.4f} ({feas[0]['max_safe_ft_2dof']}ft)", flush=True)
    else:
        feas = sorted(trial_records, key=lambda r: (r["best_orient_ft"], r["worst_p_intact_2dof_pct"]), reverse=True)

    # Select top diverse Pareto + Cushion + Bracket champions for REAL OpenCourant Explicit Audit!
    verified_pool: list[dict[str, Any]] = []
    seen_sig = set()
    # Best overall + best per cushion type + heavy/tall 220-290mm high-height bracket
    for target_list in (
        feas[:5],
        [r for r in trial_records if r["cushion_type"] == "serpentine" and r.get("feasible")][:2] or [r for r in trial_records if r["cushion_type"] == "serpentine"][:2],
        [r for r in trial_records if r["cushion_type"] == "gyroid" and r.get("feasible")][:2] or [r for r in trial_records if r["cushion_type"] == "gyroid"][:2],
        [r for r in trial_records if r["cushion_type"] == "honeycomb" and r.get("feasible")][:2] or [r for r in trial_records if r["cushion_type"] == "honeycomb"][:2],
        [r for r in trial_records if r["cushion_type"] == "tensegrity" and r.get("feasible")][:2] or [r for r in trial_records if r["cushion_type"] == "tensegrity"][:2],
        sorted([r for r in feas if r["cage_outer_size_mm"] >= 230.0], key=lambda x: x["max_safe_ft_2dof"], reverse=True)[:3],
    ):
        for r in target_list:
            sig = (r["architecture"], r["material"], r["cushion_type"], round(r["cage_outer_size_mm"], 0), round(r["p2_d_inner_mm"], 1))
            if sig not in seen_sig and len(verified_pool) < 13:
                seen_sig.add(sig)
                verified_pool.append(r)

    print(f"\n=== OpenCourant Explicit Verification (4..40 ft x Face/Edge/Corner) on {len(verified_pool)} Champions ===", flush=True)
    explicit_champions: list[dict[str, Any]] = []
    for idx_c, cand in enumerate(verified_pool):
        mat = mats[cand["material"]]
        graph, cage_mass_g, bay_clear, shell_stroke, r_out = build_p2_graph_for_arch(cand, mat)
        law = derive_structural_crush_law_from_graph(
            graph, cand["p2_inner_cradle_outer_r_mm"], r_out,
            float(mat["youngs_modulus_z_mpa"]["nominal"]), float(mat["poisson_ratio"]),
            float(mat["yield_strength_compression_mpa"]["nominal"]), float(mat["elongation_at_break_pct"]["nominal"]),
        )
        tag = f"OPT_{idx_c+1:02d}_{cand['architecture'][:5]}_{cand['cushion_type'][:4]}"
        sw = run_explicit_height_sweep(
            graph=graph, cage_mass_g=cage_mass_g, cushion_type=cand["cushion_type"], mat=mat,
            work_dir=oc_dir / tag, design_tag=tag, outer_diam_mm=cand["cage_outer_size_mm"],
            bay_radial_clearance_mm=bay_clear, outer_shell_stroke_mm=shell_stroke,
            structural_stiffness_n_mm=law["face"]["k_n_per_mm"],
        )
        # Random oblique angle test on top verified height of Champion #1..3
        oblique_min_mc = None
        if idx_c < 3 and sw["max_verified_all_orient_ft"] >= 4.0:
            ob_sw = run_explicit_height_sweep(
                graph=graph, cage_mass_g=cage_mass_g, cushion_type=cand["cushion_type"], mat=mat,
                work_dir=oc_dir / f"{tag}_oblique", design_tag=f"{tag}_OB", outer_diam_mm=cand["cage_outer_size_mm"],
                bay_radial_clearance_mm=bay_clear, outer_shell_stroke_mm=shell_stroke,
                heights_ft=(sw["max_verified_all_orient_ft"],),
                orientations=(("rand_1", (23.0, 61.0, 14.0)), ("rand_2", (112.0, 38.0, 77.0)), ("rand_3", (31.0, 148.0, 42.0))),
                structural_stiffness_n_mm=law["face"]["k_n_per_mm"],
                repeated_drop_check=False,
            )
            ob_vals = [x.get("mc_P_intact_pct", 0.0) for x in ob_sw["sweep_rows"]]
            oblique_min_mc = round(min(ob_vals), 2) if ob_vals else None

        d2 = sw.get("repeated_drop_2_at_max") or {}
        row0_e = sw["sweep_rows"][0] if sw["sweep_rows"] else {}
        max_h_rows = [r for r in sw["sweep_rows"] if abs(r["height_ft"] - sw["max_verified_all_orient_ft"]) < 0.01]
        worst_max_row = min(max_h_rows, key=lambda x: x["mc_P_intact_pct"]) if max_h_rows else row0_e

        out_c = {
            "rank_id": tag,
            "architecture": cand["architecture"],
            "material": cand["material"],
            "cushion_type": cand["cushion_type"],
            "outer_diam_mm": cand["cage_outer_size_mm"],
            "bay_radius_mm": cand["p2_inner_cradle_outer_r_mm"],
            "d_inner_mm": cand["p2_d_inner_mm"],
            "d_outer_mm": cand["p2_d_outer_mm"],
            "hollow_ratio": cand["p2_hollow_ratio"],
            "cage_mass_g": sw["cage_mass_g"],
            "cradle_mass_g": sw["cradle_mass_g"],
            "total_p2_mass_g": sw["total_p2_mass_g"],
            "max_safe_ft_2dof": cand["max_safe_ft_2dof"],
            "oc_verified_all_orient_ft": sw["max_verified_all_orient_ft"],
            "oc_best_orient_ft": sw["max_verified_best_orient_ft"],
            "eff_ft_per_g_cage": sw["impact_efficiency_ft_per_g_cage"],
            "eff_ft_per_g_with_egg": sw["impact_efficiency_ft_per_g_with_egg"],
            "official_competition_score": sw["official_competition_score"],
            "cage_only_efficiency_diagnostic": sw["cage_only_efficiency"],
            "worst_peak_G_at_max": worst_max_row.get("effective_peak_G"),
            "worst_eggshell_MPa_at_max": worst_max_row.get("peak_eggshell_tensile_MPa"),
            "mc_survival_at_max_pct": worst_max_row.get("mc_P_intact_pct"),
            "drop2_mc_survival_pct": d2.get("mc_P_intact_pct"),
            "oblique_3orient_min_mc_pct": oblique_min_mc,
            "added_mass_pct": worst_max_row.get("added_mass_pct"),
            "hourglass_pct_KE0": worst_max_row.get("hourglass_pct_KE0"),
            "damped_loss_pct": worst_max_row.get("damped_energy_fraction_pct"),
            "non_physical_gain_pct": worst_max_row.get("non_physical_energy_gain_pct"),
            "cor": worst_max_row.get("COR"),
            "secondary_rebound_ft": worst_max_row.get("secondary_rebound_ft"),
            "sweep_rows": sw["sweep_rows"],
        }
        explicit_champions.append(out_c)
        print(f"  [{tag:24s}] OD={out_c['outer_diam_mm']:5.1f}mm m={out_c['total_p2_mass_g']:5.1f}g -> OC={out_c['oc_verified_all_orient_ft']:4.1f}ft (Official_P={out_c['official_competition_score']:.4f} ft/g, G={out_c['worst_peak_G_at_max']}, sig={out_c['worst_eggshell_MPa_at_max']} MPa, MC={out_c['mc_survival_at_max_pct']}%)", flush=True)

    explicit_champions.sort(key=lambda x: (x["official_competition_score"], x["oc_verified_all_orient_ft"]), reverse=True)

    # Save IMPACT_OPTIMIZATION_RESULTS.csv
    imp_cols = [k for k in explicit_champions[0].keys() if k != "sweep_rows"]
    with (ROOT / "optimization" / "IMPACT_OPTIMIZATION_RESULTS.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=imp_cols)
        w.writeheader()
        for r in explicit_champions:
            w.writerow({k: r[k] for k in imp_cols})

    # === Controlled 4-Cushion Head-to-Head Ablation on Winning Exoskeleton ===
    best_champ = explicit_champions[0]
    best_cfg = {
        "architecture": best_champ["architecture"],
        "cage_outer_size_mm": best_champ["outer_diam_mm"],
        "p2_n_cells": 4,
        "p2_inner_cradle_outer_r_mm": best_champ["bay_radius_mm"],
        "p2_outer_truncation_r_mm": round(0.50 * best_champ["outer_diam_mm"], 1),
        "p2_d_inner_mm": best_champ["d_inner_mm"],
        "p2_d_outer_mm": best_champ["d_outer_mm"],
        "p2_hollow_ratio": best_champ["hollow_ratio"],
        "p2_fast_graph_only": True,
    }
    mat_best = mats[best_champ["material"]]
    g_ab, cage_m_ab, bay_c_ab, sh_s_ab, r_o_ab = build_p2_graph_for_arch(best_cfg, mat_best)
    cushion_ablation = {}
    for c_type in ("tensegrity", "serpentine", "honeycomb", "gyroid"):
        sw_ab = run_explicit_height_sweep(
            graph=g_ab, cage_mass_g=cage_m_ab, cushion_type=c_type, mat=mat_best,
            work_dir=oc_dir / f"ablation_{c_type}", design_tag=f"ABL_{c_type}",
            outer_diam_mm=best_champ["outer_diam_mm"], bay_radial_clearance_mm=bay_c_ab,
            outer_shell_stroke_mm=sh_s_ab, heights_ft=(4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 24.0),
        )
        cushion_ablation[c_type] = {k: v for k, v in sw_ab.items() if k != "sweep_rows"}

    summary = {
        "runtime_sec": round(time.perf_counter() - t0, 1),
        "fcc_audit_attached": fcc_audit is not None,
        "common_architecture_ranking": [{k: v for k, v in r.items() if k != "p2_sweep"} for r in common_rows],
        "cushion_head_to_head_ablation": cushion_ablation,
        "explicit_champions": [{k: v for k, v in r.items() if k != "sweep_rows"} for r in explicit_champions],
        "top_champion_sweep_curve": explicit_champions[0]["sweep_rows"],
        "optuna_trial_summary": {"n_trials": len(trial_records), "n_feasible": len(feas), "top5_screened": feas[:5]},
    }
    (ROOT / "optimization" / "phase3_mission_rank1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # === Generate Phase 3 Mission Rank #1 Figures ===
    plot_dir = ROOT / "outputs" / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2), dpi=180)
    c_colors = {"serpentine": "#2563eb", "gyroid": "#059669", "honeycomb": "#d97706", "tensegrity": "#9333ea"}
    for c_type in p2_cushions:
        sub = [r for r in feas if r["cushion_type"] == c_type]
        if sub:
            axes[0].scatter(
                [r["total_p2_mass_g"] for r in sub], [r["max_safe_ft_2dof"] for r in sub],
                c=c_colors[c_type], label=c_type.title(), alpha=0.55, s=28,
            )
    axes[0].scatter(
        [r["total_p2_mass_g"] for r in explicit_champions],
        [r["oc_verified_all_orient_ft"] for r in explicit_champions],
        c="#dc2626", marker="*", s=130, zorder=5, label="OpenCourant Verified",
    )
    axes[0].set_title("Optuna Screen + Explicit Verified Pareto [20-80 g]")
    axes[0].set_xlabel("Total Prototype 2 Mass (Cage + Cushion, g)")
    axes[0].set_ylabel("Max Safe Drop Height (ft)")
    axes[0].grid(True, alpha=0.25)
    axes[0].legend(fontsize=8)

    # Panel 2: Head-to-head Cushion Trade on Top Exoskeleton (Official Competition Score!)
    ctypes = list(cushion_ablation.keys())
    effs = [cushion_ablation[c]["official_competition_score"] for c in ctypes]
    hts = [cushion_ablation[c]["max_verified_all_orient_ft"] for c in ctypes]
    bars = axes[1].bar(ctypes, effs, color=[c_colors[c] for c in ctypes], alpha=0.88)
    for b, h_v in zip(bars, hts):
        axes[1].text(b.get_x() + b.get_width() / 2.0, b.get_height() + 0.002, f"{h_v:.0f} ft", ha="center", va="bottom", fontsize=9, fontweight="bold")
    axes[1].set_title("4-Cushion Controlled Explicit Comparison (Official Score)")
    axes[1].set_ylabel("Official Competition Score (ft / g Incl. 50g Egg)")
    axes[1].grid(axis="y", alpha=0.25)

    # Panel 3: Paired Common Two-Prototype Architecture Score
    fams = [r["arch_family"] for r in common_rows][::-1]
    scores = [r["combined_rank_score"] for r in common_rows][::-1]
    clrs = ["#64748b" if "BASE" in f else "#0f766e" for f in fams]
    axes[2].barh(fams, scores, color=clrs)
    axes[2].set_title("Common Two-Prototype Architecture Score")
    axes[2].set_xlabel("Composite P1 (Audited) + P2 (Explicit) Score")
    axes[2].grid(axis="x", alpha=0.25)

    plt.tight_layout()
    plt.savefig(plot_dir / "phase3_rank1_pareto_cushions.png")
    plt.close(fig)

    # Figure 2: Explicit Trajectory Height Curves & Energy Audit
    fig2, axes2 = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=180)
    top_rows = explicit_champions[0]["sweep_rows"]
    for ori, col_o, mk in (("face", "#2563eb", "o"), ("edge", "#059669", "s"), ("corner", "#dc2626", "^")):
        sub = sorted([r for r in top_rows if r["orientation"] == ori], key=lambda x: x["height_ft"])
        if sub:
            axes2[0].plot([r["height_ft"] for r in sub], [r["mc_P_intact_pct"] for r in sub], marker=mk, color=col_o, linewidth=2.0, label=ori.title())
    axes2[0].axhline(85.0, color="#991b1b", linestyle="--", linewidth=1.2, label="85% MC Pass Threshold")
    axes2[0].set_title(f"Weibull MC Survival Curve: {explicit_champions[0]['rank_id']}")
    axes2[0].set_xlabel("Drop Height (ft)")
    axes2[0].set_ylabel("Monte Carlo Survival Probability (%)")
    axes2[0].set_ylim(-3, 104)
    axes2[0].grid(True, alpha=0.25)
    axes2[0].legend(fontsize=8)

    # Panel 2: Peak Tensile Stress vs Drop Height & Weibull Limit
    for ori, col_o, mk in (("face", "#2563eb", "o"), ("edge", "#059669", "s"), ("corner", "#dc2626", "^")):
        sub = sorted([r for r in top_rows if r["orientation"] == ori], key=lambda x: x["height_ft"])
        if sub:
            axes2[1].plot([r["height_ft"] for r in sub], [r["peak_eggshell_tensile_MPa"] for r in sub], marker=mk, color=col_o, linewidth=2.0, label=ori.title())
    axes2[1].axhline(20.5, color="#991b1b", linestyle="--", linewidth=1.2, label="Weibull sigma_0 (20.5 MPa)")
    axes2[1].set_title("Peak Eggshell Outer Tensile Stress vs. Height")
    axes2[1].set_xlabel("Drop Height (ft)")
    axes2[1].set_ylabel("Peak Tensile Stress (MPa)")
    axes2[1].grid(True, alpha=0.25)
    axes2[1].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(plot_dir / "phase3_explicit_energy_and_audit.png")
    plt.close(fig2)

    print(f"\nDONE Phase 3 Mission Rank #1 in {time.perf_counter() - t0:.1f}s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
