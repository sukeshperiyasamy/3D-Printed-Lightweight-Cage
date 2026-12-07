"""Phase 4 Competitive R&D Optimization & Verification Campaign ('WIN FIRST POSITION').

1. Runs NSGA-II + Optuna + RF Surrogate evolutionary/inverse co-design across:
     - aegis_v2, cosine_crumple, helical_vortex (+ high-res overhang-aware topo_dual SIMP)
     - PA11_SLS, PA12_MJF, PA12_SLS, PETG, PLA_PLUS, ASA_FDM, PC_ABS_FDM, CF_PA
2. Verifies Top Non-Dominated Finalists with full Watertight Manifold3D CAD, OrcaSlicer FDM,
   100-Orientation Fibonacci worst-case sweep, 30-trial Monte Carlo UQ, 3D CalculiX NLGEOM+Plastic
   (with 0.85x 15s hold creep safety factor), and 3D OpenCourant Explicit Dynamic Drop Tests.
3. Builds Unified Multi-Phase Master Competition Leaderboard & tests physical feasibility of >= 0.40 ft/g.
"""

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

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.generative_architectures import build_generative_p2_cage
from cad.topo_opt import build_topo_dual_solids, build_topo_dual_p2_shell, run_dual_stage_overhang_simp
from optimization.evolutionary_codesign import _base_p1_template, run_evolutionary_and_inverse_codesign
from scripts.task5_orcaslicer_validate import slice_stl_in_orcaslicer
from simulations.beam_fea import run_beam_compression_fea
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea
from simulations.impact.inverse_impact import (
    _run_2dof_batch,
    derive_structural_crush_law_from_graph,
    evaluate_100_orient_and_monte_carlo_uq,
)
from simulations.impact.openradioss_impact import run_opencourant_lattice_drop


OUT_OPT = ROOT / "optimization"
OUT_PLOT = ROOT / "outputs" / "plots"
STL_P1_DIR = ROOT / "outputs" / "stl" / "phase4_p1"
STL_P2_DIR = ROOT / "outputs" / "stl" / "phase4_p2"
SLICER_DIR = ROOT / "outputs" / "slicer" / "phase4_3mf"
NL_DIR = ROOT / "simulations" / "compression" / "phase4_nl"
OC_DIR = ROOT / "simulations" / "impact" / "phase4_oc"


def _compute_04_feasibility_curve(mats: dict[str, Any]) -> list[dict[str, Any]]:
    """Quantify first-principles physical envelope where >= 0.40 ft/g holds vs bounds cleanly."""
    rows = []
    # Parametric impedance-matched shell curve varying diameter & matched cradle stiffness for 75 G vs 85 G limits
    for d_mm, m_c, r_cradle in [(170.0, 17.5, 51.0), (190.0, 20.0, 53.0), (210.0, 22.5, 55.0), (225.0, 24.5, 57.0), (245.0, 27.5, 59.0), (265.0, 31.0, 61.0)]:
        r_out = 0.5 * d_mm
        stroke = (r_out - r_cradle) * 0.80
        m_cradle = 6.7
        m_assy = m_c + m_cradle
        for g_lim in (75.0, 85.0):
            f_tpu = 25.5 if g_lim <= 76.0 else 31.0  # 25.5 N guarantees <=75 G; 31 N approaches 85 G envelope
            f_opt = f_tpu * (1.0 + (m_c + 0.5 * m_cradle) / (50.0 + 0.5 * m_cradle))
            best_h = 0.0
            for h in (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0):
                res = _run_2dof_batch(
                    h, np.array([m_c]), np.array([m_cradle]), np.array([50.0]),
                    np.array([150.0]), np.array([f_opt]), np.array([stroke]),
                    np.array([f_tpu / 4.2]), np.array([f_tpu]), r_cradle - 24.5, g_lim,
                )
                if bool(res["survived"][0]):
                    best_h = h
                else:
                    break
            rows.append({
                "outer_diameter_mm": d_mm,
                "egg_g_limit": g_lim,
                "assy_mass_g": round(m_assy, 1),
                "max_drop_ft": best_h,
                "score_cage_cushion_ft_g": round(best_h / m_assy, 4),
                "score_with_50g_egg_ft_g": round(best_h / (m_assy + 50.0), 4),
            })
    return rows


def main() -> int:
    t_start = time.perf_counter()
    for d in (OUT_OPT, OUT_PLOT, STL_P1_DIR, STL_P2_DIR, SLICER_DIR, NL_DIR, OC_DIR):
        d.mkdir(parents=True, exist_ok=True)

    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]

    print(">>> Stage 1: Running pymoo NSGA-II + Optuna + RF Surrogate Evolutionary Co-Design...")
    evo = run_evolutionary_and_inverse_codesign(mats, pop_size=26, n_gen=6, n_optuna=44, seed=2027)
    print(f"    Evaluated {evo['n_evaluated']} dual-stage candidates ({evo['n_feasible']} strictly feasible) in {evo['elapsed_s']}s")
    print("    RF Sensitivity Importance for Stage 3:", evo["rf_feature_importance_stage3"])

    # Select distinct non-dominated & best-per-category shortlist (~9 candidates across archs & materials)
    feasible_cands = [c for c in evo["candidates"] if c["feasible"]]
    pool = feasible_cands if len(feasible_cands) >= 5 else evo["candidates"]

    def _rank_key(r: dict[str, Any]) -> tuple:
        return (
            1 if r["feasible"] else 0,
            round(float(r["official_competition_score_worst100"]) + 0.008 * float(r["p2_mc_p10_ft"]), 4),
            float(r["p1_specific_kgf_g"]),
        )

    shortlist: list[dict[str, Any]] = []
    seen_pairs: set[tuple[str, str]] = set()
    # 1) Top overall feasible winners regardless of family/material
    for c in sorted(pool, key=_rank_key, reverse=True):
        pk = (c["arch"], c["mat_id"])
        if pk not in seen_pairs:
            shortlist.append(c)
            seen_pairs.add(pk)
        if len(shortlist) >= 5:
            break

    # 2) Ensure top representative per material/process & per architecture
    for target_arch in ("aegis_v2", "cosine_crumple", "helical_vortex"):
        if not any(s["arch"] == target_arch for s in shortlist):
            sub = [c for c in evo["candidates"] if c["arch"] == target_arch]
            if sub:
                best_sub = max(sub, key=_rank_key)
                shortlist.append(best_sub)
                seen_pairs.add((best_sub["arch"], best_sub["mat_id"]))
    for target_mat in ("PA11_SLS", "PA12_MJF", "PETG", "PLA_PLUS", "ASA_FDM", "PC_ABS_FDM", "CF_PA"):
        if not any(s["mat_id"] == target_mat for s in shortlist):
            sub = [c for c in evo["candidates"] if c["mat_id"] == target_mat]
            if sub:
                best_sub = max(sub, key=_rank_key)
                shortlist.append(best_sub)

    print(f"\n>>> Stage 2: Exact Manifold3D, OrcaSlicer, 100-Orient UQ & 3D FEA on {len(shortlist)} Pareto Finalists...")
    verified_finalists = []
    nl_budget = 0

    for idx_s, cand in enumerate(shortlist[:10], start=1):
        arch = cand["arch"]
        mat_id = cand["mat_id"]
        mat = mats[mat_id]
        proc = str(mat["process"])
        fill = 0.99 if any(k in proc.upper() for k in ("SLS", "MJF", "SLA")) else 0.97
        rho = float(mat["density_g_cm3"]["nominal"])
        E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
        nu = float(mat["poisson_ratio"])
        sig_c = float(mat["yield_strength_compression_mpa"]["nominal"])
        sig_tz = float(mat["tensile_strength_z_mpa"]["nominal"])
        elong = float(mat["elongation_at_break_pct"]["nominal"])

        did = f"P4-{idx_s:02d}-{arch[:5].upper()}-{mat_id}"
        cfg = _base_p1_template(mat_id, proc)
        cfg.update({
            "design_id": did,
            "architecture": arch,
            "hollow_ratio": cand["hollow_ratio"],
            "hollow_drain_port_r_mm": 0.80,
            "d_vert_mm": cand["d_vert_mm"],
            "d_geo_mm": cand["d_sec_mm"],
            "d_arch_mm": cand["d_sec_mm"],
            "d_helix_mm": cand["d_sec_mm"],
            "d_diag_mm": 0.88 * cand["d_sec_mm"],
            "d_ring_mm": 0.78 * cand["d_sec_mm"],
            "bow_amp_p1_mm": min(1.5, 0.35 * cand["bow_amp_mm"]),
            "cage_outer_size_mm": 2.0 * cand["p2_r_out_mm"],
            "p2_inner_cradle_outer_r_mm": cand["p2_r_cradle_mm"],
            "p2_outer_truncation_r_mm": cand["p2_r_out_mm"],
            "p2_d_inner_mm": cand["p2_d_in_mm"],
            "p2_d_outer_mm": cand["p2_d_out_mm"],
            "p2_hollow_ratio": 0.0 if cand["p2_d_out_mm"] < 1.85 else 0.42,
            "p2_bow_amp_mm": cand["bow_amp_mm"],
            "cradle_wall_mm": 1.55,
            "cradle_arm_d_mm": 1.45,
        })

        # Exact Watertight Manifold3D P1 + checks
        body_p1, plug_p1, g_p1 = build_graph_solids(cfg)
        geom_p1 = evaluate_geometry_and_rules(body_p1, cfg, rho, plug_solid=plug_p1)
        p1_mass = float(geom_p1["estimated_total_mass_g"])
        stl_p1 = STL_P1_DIR / f"{did}_p1.stl"
        manifold_to_trimesh(body_p1).export(stl_p1)

        slicer_p1_g = p1_mass
        if "FDM" in proc:
            sl = slice_stl_in_orcaslicer(
                stl_p1, SLICER_DIR / f"{did}_p1.3mf",
                material_id=mat_id if mat_id in ("PLA_STD", "PLA_PLUS", "PETG", "CF_PA", "TPU_95A") else "PLA_PLUS",
                layer_height_mm=0.20, wall_loops=3, infill_pct=100,
            )
            slicer_p1_g = float(sl.get("slicer_mass_g", p1_mass))

        # Exact Watertight Manifold3D P2 + exact CSG mass
        c2, t2, g2, st2 = build_generative_p2_cage(cfg, build_manifold=True)
        manifold_to_trimesh(c2).export(STL_P2_DIR / f"{did}_p2_cage.stl")
        manifold_to_trimesh(t2).export(STL_P2_DIR / f"{did}_p2_cradle.stl")
        p2_cage_g = float(st2["cage_volume_mm3"]) * 1e-3 * rho * fill
        cradle_rho = 1.01 if ("SLS" in proc or "MJF" in proc) else 1.21
        p2_cradle_g = float(st2["tpu_cradle_volume_mm3"]) * 1e-3 * cradle_rho * fill
        p2_assy_g = p2_cage_g + p2_cradle_g

        # Recompute crush law & 30-trial MC UQ on EXACT watertight P2 graph & exact CSG masses
        crush_law = derive_structural_crush_law_from_graph(
            g2, r_cradle=cand["p2_r_cradle_mm"], r_outer=cand["p2_r_out_mm"],
            E_mpa=E_z, poisson=nu, sigma_y_mpa=sig_c, elongation_pct=elong, bow_amp_mm=cand["bow_amp_mm"],
        )
        egg_g_lim = 85.0 if elong >= 14.0 else (80.0 if elong >= 7.0 else 75.0)
        uq = evaluate_100_orient_and_monte_carlo_uq(
            m_cage_g=p2_cage_g, m_cushion_g=p2_cradle_g, crush_law=crush_law,
            bay_clear_mm=max(12.0, cand["p2_r_cradle_mm"] - 24.5),
            k_tpu_n_mm=float(cand["tpu_plateau_n"]) / 4.2,
            tpu_plateau_n=float(cand["tpu_plateau_n"]),
            egg_g_limit=egg_g_lim, n_mc=30,
        )

        # 3D CalculiX FEA on Prototype 1 (NLGEOM + Plastic for top 4 candidates; Linear P99 for rest)
        run_nl_flag = nl_budget < 4 and cand["feasible"]
        if run_nl_flag:
            nl_budget += 1
        nl_res = run_solid_linear_and_nonlinear_fea(
            cfg, NL_DIR / did, did.lower().replace("-", "_"),
            E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz,
            estimated_mass_g=p1_mass, graph=g_p1, precomputed_sdf=None,
            use_quarter_symmetry=True, pitch_mm=1.22,
            run_nonlinear=run_nl_flag, max_comp_disp_mm=2.5, imperfection_amp_mm=0.18,
        )
        nl_block = nl_res.get("nonlinear") or {}
        if nl_block.get("peak_nonlinear_load_N"):
            p1_peak_n = float(nl_block["peak_nonlinear_load_N"])
            cap_src = "CalculiX_NLGEOM_3D"
        else:
            p1_peak_n = float(nl_res["lin_load_p99_yield_N"])
            cap_src = "CalculiX_Linear_P99"
        p1_cap_kgf = p1_peak_n / 9.80665
        # Conservative 15-second viscoelastic hold creep factor (0.85x) for Stage 2 step-load duration
        p1_sustained_15s_kgf = 0.85 * p1_cap_kgf

        # OpenCourant 3D Explicit Dynamic Drop Verification on top 4 overall champions
        oc_res = {}
        if idx_s <= 4:
            for tag_oc, h_oc, rot_oc in [("face_10ft", 10.0, (0.0, 0.0, 0.0)), ("corner_10ft", 10.0, (45.0, 35.264, 0.0))]:
                oc = run_opencourant_lattice_drop(
                    graph=g2, cage_mass_g=p2_cage_g, tpu_cradle_mass_g=p2_cradle_g,
                    drop_height_ft=h_oc, mat=mat,
                    work_dir=OC_DIR / f"{did}_{tag_oc}", job_name=f"p4_{idx_s}_{tag_oc}",
                    rot_euler_deg=rot_oc, egg_mass_g=50.0,
                    tpu_total_stiffness_n_per_mm=float(cand["tpu_plateau_n"]) / 4.2,
                    tpu_damp_n_s_per_mm=0.016, t_end_s=0.025,
                )
                oc_res[tag_oc] = {
                    "peak_egg_G_linear_spring": oc.get("peak_egg_G_filtered"),
                    "plastic_work_J": oc.get("plastic_work_J"),
                    "stroke_mm": oc.get("egg_downward_stroke_mm"),
                }

        row_f = {
            "design_id": did,
            "architecture": arch,
            "material_id": mat_id,
            "process": proc,
            "params": {k: cand[k] for k in ("d_vert_mm", "d_sec_mm", "hollow_ratio", "p2_d_out_mm", "p2_d_in_mm", "p2_r_out_mm", "p2_r_cradle_mm", "bow_amp_mm", "tpu_plateau_n")},
            "min_feature_mm": cand["min_feature_mm"],
            "p1_cad_mass_g": round(p1_mass, 2),
            "p1_slicer_mass_g": round(slicer_p1_g, 2),
            "p1_all_checks": bool(geom_p1["all_checks_passed"]),
            "p1_overhang_pct": round(float(geom_p1["steep_overhang_pct"]), 2),
            "p1_cap_kgf": round(p1_cap_kgf, 1),
            "p1_sustained_15s_creep_kgf": round(p1_sustained_15s_kgf, 1),
            "p1_specific_kgf_g": round(p1_cap_kgf / max(1.0, p1_mass), 2),
            "p1_cap_source": cap_src,
            "p1_cavity_def_1mm_mm": nl_res.get("cavity_inward_disp_at_1mm_mm"),
            "outer_cage_mass_g": uq["outer_cage_mass_g"],
            "cushion_mass_g": uq["cushion_mass_g"],
            "fittings_mass_g": uq["fittings_mass_g"],
            "adhesive_mass_g": uq["adhesive_mass_g"],
            "egg_mass_g": uq["egg_mass_g"],
            "protector_mass_g": uq["protector_mass_g"],
            "total_assembly_mass_g": uq["total_assembly_mass_g"],
            "p2_cage_g": round(p2_cage_g, 2),
            "p2_cradle_g": round(p2_cradle_g, 2),
            "p2_assy_g": round(p2_assy_g, 2),
            "p2_comps": len(c2.decompose()),
            "p2_crush_law": crush_law,
            "p2_worst100_ft": uq["worst_case_100pct_all_orient_ft"],
            "p2_90pct_ft": uq["safe_90pct_all_orient_ft"],
            "p2_repeated_1cage_ft": uq["repeated_1cage_cumulative_ft"],
            "p2_mc_median_ft": uq["mc_median_ft"],
            "p2_mc_p10_ft": uq["mc_p10_conservative_ft"],
            "official_competition_score": uq["official_competition_score_90pct"],
            "official_competition_score_worst100": uq["official_competition_score_worst100"],
            "cage_only_efficiency": uq["cage_only_efficiency_90pct"],
            "score_assy_worst100_ft_g": uq["score_cage_cushion_worst100_ft_g"],
            "score_assy_90pct_ft_g": uq["score_cage_cushion_90pct_ft_g"],
            "score_with_50g_egg_90pct_ft_g": uq["score_with_50g_egg_90pct_ft_g"],
            "opencourant_verification": oc_res,
            "physical_validation_status": "Pending physical 3D print & drop test",
        }
        verified_finalists.append(row_f)
        print(f"  [{did}] P1: {row_f['p1_cad_mass_g']}g, {row_f['p1_cap_kgf']}kgf ({row_f['p1_specific_kgf_g']} kgf/g) | "
              f"P2: prot={row_f['p2_assy_g']}g (tot={row_f['total_assembly_mass_g']}g), w100={row_f['p2_worst100_ft']}ft, 90%={row_f['p2_90pct_ft']}ft -> "
              f"official_P={row_f['official_competition_score']} ft/g (cage_only_diag={row_f['cage_only_efficiency']})")

    # Also evaluate our upgraded Overhang-Aware Dual-Stage SIMP (topo_dual) in PA11_SLS
    print("\n>>> Stage 3: Evaluating Upgraded Overhang-Aware Dual-Stage SIMP (topo_dual)...")
    cfg_topo = _base_p1_template("PA11_SLS", "SLS")
    cfg_topo.update({"design_id": "P4-TOPO-DUAL-PA11", "architecture": "topo_dual", "cage_outer_size_mm": 216.0, "p2_inner_cradle_outer_r_mm": 55.0, "p2_outer_truncation_r_mm": 108.0, "cradle_wall_mm": 1.55, "cradle_arm_d_mm": 1.45})
    rho_f, meta_topo = run_dual_stage_overhang_simp(cfg_topo, vol_frac_target=0.102)
    b_t, plug_t, sdf_t, _ = build_topo_dual_solids(cfg_topo, vol_frac_target=0.102, rho_full=rho_f)
    geom_t = evaluate_geometry_and_rules(b_t, cfg_topo, 1.03, plug_solid=plug_t)
    c_t, cr_t, g_t, st_t = build_topo_dual_p2_shell(rho_f, cfg_topo)
    manifold_to_trimesh(b_t).export(STL_P1_DIR / "P4-TOPO-DUAL-PA11_p1.stl")
    manifold_to_trimesh(c_t).export(STL_P2_DIR / "P4-TOPO-DUAL-PA11_p2_cage.stl")
    nl_t = run_solid_linear_and_nonlinear_fea(
        cfg_topo, NL_DIR / "P4-TOPO-DUAL-PA11", "p4_topo_dual",
        E_mpa=1550.0, poisson=0.39, sigma_yield_comp_mpa=52.0, sigma_tensile_z_mpa=46.0,
        estimated_mass_g=float(geom_t["estimated_total_mass_g"]), precomputed_sdf=sdf_t,
        use_quarter_symmetry=True, pitch_mm=1.35, run_nonlinear=False, max_comp_disp_mm=1.0,
    )
    p2_t_cage_g = float(st_t["cage_volume_mm3"]) * 1e-3 * 1.03 * 0.99
    p2_t_cradle_g = float(st_t["tpu_cradle_volume_mm3"]) * 1e-3 * 1.01 * 0.99
    p2_t_assy_g = p2_t_cage_g + p2_t_cradle_g
    law_topo = derive_structural_crush_law_from_graph(
        g_t, r_cradle=55.0, r_outer=108.0, E_mpa=1550.0, poisson=0.39, sigma_y_mpa=52.0, elongation_pct=45.0, bow_amp_mm=0.8,
    )
    uq_t = evaluate_100_orient_and_monte_carlo_uq(p2_t_cage_g, p2_t_cradle_g, law_topo, 55.0 - 24.5, 27.0 / 4.2, 27.0, 85.0, n_mc=30)
    topo_row = {
        "design_id": "P4-TOPO-DUAL-PA11",
        "architecture": "topo_dual",
        "material_id": "PA11_SLS",
        "process": "SLS",
        "min_feature_mm": 1.45,
        "p1_cad_mass_g": round(float(geom_t["estimated_total_mass_g"]), 2),
        "p1_slicer_mass_g": round(float(geom_t["estimated_total_mass_g"]), 2),
        "p1_all_checks": bool(geom_t["all_checks_passed"]),
        "p1_overhang_pct": round(float(geom_t["steep_overhang_pct"]), 2),
        "p1_cap_kgf": round(float(nl_t["lin_load_p99_yield_N"]) / 9.80665, 1),
        "p1_sustained_15s_creep_kgf": round(0.85 * float(nl_t["lin_load_p99_yield_N"]) / 9.80665, 1),
        "p1_specific_kgf_g": round((float(nl_t["lin_load_p99_yield_N"]) / 9.80665) / max(1.0, float(geom_t["estimated_total_mass_g"])), 2),
        "p1_cap_source": "CalculiX_Linear_P99",
        "p1_cavity_def_1mm_mm": nl_t.get("cavity_inward_disp_at_1mm_mm"),
        "p2_cage_g": round(p2_t_cage_g, 2),
        "p2_cradle_g": round(p2_t_cradle_g, 2),
        "p2_assy_g": round(p2_t_assy_g, 2),
        "outer_cage_mass_g": uq_t["outer_cage_mass_g"],
        "cushion_mass_g": uq_t["cushion_mass_g"],
        "fittings_mass_g": uq_t["fittings_mass_g"],
        "adhesive_mass_g": uq_t["adhesive_mass_g"],
        "egg_mass_g": uq_t["egg_mass_g"],
        "protector_mass_g": uq_t["protector_mass_g"],
        "total_assembly_mass_g": uq_t["total_assembly_mass_g"],
        "p2_comps": len(c_t.decompose()),
        "p2_crush_law": law_topo,
        "p2_worst100_ft": uq_t["worst_case_100pct_all_orient_ft"],
        "p2_90pct_ft": uq_t["safe_90pct_all_orient_ft"],
        "p2_repeated_1cage_ft": uq_t["repeated_1cage_cumulative_ft"],
        "p2_mc_median_ft": uq_t["mc_median_ft"],
        "p2_mc_p10_ft": uq_t["mc_p10_conservative_ft"],
        "official_competition_score": uq_t["official_competition_score_90pct"],
        "official_competition_score_worst100": uq_t["official_competition_score_worst100"],
        "cage_only_efficiency": uq_t["cage_only_efficiency_90pct"],
        "score_assy_worst100_ft_g": uq_t["score_cage_cushion_worst100_ft_g"],
        "score_assy_90pct_ft_g": uq_t["score_cage_cushion_90pct_ft_g"],
        "score_with_50g_egg_90pct_ft_g": uq_t["score_with_50g_egg_90pct_ft_g"],
        "opencourant_verification": {},
        "physical_validation_status": "Pending physical 3D print & drop test",
    }
    verified_finalists.append(topo_row)
    print(f"  [P4-TOPO-DUAL-PA11] P1: {topo_row['p1_cad_mass_g']}g, {topo_row['p1_cap_kgf']}kgf ({topo_row['p1_specific_kgf_g']} kgf/g) | "
          f"P2: {topo_row['p2_assy_g']}g (tot={topo_row['total_assembly_mass_g']}g), 90%={topo_row['p2_90pct_ft']}ft -> official_P={topo_row['official_competition_score']} ft/g")

    # Stage 4: Build Unified Master Competition Leaderboard combining Phase 1, Phase 2, Phase 3 & Phase 4
    leaderboard = _build_master_leaderboard(verified_finalists)
    feas_curve = _compute_04_feasibility_curve(mats)

    summary = {
        "generated_elapsed_s": round(time.perf_counter() - t_start, 2),
        "evolutionary_search_stats": {
            "n_evaluated": evo["n_evaluated"],
            "n_feasible": evo["n_feasible"],
            "elapsed_s": evo["elapsed_s"],
            "rf_feature_importance_stage3": evo["rf_feature_importance_stage3"],
        },
        "physical_04_feasibility_envelope": feas_curve,
        "verified_phase4_finalists": verified_finalists,
    }
    (OUT_OPT / "phase4_win_first_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (OUT_OPT / "master_leaderboard.json").write_text(json.dumps({"leaderboard": leaderboard}, indent=2), encoding="utf-8")
    _write_leaderboard_csv(leaderboard, OUT_OPT / "master_leaderboard.csv")
    _plot_phase4_results(evo["candidates"], verified_finalists, leaderboard, feas_curve)

    print(f"\nCompleted Phase 4 Win-First Campaign in {summary['generated_elapsed_s']}s. Top Leaderboard Entry: {leaderboard[0]['design_id']} (official_P={leaderboard[0]['official_competition_score']} ft/g)")
    return 0


def _build_master_leaderboard(p4_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    board = []
    # Include historical Phase 1/2/3 references from saved JSON artifacts cleanly
    p3_path = OUT_OPT / "aegis_study_summary.json"
    if p3_path.exists():
        p3 = json.loads(p3_path.read_text(encoding="utf-8"))["results"]
        for r in p3:
            if r["design_id"] in ("CTRL-OCTET-UNIF", "ARCH-HOLLOW-STRUT", "ARCH-OCTET-GRAD", "AEGIS-PA12-SLS", "AEGIS-PA12-MJF", "AEGIS-PETG-FDM"):
                board.append({
                    "phase": "Phase 1-3 Ref",
                    "design_id": r["design_id"],
                    "architecture": r["architecture"],
                    "material_id": r["material_id"],
                    "process": r["process"],
                    "p1_mass_g": r["p1_mass_g"],
                    "p1_cap_kgf": r["p1_est_capacity_kgf"],
                    "p1_specific_kgf_g": r["p1_specific_kgf_g"],
                    "p1_source": r["p1_cap_source"],
                    "protector_mass_g": r["p2_assy_g"],
                    "egg_mass_g": 50.0,
                    "total_assembly_mass_g": round(r["p2_assy_g"] + 50.0, 2),
                    "p2_assy_g": r["p2_assy_g"],
                    "p2_worst_or_90_ft": r["p2_max_single_drop_90pct_ft"],
                    "official_competition_score": round(r["p2_max_single_drop_90pct_ft"] / (r["p2_assy_g"] + 50.0), 4),
                    "cage_only_efficiency": round(r["p2_max_single_drop_90pct_ft"] / max(1.0, r["p2_assy_g"]), 4),
                    "predicted_stage3_with_egg_ft_g": round(r["p2_max_single_drop_90pct_ft"] / (r["p2_assy_g"] + 50.0), 4),
                    "predicted_stage3_assy_ft_g": r["stage3_score_ft_per_g_single"],
                    "mc_p10_ft": None,
                    "measured_physical": "Not printed yet",
                })
    for r in p4_rows:
        board.append({
            "phase": "Phase 4 Opt",
            "design_id": r["design_id"],
            "architecture": r["architecture"],
            "material_id": r["material_id"],
            "process": r["process"],
            "p1_mass_g": r["p1_cad_mass_g"],
            "p1_cap_kgf": r["p1_cap_kgf"],
            "p1_specific_kgf_g": r["p1_specific_kgf_g"],
            "p1_source": r["p1_cap_source"],
            "protector_mass_g": r["p2_assy_g"],
            "egg_mass_g": r.get("egg_mass_g", 50.0),
            "total_assembly_mass_g": r.get("total_assembly_mass_g", round(r["p2_assy_g"] + 50.0, 2)),
            "p2_assy_g": r["p2_assy_g"],
            "p2_worst_or_90_ft": r["p2_90pct_ft"],
            "official_competition_score": r.get("official_competition_score", r["score_with_50g_egg_90pct_ft_g"]),
            "cage_only_efficiency": r.get("cage_only_efficiency", r["score_assy_90pct_ft_g"]),
            "predicted_stage3_with_egg_ft_g": r["score_with_50g_egg_90pct_ft_g"],
            "predicted_stage3_assy_ft_g": r["score_assy_90pct_ft_g"],
            "mc_p10_ft": r["p2_mc_p10_ft"],
            "measured_physical": r["physical_validation_status"],
        })

    # Rank strictly by dual-stage eligibility (P1 >= 350 kgf & P1 < 200g) + OFFICIAL competition score (incl egg mass)!
    board.sort(key=lambda b: (1 if (b["p1_cap_kgf"] >= 350.0 and b["p1_mass_g"] < 200.0) else 0, float(b["official_competition_score"]), float(b["p1_specific_kgf_g"])), reverse=True)
    for rank, item in enumerate(board, start=1):
        item["rank"] = rank
    return board


def _write_leaderboard_csv(board: list[dict[str, Any]], path: Path) -> None:
    if not board:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(board[0].keys()))
        w.writeheader()
        w.writerows(board)


def _plot_phase4_results(cands: list[dict], finalists: list[dict], board: list[dict], feas_curve: list[dict]) -> None:
    # Chart 1: Evolutionary Design Cloud + Phase 1-4 Pareto Frontier + Master Leaderboard
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 5.8), dpi=180)
    feas = [c for c in cands if c["feasible"]]
    infeas = [c for c in cands if not c["feasible"]]
    if infeas:
        ax1.scatter([c["p1_specific_kgf_g"] for c in infeas], [c["official_competition_score_90pct"] for c in infeas], s=18, c="#cccccc", alpha=0.5, label="Rejected / Infeasible")
    if feas:
        ax1.scatter([c["p1_specific_kgf_g"] for c in feas], [c["official_competition_score_90pct"] for c in feas], s=32, c="#4c72b0", alpha=0.65, label="Feasible Evolutionary Pool")
    for idx_b, b in enumerate(board):
        if b["phase"] == "Phase 4 Opt":
            ax1.scatter(b["p1_specific_kgf_g"], b["official_competition_score"], s=145, c="crimson", marker="*", edgecolor="black", zorder=5)
            dy_off = 5 if (idx_b % 2 == 0) else -10
            ax1.annotate(b["design_id"].replace("P4-", ""), (b["p1_specific_kgf_g"], b["official_competition_score"]), fontsize=6.5, xytext=(5, dy_off), textcoords="offset points")
        else:
            ax1.scatter(b["p1_specific_kgf_g"], b["official_competition_score"], s=80, c="#2ca02c", marker="D", edgecolor="black", zorder=4)
            ax1.annotate(b["design_id"], (b["p1_specific_kgf_g"], b["official_competition_score"]), fontsize=6.5, xytext=(4, -9), textcoords="offset points")
    ax1.axhline(0.20, color="darkorange", ls="--", lw=1.2, label="0.20 ft/g Official Benchmark")
    ax1.axvline(5.0, color="green", ls=":", lw=1.2, label="5.0 kgf/g P1 Target")
    ax1.set_xlabel("Prototype 1 Specific Compression Load (kgf / g)")
    ax1.set_ylabel("Official Competition Score (ft / g Total Assembly w/ 50g Egg)")
    ax1.set_title("Phase 1–4 Evolutionary Pareto Frontier (Official Score)\n(Stars = Verified Phase 4 | Diamonds = Ph 1–3 Ref)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=7.5, loc="upper left")

    top_b = board[:10]
    y = np.arange(len(top_b))
    cols = ["crimson" if b["phase"] == "Phase 4 Opt" else "#2ca02c" for b in top_b]
    bars = ax2.barh(y, [b["official_competition_score"] for b in top_b], color=cols, alpha=0.88)
    for bar, b in zip(bars, top_b):
        ax2.text(bar.get_width() + 0.003, bar.get_y() + bar.get_height() / 2, f"{b['official_competition_score']:.4f} ({b['total_assembly_mass_g']:.0f}g tot, {b['p2_worst_or_90_ft']:.0f}ft)", va="center", fontsize=7.5)
    ax2.axvline(0.20, color="darkorange", ls="--", lw=1.2)
    ax2.set_yticks(y)
    ax2.set_yticklabels([f"#{b['rank']} {b['design_id']}" for b in top_b], fontsize=8)
    ax2.invert_yaxis()
    ax2.set_xlim(0.0, max(0.24, max(b["official_competition_score"] for b in top_b) * 1.35))
    ax2.set_xlabel("Official Competition Score (ft / g Total Assembly Incl. 50g Egg)")
    ax2.set_title("ICAMC 2027 Top-10 Official Competition Leaderboard")
    ax2.grid(True, axis="x", alpha=0.3)
    plt.tight_layout()
    plt.savefig(OUT_PLOT / "phase4_pareto_leaderboard.png")
    plt.close(fig)

    # Chart 2: Physical Feasibility Frontier of 0.40 ft/g & Cage+Cradle vs With-Egg Denominator
    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 5.2), dpi=180)
    for gl, ls, col_c, col_e, lbl in [(75.0, "--", "crimson", "steelblue", "75 G Conservative Egg Limit"), (85.0, "-", "darkmagenta", "teal", "85 G Cushioned Egg Limit")]:
        sub = [r for r in feas_curve if r["egg_g_limit"] == gl]
        ds = [r["outer_diameter_mm"] for r in sub]
        ax1.plot(ds, [r["score_cage_cushion_ft_g"] for r in sub], marker="o", ls=ls, color=col_c, lw=1.8, label=f"Assy Mass Only ({lbl})")
        ax1.plot(ds, [r["score_with_50g_egg_ft_g"] for r in sub], marker="s", ls=ls, color=col_e, lw=1.8, label=f"With 50g Egg ({lbl})")
    ax1.axhline(0.40, color="darkorange", ls=":", lw=1.4, label="0.40 ft/g Threshold")
    ax1.set_xlabel("Outer Exoskeleton Diameter (mm)")
    ax1.set_ylabel("Physically Feasible Score (ft / g)")
    ax1.set_title("First-Principles 0.40 ft/g Feasibility Boundary\n(Impedance-Matched Dual-Stage Shell)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=7.5)

    # RF Surrogate Sensitivity & 100-Orient Stability of Top 5 Finalists
    top5 = sorted(finalists, key=lambda r: float(r.get("official_competition_score", r["score_with_50g_egg_90pct_ft_g"])), reverse=True)[:6]
    names = [r["design_id"].replace("P4-", "") for r in top5]
    x = np.arange(len(names))
    ax2.bar(x - 0.2, [r["p2_worst100_ft"] for r in top5], width=0.25, label="Worst of 100 Orient (ft)", color="#1f77b4")
    ax2.bar(x + 0.05, [r["p2_90pct_ft"] for r in top5], width=0.25, label="90% Survival Orient (ft)", color="#2ca02c")
    ax2.bar(x + 0.30, [r["p2_mc_p10_ft"] for r in top5], width=0.25, label="Monte Carlo P10 UQ (ft)", color="#ff7f0e")
    ax2.set_xticks(x)
    ax2.set_xticklabels(names, rotation=20, ha="right", fontsize=7.5)
    ax2.set_ylabel("Intact Drop Height (ft)")
    ax2.set_title("Worst-Case Orientation & Uncertainty Robustness (Top 6)")
    ax2.grid(True, axis="y", alpha=0.3)
    ax2.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(OUT_PLOT / "phase4_100orient_and_feasibility.png")
    plt.close(fig2)


if __name__ == "__main__":
    raise SystemExit(main())
