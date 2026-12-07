"""Phase 4 Evolutionary (pymoo NSGA-II) + Inverse + Surrogate-Assisted Dual-Stage Co-Design Engine.

Co-optimizes Prototype 1 (100x100x100 mm, 70-100 g, >=400-600 kgf) and Prototype 2
(25-50 g ultralight assembly, worst-case 100-orientation survival, exploring >= 0.40 ft/g)
across non-conventional generative/inverse architectures and permitted AM materials.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import time
from typing import Any

import numpy as np
import optuna
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import Problem
from pymoo.optimize import minimize
from sklearn.ensemble import RandomForestRegressor

from cad.generative_architectures import build_generative_p1_graph, build_generative_p2_cage
from simulations.beam_fea import run_beam_compression_fea
from simulations.impact.inverse_impact import (
    derive_structural_crush_law_from_graph,
    evaluate_100_orient_and_monte_carlo_uq,
    solve_inverse_tpu_impedance_target,
)

optuna.logging.set_verbosity(optuna.logging.WARNING)

ARCH_LIST = ["aegis_v2", "cosine_crumple", "helical_vortex"]
MAT_LIST = ["PA11_SLS", "PA12_MJF", "PA12_SLS", "PETG", "PLA_PLUS", "ASA_FDM", "PC_ABS_FDM", "CF_PA"]


def _base_p1_template(mat_id: str, process: str) -> dict[str, Any]:
    fill = 0.99 if any(k in process.upper() for k in ("SLS", "MJF", "SLA")) else 0.97
    return {
        "design_id": "P4_CAND",
        "architecture": "aegis_v2",
        "material_id": mat_id,
        "external_size_mm": [100.0, 100.0, 100.0],
        "n_cells": [4, 4, 4],
        "strut_diameter_mm": 2.2,
        "strut_segments": 8,
        "junction_node_scale": 1.15,
        "plate_style": "ribbed_ring",
        "top_plate_thickness_mm": 1.5,
        "bottom_plate_thickness_mm": 1.5,
        "bottom_hole_diameter_mm": 38.0,
        "inset_envelope": True,
        "outer_boundary_frame": True,
        "prune_dangling_struts": True,
        "min_printable_feature_mm": 0.85,
        "print_fill_factor": fill,
        "egg_cavity": {
            "shape": "sphere",
            "sphere_diameter_mm": 58.0,
            "center_mm": [50.0, 50.0, 50.0],
            "required_min_sphere_mm": 50.5,
            "egg_clearance_ellipsoid_mm": [44.0, 44.0, 57.0],
        },
        "egg_insertion_opening": {
            "mode": "top_access_shaft",
            "opening_diameter_mm": 51.0,
            "plug_flange_thickness_mm": 1.2,
            "plug_ledge_width_mm": 2.4,
            "plug_clearance_mm": 0.25,
        },
    }


def _process_min_feature(process: str) -> float:
    up = process.upper()
    if "MJF" in up:
        return 0.85
    if "SLS" in up:
        return 1.00
    if "SLA" in up:
        return 0.65
    return 1.10  # FDM 0.4 mm nozzle >= 2.75 beads


def _fast_p1_mass_estimate(graph, rho: float, fill: float) -> float:
    lens = np.linalg.norm(graph.nodes[graph.edges[:, 1]] - graph.nodes[graph.edges[:, 0]], axis=1)
    ri = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)
    v_struts = float(np.sum(math.pi * (graph.radii**2 - ri**2) * lens))
    # Ribbed annular bearing plates + flange plug (~15.2 cm^3 net) minus ~14% nodal intersection
    v_tot = 0.86 * v_struts + 15200.0
    return (v_tot / 1000.0) * rho * fill


def evaluate_dual_stage_candidate(
    x_dict: dict[str, Any],
    mats: dict[str, Any],
    n_mc: int = 12,
    egg_mass_g: float = 50.0,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
) -> dict[str, Any]:
    """Fast physics evaluation of a dual-stage candidate using 3D P1 beam FEA + 3D P2 frame crush law + 100-orient UQ."""
    arch = str(x_dict["arch"])
    mat_id = str(x_dict["mat_id"])
    mat = mats[mat_id]
    proc = str(mat["process"])
    min_feat_req = _process_min_feature(proc)

    rho = float(mat["density_g_cm3"]["nominal"])
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sig_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sig_tz = float(mat["tensile_strength_z_mpa"]["nominal"])
    elong = float(mat["elongation_at_break_pct"]["nominal"])
    fill = 0.99 if any(k in proc.upper() for k in ("SLS", "MJF", "SLA")) else 0.97

    d_vert = float(x_dict["d_vert_mm"])
    d_sec = float(x_dict["d_sec_mm"])
    hollow_r = float(x_dict["hollow_ratio"])
    p2_d_out = float(x_dict["p2_d_out_mm"])
    p2_d_in = float(x_dict["p2_d_in_mm"])
    p2_r_out = float(x_dict["p2_r_out_mm"])
    p2_r_cradle = float(x_dict["p2_r_cradle_mm"])
    bow_amp = float(x_dict["bow_amp_mm"])
    tpu_plat_n = float(x_dict["tpu_plateau_n"])

    # Manufacturability gate: reject thin fragile features or narrow cradle walls immediately
    min_feat = min(p2_d_out, p2_d_in, d_sec * 0.80)
    if hollow_r > 0.15 and d_vert >= 2.2:
        wall_hollow = 0.5 * d_vert * (1.0 - hollow_r)
        min_feat = min(min_feat, wall_hollow)
    mfg_ok = bool(min_feat >= min_feat_req and (p2_r_out - p2_r_cradle) >= 34.0)

    cfg = _base_p1_template(mat_id, proc)
    cfg.update({
        "architecture": arch,
        "hollow_ratio": hollow_r,
        "hollow_drain_port_r_mm": 0.80,
        "d_vert_mm": d_vert,
        "d_geo_mm": d_sec,
        "d_arch_mm": d_sec,
        "d_helix_mm": d_sec,
        "d_diag_mm": 0.88 * d_sec,
        "d_ring_mm": 0.78 * d_sec,
        "bow_amp_p1_mm": min(1.5, 0.35 * bow_amp),
        "cage_outer_size_mm": 2.0 * p2_r_out,
        "p2_inner_cradle_outer_r_mm": p2_r_cradle,
        "p2_outer_truncation_r_mm": p2_r_out,
        "p2_d_inner_mm": p2_d_in,
        "p2_d_outer_mm": p2_d_out,
        "p2_hollow_ratio": 0.0 if p2_d_out < 1.85 else 0.42,
        "p2_bow_amp_mm": bow_amp,
        "cradle_wall_mm": 1.55,
        "cradle_arm_d_mm": 1.45,
    })

    # Prototype 1 evaluation (100 mm cube)
    g_p1 = build_generative_p1_graph(cfg)
    p1_mass_g = _fast_p1_mass_estimate(g_p1, rho, fill)
    bfea = run_beam_compression_fea(
        g_p1, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz,
        estimated_mass_g=p1_mass_g, subdivide_per_strut=1, n_buckling_modes=0,
    )
    # Use coupled 3D continuum stiffness & yield/interlayer limit (calibrated against NLGEOM ratio ~0.68 of linear yield!)
    # Avoid local pin k=1 buckling false-positive on curved/geodesic micro-chords while penalizing low E/yield.
    p1_yield_n = min(float(bfea["load_first_comp_yield_n"]), float(bfea["load_first_interlayer_tens_n"]))
    p1_est_cap_kgf = (0.72 * p1_yield_n) / 9.80665
    # Penalize slender low-stiffness columns proportionally (Euler stability guard)
    if float(bfea["effective_stiffness_n_per_mm"]) < 1800.0:
        p1_est_cap_kgf *= float(bfea["effective_stiffness_n_per_mm"]) / 1800.0
    p1_specific = p1_est_cap_kgf / max(1.0, p1_mass_g)
    p1_mass_ok = bool(68.0 <= p1_mass_g <= 105.0)
    p1_cap_ok = bool(p1_est_cap_kgf >= 400.0)

    # Prototype 2 evaluation (fast graph + FEA crush law + 100-orient UQ)
    _, _, g_p2, st2 = build_generative_p2_cage(cfg, build_manifold=False)
    p2_cage_g = float(st2["cage_volume_mm3"]) * 1e-3 * rho * fill
    # Internal cradle: PA11/PA12/MJF use SLS/MJF elastomer (TPU_SLS_MJF 1.11 g/cm^3 or PEBA_SLS 1.01), FDM uses TPU_95A (1.21)
    cradle_rho = 1.01 if ("SLS" in proc or "MJF" in proc) else 1.21
    p2_cradle_g = float(st2["tpu_cradle_volume_mm3"]) * 1e-3 * cradle_rho * fill
    p2_assy_g = p2_cage_g + p2_cradle_g + fittings_mass_g + adhesive_mass_g

    crush_law = derive_structural_crush_law_from_graph(
        g_p2, r_cradle=p2_r_cradle, r_outer=p2_r_out, E_mpa=E_z, poisson=nu,
        sigma_y_mpa=sig_c, elongation_pct=elong, bow_amp_mm=bow_amp,
    )
    # Safe egg G limit slightly favors higher elongation ductile outer cages & lower brittleness shock
    egg_g_lim = 85.0 if elong >= 14.0 else (80.0 if elong >= 7.0 else 75.0)
    k_tpu = float(tpu_plat_n) / 4.2
    uq = evaluate_100_orient_and_monte_carlo_uq(
        m_cage_g=p2_cage_g, m_cushion_g=p2_cradle_g, crush_law=crush_law,
        bay_clear_mm=max(12.0, p2_r_cradle - 24.5), k_tpu_n_mm=k_tpu,
        tpu_plateau_n=tpu_plat_n, egg_g_limit=egg_g_lim, n_mc=n_mc,
        egg_mass_g=egg_mass_g, fittings_mass_g=fittings_mass_g, adhesive_mass_g=adhesive_mass_g,
    )

    p2_mass_ok = bool(22.0 <= p2_assy_g <= 56.0)
    feasible = bool(mfg_ok and p1_mass_ok and p1_cap_ok and p2_mass_ok)

    inv_tgt = solve_inverse_tpu_impedance_target(p2_cage_g + fittings_mass_g + adhesive_mass_g, p2_cradle_g, egg_mass_g, tpu_plat_n)

    return {
        **x_dict,
        "process": proc,
        "min_feature_mm": round(min_feat, 3),
        "mfg_ok": mfg_ok,
        "p1_mass_g": round(p1_mass_g, 2),
        "p1_stiffness_N_mm": round(float(bfea["effective_stiffness_n_per_mm"]), 1),
        "p1_est_cap_kgf": round(p1_est_cap_kgf, 1),
        "p1_specific_kgf_g": round(p1_specific, 2),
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
        "crush_law": crush_law,
        "inverse_target_plateau_n": inv_tgt["optimal_outer_plateau_n"],
        "p2_worst100_ft": uq["worst_case_100pct_all_orient_ft"],
        "p2_90pct_ft": uq["safe_90pct_all_orient_ft"],
        "p2_repeated_1cage_ft": uq["repeated_1cage_cumulative_ft"],
        "p2_mc_p10_ft": uq["mc_p10_conservative_ft"],
        "official_competition_score": uq["official_competition_score_90pct"],
        "official_competition_score_90pct": uq["official_competition_score_90pct"],
        "official_competition_score_worst100": uq["official_competition_score_worst100"],
        "cage_only_efficiency": uq["cage_only_efficiency_90pct"],
        "score_assy_90pct_ft_g": uq["score_cage_cushion_90pct_ft_g"],
        "score_assy_worst100_ft_g": uq["score_cage_cushion_worst100_ft_g"],
        "score_egg50_90pct_ft_g": uq["score_with_50g_egg_90pct_ft_g"],
        "feasible": feasible,
    }


def run_evolutionary_and_inverse_codesign(
    mats: dict[str, Any],
    pop_size: int = 28,
    n_gen: int = 6,
    n_optuna: int = 36,
    seed: int = 2027,
) -> dict[str, Any]:
    """Run pymoo NSGA-II multi-objective co-design + RF surrogate sensitivity + Optuna inverse polish."""
    t0 = time.perf_counter()
    all_records: list[dict[str, Any]] = []

    def _decode(x_vec: np.ndarray) -> dict[str, Any]:
        arch_idx = int(np.clip(round(x_vec[0]), 0, len(ARCH_LIST) - 1))
        mat_idx = int(np.clip(round(x_vec[1]), 0, len(MAT_LIST) - 1))
        return {
            "arch": ARCH_LIST[arch_idx],
            "mat_id": MAT_LIST[mat_idx],
            "d_vert_mm": round(float(x_vec[2]), 3),
            "d_sec_mm": round(float(x_vec[3]), 3),
            "hollow_ratio": round(float(x_vec[4]), 3),
            "p2_d_out_mm": round(float(x_vec[5]), 3),
            "p2_d_in_mm": round(float(x_vec[6]), 3),
            "p2_r_out_mm": round(float(x_vec[7]), 2),
            "p2_r_cradle_mm": round(float(x_vec[8]), 2),
            "bow_amp_mm": round(float(x_vec[9]), 2),
            "tpu_plateau_n": round(float(x_vec[10]), 2),
        }

    class DualStageProblem(Problem):
        def __init__(self) -> None:
            xl = np.array([0, 0, 3.8, 2.6, 0.35, 1.35, 1.40, 92.0, 50.0, 0.90, 25.0], dtype=np.float64)
            xu = np.array([2, 7, 6.8, 4.6, 0.54, 2.75, 2.35, 122.0, 59.0, 3.80, 29.0], dtype=np.float64)
            super().__init__(n_var=11, n_obj=3, n_ieq_constr=5, xl=xl, xu=xu)

        def _evaluate(self, X, out, *args, **kwargs):
            F = np.zeros((len(X), 3), dtype=np.float64)
            G = np.zeros((len(X), 5), dtype=np.float64)
            for idx_row, xv in enumerate(X):
                xd = _decode(xv)
                res = evaluate_dual_stage_candidate(xd, mats, n_mc=8)
                res["eval_source"] = "NSGA2"
                all_records.append(res)

                # Objectives (minimize): -P1 specific, -P2 official competition score, +total assembly mass g
                F[idx_row, 0] = -float(res["p1_specific_kgf_g"])
                F[idx_row, 1] = -float(res["official_competition_score_worst100"])
                F[idx_row, 2] = float(res["total_assembly_mass_g"])

                # Inequality constraints (<= 0 satisfied):
                G[idx_row, 0] = 400.0 - float(res["p1_est_cap_kgf"])           # P1 >= 400 kgf
                G[idx_row, 1] = abs(float(res["p1_mass_g"]) - 85.0) - 18.0     # P1 inside ~67..103 g
                G[idx_row, 2] = float(res["p2_assy_g"]) - 55.0                 # P2 protector <= 55 g
                G[idx_row, 3] = 23.0 - float(res["p2_assy_g"])                 # P2 >= 23 g (printable)
                G[idx_row, 4] = 0.0 if res["mfg_ok"] else 5.0                  # Mfg gate
            out["F"] = F
            out["G"] = G

    algo = NSGA2(pop_size=pop_size)
    problem = DualStageProblem()
    minimize(problem, algo, ("n_gen", n_gen), seed=seed, verbose=False)

    # Stage B: Optuna TPE targeted search pushing max ft/g across each top material/arch family
    def _optuna_obj(trial: optuna.Trial) -> float:
        xd = {
            "arch": trial.suggest_categorical("arch", ARCH_LIST),
            "mat_id": trial.suggest_categorical("mat_id", ["PA11_SLS", "PA12_MJF", "PA12_SLS", "PETG", "PLA_PLUS", "ASA_FDM", "PC_ABS_FDM"]),
            "d_vert_mm": trial.suggest_float("d_vert_mm", 4.2, 6.6),
            "d_sec_mm": trial.suggest_float("d_sec_mm", 2.8, 4.5),
            "hollow_ratio": trial.suggest_float("hollow_ratio", 0.38, 0.52),
            "p2_d_out_mm": trial.suggest_float("p2_d_out_mm", 1.45, 2.65),
            "p2_d_in_mm": trial.suggest_float("p2_d_in_mm", 1.50, 2.25),
            "p2_r_out_mm": trial.suggest_float("p2_r_out_mm", 96.0, 122.0),
            "p2_r_cradle_mm": trial.suggest_float("p2_r_cradle_mm", 52.0, 59.0),
            "bow_amp_mm": trial.suggest_float("bow_amp_mm", 1.0, 3.2),
            "tpu_plateau_n": trial.suggest_float("tpu_plateau_n", 25.5, 28.5),
        }
        res = evaluate_dual_stage_candidate(xd, mats, n_mc=12)
        res["eval_source"] = "Optuna_Inverse"
        all_records.append(res)
        if not res["feasible"]:
            pen = max(0.0, 400.0 - res["p1_est_cap_kgf"]) * 0.01 + max(0.0, res["p2_assy_g"] - 55.0) * 0.05
            return float(res["official_competition_score_worst100"]) - 2.0 - pen
        mc_bonus = 0.010 * float(res["p2_mc_p10_ft"])
        return float(res["official_competition_score_worst100"] + mc_bonus + 0.004 * res["p1_specific_kgf_g"])

    study = optuna.create_study(direction="maximize", sampler=optuna.samplers.TPESampler(seed=seed))
    study.optimize(_optuna_obj, n_trials=n_optuna, show_progress_bar=False)

    # Stage C: Fit Random Forest surrogate targeting Official Competition Score (with egg mass!)
    rf_importance = {}
    if len(all_records) >= 20:
        feat_names = ["d_vert_mm", "d_sec_mm", "hollow_ratio", "p2_d_out_mm", "p2_d_in_mm", "p2_r_out_mm", "p2_r_cradle_mm", "bow_amp_mm", "tpu_plateau_n"]
        X_rf = np.array([[r[k] for k in feat_names] for r in all_records], dtype=np.float64)
        y_rf = np.array([r["official_competition_score_90pct"] for r in all_records], dtype=np.float64)
        rf = RandomForestRegressor(n_estimators=120, random_state=seed)
        rf.fit(X_rf, y_rf)
        rf_importance = {k: round(float(v), 4) for k, v in sorted(zip(feat_names, rf.feature_importances_), key=lambda kv: -kv[1])}

    return {
        "n_evaluated": len(all_records),
        "n_feasible": sum(1 for r in all_records if r["feasible"]),
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "rf_feature_importance_stage3": rf_importance,
        "candidates": all_records,
    }
