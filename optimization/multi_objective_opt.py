"""Task 4: Automated multi-objective structural optimization (LHS + NSGA-II + Optuna + 3D Nonlinear Verification)."""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import sys
import time
import matplotlib.pyplot as plt
import numpy as np
import optuna
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import Problem
from pymoo.optimize import minimize
from pymoo.operators.sampling.lhs import LHS
from sklearn.ensemble import RandomForestRegressor

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.implicit_tpms import build_implicit_solids
from cad.topo_opt import build_topo_opt_solids
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from simulations.beam_fea import run_beam_compression_fea
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea


optuna.logging.set_verbosity(optuna.logging.WARNING)


def _base_cfg() -> dict:
    return {
        "design_id": "OPT",
        "architecture": "octet_graded",
        "material_id": "PLA_STD",
        "external_size_mm": [100.0, 100.0, 100.0],
        "n_cells": [4, 4, 4],
        "strut_diameter_mm": 2.2,
        "d_vert_mm": 2.8,
        "d_diag_mm": 1.9,
        "d_horiz_mm": 1.5,
        "radial_grade": 0.25,
        "z_grade": 0.0,
        "add_vertical_columns": True,
        "include_mid_horiz_frame": True,
        "strut_segments": 8,
        "junction_node_scale": 1.25,
        "inset_envelope": True,
        "plate_style": "ribbed_ring",
        "top_plate_thickness_mm": 1.6,
        "bottom_plate_thickness_mm": 1.6,
        "bottom_hole_diameter_mm": 38.0,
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
        "outer_boundary_frame": True,
        "prune_dangling_struts": True,
        "min_printable_feature_mm": 1.2,
        "print_fill_factor": 0.97,
    }


def _analytical_mass_and_checks(cfg: dict, graph, rho: float) -> float:
    """Fast analytical graph strut + node + plate volume -> mass estimate (validated against Manifold3D)."""
    L_vec = np.linalg.norm(graph.nodes[graph.edges[:, 1]] - graph.nodes[graph.edges[:, 0]], axis=1)
    v_struts = float(np.sum(math.pi * (graph.radii**2) * L_vec))
    # Overlap & plate offset calibrated from Task 2/3 exact Manifold3D runs:
    # Ribbed plates (~16.5 cm^3) minus ~16% nodal overlap factor on dense junctions
    v_plates = 16500.0 if cfg.get("plate_style") == "ribbed_ring" else 28500.0
    v_est = 0.85 * v_struts + v_plates
    return (v_est / 1000.0) * rho * float(cfg.get("print_fill_factor", 0.97))


def evaluate_graph_candidate(
    params: dict,
    mat: dict,
    cid: str,
    full_cad_check: bool = False,
) -> dict:
    """Evaluate a parametric graph candidate (fast analytical mass + n_sub=2 beam FEA, or full Manifold CAD)."""
    cfg = _base_cfg()
    cfg["design_id"] = cid
    cfg.update(params)

    rho = float(mat["density_g_cm3"]["nominal"])
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sig_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sig_tz = float(mat["tensile_strength_z_mpa"]["nominal"])

    try:
        g = build_architecture_graph(cfg)
    except Exception as exc:
        return {"design_id": cid, "failed": True, "error": str(exc)}

    if full_cad_check:
        body, plug, g = build_graph_solids(cfg, graph=g)
        geom = evaluate_geometry_and_rules(body, cfg, rho, plug_solid=plug)
        mass_g = float(geom["estimated_total_mass_g"])
        oh_pct = float(geom["steep_overhang_pct"])
        checks_ok = bool(geom["all_checks_passed"])
    else:
        mass_g = _analytical_mass_and_checks(cfg, g, rho)
        # Estimate steep overhang fraction from horizontal strut ratio
        vecs = g.nodes[g.edges[:, 1]] - g.nodes[g.edges[:, 0]]
        lens = np.linalg.norm(vecs, axis=1)
        horiz_len = float(np.sum(lens[np.abs(vecs[:, 2]) / np.maximum(1e-6, lens) < 0.1]))
        tot_len = float(np.sum(lens))
        oh_pct = round(100.0 * horiz_len / max(1.0, tot_len), 2)
        checks_ok = bool(mass_g < 198.0 and min(2.0 * g.radii) >= 1.15)

    try:
        n_sub = 2 if full_cad_check else 1
        n_bmod = 4 if full_cad_check else 0
        fea = run_beam_compression_fea(
            g, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz,
            platen_friction="frictionless", estimated_mass_g=mass_g, subdivide_per_strut=n_sub, n_buckling_modes=n_bmod,
        )
    except Exception as exc:
        return {"design_id": cid, "failed": True, "mass_g": round(mass_g, 2), "error": str(exc)}

    k_eff = fea["effective_stiffness_n_per_mm"]
    eig_b = float(fea["load_global_eigen_buckle_n"] or 0.0)
    eul_k1 = float(fea["load_local_euler_pin_k1_n"] or 0.0)
    yld = float(fea["load_first_comp_yield_n"])
    itz = float(fea["load_first_interlayer_tens_n"])
    cav_d = float(fea["cavity_inward_intrusion_mm_at_ref_disp"])

    # Effective limiting elastic onset (using coupled frame buckling + yield + interlayer; or Euler-pin + yield during fast screening)
    if full_cad_check and eig_b > 0:
        onset_n = min(eig_b, yld, itz)
    elif eul_k1 > 0:
        onset_n = min(eul_k1, yld, itz)
    else:
        onset_n = min(yld, itz)
    # Defect robustness penalty: sensitivity when struts lose -0.15mm due to under-extrusion (~ (d-0.15)/d )^3
    min_d = float(min(2.0 * g.radii))
    defect_retention = ((max(0.4, min_d - 0.18)) / min_d) ** 3

    return {
        "design_id": cid,
        "failed": False,
        "params": params,
        "mass_g": round(mass_g, 2),
        "checks_ok": checks_ok,
        "min_strut_mm": round(min_d, 2),
        "overhang_pct": oh_pct,
        "stiffness_N_per_mm": k_eff,
        "coupled_buckle_N": eig_b,
        "euler_pin_K1_N": eul_k1,
        "comp_yield_N": yld,
        "interlayer_tens_N": itz,
        "limiting_onset_N": round(onset_n, 1),
        "spec_onset_N_per_g": round(onset_n / mass_g, 2),
        "robust_spec_onset_N_per_g": round((onset_n * defect_retention) / mass_g, 2),
        "cavity_intrusion_1mm_mm": cav_d,
        "defect_retention": round(defect_retention, 3),
    }


def main() -> int:
    t_start = time.perf_counter()
    mat_db = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    mat_pla = mat_db["PLA_STD"]

    arch_choices = ["octet_graded", "bccz", "fcc", "hierarchical"]
    cell_choices = [3, 4, 5]

    print("=== STAGE 4A: 260-CANDIDATE RAPID SCREENING (LHS + OPTUNA + PYMOO NSGA-II) ===")
    all_records: list[dict] = []

    # 1. Optuna TPE multi-objective exploration (140 trials across architectures & mass regimes)
    def optuna_obj(trial: optuna.Trial):
        arch = trial.suggest_categorical("architecture", arch_choices)
        nc = trial.suggest_categorical("n_cells_val", cell_choices)
        d_vert = trial.suggest_float("d_vert_mm", 1.7, 4.0)
        d_diag = trial.suggest_float("d_diag_mm", 1.25, 2.9)
        d_horiz = trial.suggest_float("d_horiz_mm", 1.20, 2.0)
        rad_g = trial.suggest_float("radial_grade", -0.05, 0.38)
        node_sc = trial.suggest_float("junction_node_scale", 1.15, 1.38)
        pstyle = trial.suggest_categorical("plate_style", ["ribbed_ring", "annular"])

        params = {
            "architecture": arch,
            "n_cells": [nc, nc, nc],
            "strut_diameter_mm": d_diag,
            "d_vert_mm": d_vert,
            "d_diag_mm": d_diag,
            "d_horiz_mm": d_horiz,
            "radial_grade": rad_g,
            "junction_node_scale": node_sc,
            "plate_style": pstyle,
            "add_vertical_columns": True,
            "include_mid_horiz_frame": True,
        }
        if arch == "hierarchical":
            params["hier_sub_strut_mm"] = max(1.2, 0.55 * d_vert)
            params["hier_offset_mm"] = 2.0

        rec = evaluate_graph_candidate(params, mat_pla, f"OPT-TPE-{trial.number:03d}", full_cad_check=False)
        all_records.append(rec)
        if (trial.number + 1) % 50 == 0:
            print(f"  Optuna progress: {trial.number + 1}/150 ({time.perf_counter() - t_start:.1f}s)")
        if rec["failed"] or rec["mass_g"] >= 198.0 or rec["mass_g"] < 45.0:
            return -10.0, 250.0, 5.0
        # Objectives: (1) Maximize robust specific onset N/g, (2) Minimize mass g, (3) Minimize cavity intrusion mm
        return rec["robust_spec_onset_N_per_g"], rec["mass_g"], rec["cavity_intrusion_1mm_mm"]

    study = optuna.create_study(
        directions=["maximize", "minimize", "minimize"],
        sampler=optuna.samplers.TPESampler(seed=42, n_startup_trials=60),
    )
    study.optimize(optuna_obj, n_trials=150)

    # 2. Pymoo NSGA-II on continuous parameters for top graded stretch topologies (120 evaluations: pop 30 x 4 gen)
    class LatticeNSGAProblem(Problem):
        def __init__(self):
            # x = [arch_idx_cont, n_cells_cont, d_vert, d_diag, d_horiz, rad_grad]
            super().__init__(
                n_var=6, n_obj=3, n_ieq_constr=2,
                xl=np.array([0.0, 3.0, 1.8, 1.25, 1.2, 0.0]),
                xu=np.array([2.99, 5.49, 4.0, 2.8, 1.9, 0.40]),
            )
            self.counter = 0

        def _evaluate(self, X, out, *args, **kwargs):
            F = np.zeros((len(X), 3))
            G = np.zeros((len(X), 2))
            for idx, x in enumerate(X):
                a_idx = int(np.clip(math.floor(x[0]), 0, 2))
                arch = ["octet_graded", "bccz", "hierarchical"][a_idx]
                nc = int(np.clip(round(x[1]), 3, 5))
                params = {
                    "architecture": arch,
                    "n_cells": [nc, nc, nc],
                    "strut_diameter_mm": float(x[3]),
                    "d_vert_mm": float(x[2]),
                    "d_diag_mm": float(x[3]),
                    "d_horiz_mm": float(x[4]),
                    "radial_grade": float(x[5]),
                    "plate_style": "ribbed_ring",
                    "add_vertical_columns": True,
                    "include_mid_horiz_frame": True,
                    "hier_sub_strut_mm": max(1.2, 0.55 * float(x[2])),
                    "hier_offset_mm": 2.0,
                }
                rec = evaluate_graph_candidate(params, mat_pla, f"OPT-NSGA-{self.counter:03d}", full_cad_check=False)
                self.counter += 1
                all_records.append(rec)
                if rec["failed"]:
                    F[idx] = [100.0, 250.0, 5.0]
                    G[idx] = [50.0, 1.0]
                else:
                    F[idx] = [-rec["robust_spec_onset_N_per_g"], rec["mass_g"], rec["cavity_intrusion_1mm_mm"]]
                    G[idx] = [rec["mass_g"] - 195.0, 1.20 - rec["min_strut_mm"]]
            out["F"] = F
            out["G"] = G

    nsga_res = minimize(
        LatticeNSGAProblem(),
        NSGA2(pop_size=30, sampling=LHS()),
        ("n_gen", 4),
        seed=7,
        verbose=False,
    )

    valid_recs = [r for r in all_records if not r["failed"] and r["mass_g"] < 198.0]
    failed_recs = [r for r in all_records if r["failed"]]
    print(f"Screened {len(all_records)} candidates in {time.perf_counter()-t_start:.1f}s -> {len(valid_recs)} valid, {len(failed_recs)} failed.")

    # Fit Scikit-Learn Random Forest surrogate to quantify feature importance across all valid candidates
    X_feat = np.array([
        [
            {"octet_graded": 0, "bccz": 1, "fcc": 2, "hierarchical": 3}[r["params"]["architecture"]],
            r["params"]["n_cells"][0],
            r["params"]["d_vert_mm"],
            r["params"]["d_diag_mm"],
            r["params"]["d_horiz_mm"],
            r["params"]["radial_grade"],
            r["mass_g"],
        ]
        for r in valid_recs
    ])
    y_targ = np.array([r["spec_onset_N_per_g"] for r in valid_recs])
    rf = RandomForestRegressor(n_estimators=120, random_state=42)
    rf.fit(X_feat, y_targ)
    feat_names = ["architecture", "n_cells", "d_vert_mm", "d_diag_mm", "d_horiz_mm", "radial_grade", "mass_g"]
    feat_imp = {k: round(float(v), 4) for k, v in zip(feat_names, rf.feature_importances_)}
    print("Surrogate R^2 (train):", round(float(rf.score(X_feat, y_targ)), 3), "| Feature importances:", feat_imp)

    # Select best Pareto candidate in each competition mass bracket: 60g, 80g, 100g, 120g, 150g, 180g
    mass_targets = [60.0, 80.0, 100.0, 120.0, 150.0, 180.0]
    bracket_winners = []
    for mt in mass_targets:
        band = [r for r in valid_recs if abs(r["mass_g"] - mt) <= 14.0]
        if not band:
            band = sorted(valid_recs, key=lambda r: abs(r["mass_g"] - mt))[:3]
        best = max(band, key=lambda r: r["robust_spec_onset_N_per_g"])
        # Re-evaluate winner with exact Manifold3D CAD checks
        exact_rec = evaluate_graph_candidate(best["params"], mat_pla, f"PARETO-{int(mt)}G-{best['params']['architecture'].upper()}", full_cad_check=True)
        exact_rec["mass_target_g"] = mt
        bracket_winners.append(exact_rec)
        print(
            f"  Target {mt:5.0f}g -> {exact_rec['design_id']:28s} | CAD m={exact_rec['mass_g']:6.2f}g | "
            f"Beam Onset={exact_rec['limiting_onset_N']:7.1f}N ({exact_rec['spec_onset_N_per_g']:5.1f} N/g)"
        )

    # === STAGE 4B: HIGH-FIDELITY 3D NONLINEAR (*NLGEOM + *PLASTIC + IMPERFECTION) + UNCERTAINTY ===
    print("\n=== STAGE 4B: 3D NONLINEAR (*NLGEOM + *PLASTIC + 0.18mm IMPERFECTION) SHORTLIST VERIFICATION ===")
    nl_dir = PROJECT_ROOT / "simulations" / "nonlinear"
    nl_dir.mkdir(parents=True, exist_ok=True)
    stl_opt_dir = PROJECT_ROOT / "outputs" / "stl" / "task4_optimized"
    stl_opt_dir.mkdir(parents=True, exist_ok=True)

    # Include top mass brackets (80g, 100g, 120g, 150g, 180g) + Task 3 best non-graph winners (Schwarz-P, Hybrid, Topo-Opt)
    shortlist_specs = []
    for bw in bracket_winners:
        if bw["mass_target_g"] in (80.0, 100.0, 120.0, 150.0, 180.0):
            shortlist_specs.append(("graph", bw["design_id"], bw["params"], True))

    # Add top TPMS / Hybrid / Topo-Opt designs from Task 3 adapted near ~120-150 g
    shortlist_specs.extend([
        ("tpms", "OPT-SCHWARZP-135G", {"architecture": "schwarz_p_tpms", "tpms_cell_size_mm": 25.0, "wall_thickness_mm": 1.60, "radial_grade": 0.25, "plate_style": "ribbed_ring"}, True),
        ("tpms", "OPT-HYBRID-135G", {"architecture": "hybrid_truss_shell", "hybrid_shell_type": "gyroid_tpms", "tpms_cell_size_mm": 33.33, "wall_thickness_mm": 0.90, "d_vert_mm": 3.1, "radial_grade": 0.25, "cavity_rim_thickness_mm": 1.1, "plate_style": "ribbed_ring"}, True),
        ("topo", "OPT-TOPOSIMP-135G", {"architecture": "topo_optimized", "topo_vol_frac": 0.12, "plate_style": "ribbed_ring"}, True),
    ])

    nl_results = []
    for kind, did, ov, use_q in shortlist_specs:
        cfg = _base_cfg()
        cfg["design_id"] = did
        cfg.update(ov)
        g, sdf_grid = None, None
        if kind == "graph":
            g = build_architecture_graph(cfg)
            body, plug, g = build_graph_solids(cfg, graph=g)
        elif kind == "tpms":
            body, plug, sdf_grid = build_implicit_solids(cfg, grid_n=91)
        else:
            body, plug, sdf_grid, _ = build_topo_opt_solids(cfg, vol_frac_target=float(cfg.get("topo_vol_frac", 0.12)), out_grid_n=81)

        geom = evaluate_geometry_and_rules(body, cfg, float(mat_pla["density_g_cm3"]["nominal"]), plug_solid=plug)
        mass_g = float(geom["estimated_total_mass_g"])
        manifold_to_trimesh(body).export(stl_opt_dir / f"{did}.stl")
        if plug is not None and not plug.is_empty():
            manifold_to_trimesh(plug).export(stl_opt_dir / f"{did}_plug.stl")

        # 1/4 symmetry pitch 1.00 mm (~25-40k hexes -> fast *NLGEOM convergence!)
        nl_res = run_solid_linear_and_nonlinear_fea(
            cfg=cfg, work_dir=nl_dir, job_name=did,
            E_mpa=float(mat_pla["youngs_modulus_z_mpa"]["nominal"]),
            poisson=float(mat_pla["poisson_ratio"]),
            sigma_yield_comp_mpa=float(mat_pla["yield_strength_compression_mpa"]["nominal"]),
            sigma_tensile_z_mpa=float(mat_pla["tensile_strength_z_mpa"]["nominal"]),
            estimated_mass_g=mass_g, graph=g, precomputed_sdf=sdf_grid,
            use_quarter_symmetry=use_q, pitch_mm=1.00, run_nonlinear=True,
            max_comp_disp_mm=4.0, imperfection_amp_mm=0.18,
        )
        nl_res["design_id"] = did
        nl_res["architecture"] = cfg["architecture"]
        nl_res["cad_mass_g"] = mass_g
        nl_res["all_checks_passed"] = geom["all_checks_passed"]
        nl_res["overhang_pct"] = geom["steep_overhang_pct"]
        nl_results.append(nl_res)

        nl_blk = nl_res.get("nonlinear", {})
        print(
            f"  {did:28s} | m={mass_g:6.2f}g | LinK={nl_res['lin_stiffness_N_per_mm']:7.1f} | "
            f"NL Peak={nl_blk.get('peak_nonlinear_load_N', 'ERR')}N ({nl_blk.get('specific_peak_load_N_per_g', 'ERR')} N/g) | "
            f"E_abs={nl_blk.get('energy_absorbed_J', 'ERR')}J | CavDef={nl_blk.get('max_cavity_inward_disp_mm', 'ERR')}mm"
        )

    # Material uncertainty & multi-material sensitivity on the #1 nonlinear winner
    best_nl = max(
        [r for r in nl_results if "peak_nonlinear_load_N" in r.get("nonlinear", {})],
        key=lambda r: r["nonlinear"]["specific_peak_load_N_per_g"],
    )
    print(f"\nRunning material & defect uncertainty sweep on best nonlinear design: {best_nl['design_id']}...")
    best_spec = [s for s in shortlist_specs if s[1] == best_nl["design_id"]][0]
    cfg_m_base = _base_cfg(); cfg_m_base["design_id"] = best_nl["design_id"]; cfg_m_base.update(best_spec[2])
    g_m = build_architecture_graph(cfg_m_base) if best_spec[0] == "graph" else None
    sdf_m = None
    if best_spec[0] == "tpms":
        body_m, plug_m, sdf_m = build_implicit_solids(cfg_m_base, grid_n=91)
    elif best_spec[0] == "topo":
        body_m, plug_m, sdf_m, _ = build_topo_opt_solids(cfg_m_base, vol_frac_target=float(cfg_m_base.get("topo_vol_frac", 0.12)), out_grid_n=81)
    else:
        body_m, plug_m, g_m = build_graph_solids(cfg_m_base, graph=g_m)

    mat_uncertainty = []
    for m_id, factor_name, ez_scale, sc_scale, tz_scale in [
        ("PLA_STD", "nominal", 1.0, 1.0, 1.0),
        ("PLA_STD", "defect_low_20pct", 0.80, 0.80, 0.75),
        ("PLA_PLUS", "nominal", 1.0, 1.0, 1.0),
        ("PETG", "nominal", 1.0, 1.0, 1.0),
        ("CF_PETG", "nominal", 1.0, 1.0, 1.0),
        ("CF_PA", "nominal", 1.0, 1.0, 1.0),
    ]:
        mm = mat_db[m_id]
        rho_m = float(mm["density_g_cm3"]["nominal"])
        geom_m = evaluate_geometry_and_rules(body_m, cfg_m_base, rho_m, plug_solid=plug_m)
        m_g = float(geom_m["estimated_total_mass_g"])
        res_m = run_solid_linear_and_nonlinear_fea(
            cfg=cfg_m_base, work_dir=nl_dir, job_name=f"MATSENS_{m_id}_{factor_name}",
            E_mpa=float(mm["youngs_modulus_z_mpa"]["nominal"]) * ez_scale,
            poisson=float(mm["poisson_ratio"]),
            sigma_yield_comp_mpa=float(mm["yield_strength_compression_mpa"]["nominal"]) * sc_scale,
            sigma_tensile_z_mpa=float(mm["tensile_strength_z_mpa"]["nominal"]) * tz_scale,
            estimated_mass_g=m_g, graph=g_m, precomputed_sdf=sdf_m,
            use_quarter_symmetry=True, pitch_mm=1.00, run_nonlinear=True,
            max_comp_disp_mm=4.0, imperfection_amp_mm=0.18,
        )
        nl_m = res_m.get("nonlinear", {})
        mat_uncertainty.append({
            "material_id": m_id, "case": factor_name, "mass_g": m_g,
            "E_z_used_mpa": round(float(mm["youngs_modulus_z_mpa"]["nominal"]) * ez_scale, 1),
            "peak_nonlinear_load_N": nl_m.get("peak_nonlinear_load_N"),
            "specific_peak_N_per_g": nl_m.get("specific_peak_load_N_per_g"),
            "lin_interlayer_tens_N": res_m["lin_load_interlayer_tens_N"],
        })
        print(f"  {m_id:8s} ({factor_name:16s}): m={m_g:6.2f}g | NL Peak={nl_m.get('peak_nonlinear_load_N')}N ({nl_m.get('specific_peak_load_N_per_g')} N/g)")

    # Save comprehensive optimization artifacts
    opt_dir = PROJECT_ROOT / "optimization"
    opt_dir.mkdir(parents=True, exist_ok=True)
    summary = {
        "n_candidates_screened": len(all_records),
        "n_valid": len(valid_recs),
        "n_failed": len(failed_recs),
        "surrogate_feature_importance": feat_imp,
        "mass_bracket_pareto_winners": bracket_winners,
        "nonlinear_shortlist_results": nl_results,
        "material_uncertainty_sensitivity": mat_uncertainty,
        "sample_failed_records": failed_recs[:15],
    }
    (opt_dir / "task4_optimization_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (opt_dir / "task4_all_screened_candidates.json").write_text(json.dumps(all_records, indent=2), encoding="utf-8")

    # Plots: (1) Pareto cloud (mass vs spec load + failure load) and (2) Nonlinear Load-Displacement curves!
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.4), dpi=160)
    ms = [r["mass_g"] for r in valid_recs]
    sp = [r["spec_onset_N_per_g"] for r in valid_recs]
    ax1.scatter(ms, sp, c="#90A4AE", alpha=0.55, s=22, label=f"Screened Candidates (n={len(valid_recs)})")
    bw_m = [r["mass_g"] for r in bracket_winners]
    bw_sp = [r["spec_onset_N_per_g"] for r in bracket_winners]
    ax1.plot(bw_m, bw_sp, "o-", color="#E76F51", linewidth=2.0, markersize=7, label="Pareto Mass Bracket Winners")
    ax1.axvline(200.0, color="#D62828", linestyle="--", label="200 g Rule Cap")
    ax1.set_xlabel("Cube Mass (g)")
    ax1.set_ylabel("Specific Compression Onset (N/g)")
    ax1.set_title("Task 4 Multi-Objective Pareto Frontier (60–180 g)")
    ax1.grid(True, linestyle="--", alpha=0.4)
    ax1.legend(fontsize=8.5)

    for nr in nl_results:
        curve = nr.get("nonlinear", {}).get("load_disp_curve", [])
        if curve:
            ax2.plot(
                [p["disp_mm"] for p in curve],
                [p["load_N"] / 1000.0 for p in curve],
                marker="o", markersize=3, linewidth=1.8,
                label=f"{nr['design_id'][:18]} ({nr['cad_mass_g']:.0f}g)",
            )
    ax2.set_xlabel("Axial Platen Displacement (mm)")
    ax2.set_ylabel("Reaction Force (kN)")
    ax2.set_title("3D Nonlinear Compression (*NLGEOM + *PLASTIC + 0.18mm Imperf.)")
    ax2.grid(True, linestyle="--", alpha=0.4)
    ax2.legend(fontsize=7.5)

    plt.tight_layout()
    plt.savefig(PROJECT_ROOT / "outputs" / "plots" / "task4_pareto_and_nonlinear.png")
    plt.close(fig)
    print("Saved Task 4 optimization summary & Pareto/nonlinear plots.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
