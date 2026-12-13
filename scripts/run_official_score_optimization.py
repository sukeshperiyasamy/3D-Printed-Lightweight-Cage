"""Mission Rank #1: Persistent Resumable Official-Score Optimization & High-Fidelity Verification.

Features (Tasks 3, 4, 5, 7):
  - Optuna SQLite persistent storage (`optimization/optuna_official_score.db`) + `--resume`
  - Incremental JSONL trial log & duplicate config hash caching
  - Strict optimization on OFFICIAL competition score:
        P = survived_drop_height_ft / (outer_cage + cushion + fittings + adhesive + egg_mass_g)
  - Searches all shared P1+P2 structural families: `bccz`, `topo_dual`, `aegis_v2`, `helical_vortex`, `cosine_crumple`
  - Explicit OpenCourant verification across egg masses {40, 45, 50, 55, 60} g
  - Simulation credibility checks: damping zeta sensitivity, 2x beam subdivision mesh sensitivity,
    oblique orientations, repeated 2nd drop, and biological/material uncertainty
  - First-principles + OpenCourant exploration of >0.25, >0.30, and >0.40 ft/g regimes (without drag devices)
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import optuna

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.octet_truss import LatticeGraph
from optimization.official_scoring import (
    EGG_MASS_GRID_G,
    compute_competition_metrics,
    evaluate_egg_mass_grid,
    rank_candidates_by_official_score,
)
from scripts.run_phase3_mission_rank1 import build_p2_graph_for_arch
from simulations.impact.explicit_audit import (
    CUSHION_SPECS,
    evaluate_cushion_and_eggshell,
    inspect_t01_energy_balance,
    run_audited_opencourant_drop,
    run_explicit_height_sweep,
)
from simulations.impact.inverse_impact import _run_2dof_batch, derive_structural_crush_law_from_graph

optuna.logging.set_verbosity(optuna.logging.WARNING)

G_ACCEL = 9.80665
OUT_OPT = ROOT / "optimization"
DB_PATH = OUT_OPT / "optuna_official_score.db"
TRIALS_JSONL = OUT_OPT / "official_score_trials.jsonl"
CHECKPOINT_JSON = OUT_OPT / "official_score_checkpoint.json"
SUMMARY_JSON = OUT_OPT / "official_score_optimization_summary.json"
LOGS_DIR = ROOT / "simulations" / "impact" / "official_opt_logs"
OC_DIR = ROOT / "simulations" / "impact" / "official_opt_oc"

# Hardware retention allowance for Prototype 2 drop assemblies (monolithic cradle seating adhesive + retaining tie)
DEFAULT_FITTINGS_G = 0.80
DEFAULT_ADHESIVE_G = 0.20

SEARCH_ARCHS = ["bccz", "topo_dual", "aegis_v2", "helical_vortex", "cosine_crumple"]
SEARCH_MATS = ["PA11_SLS", "ASA_FDM", "PETG", "PA12_MJF", "PLA_PLUS"]
SEARCH_CUSHIONS = ["serpentine", "tensegrity", "honeycomb", "gyroid"]


def _config_hash(cfg: dict[str, Any], mat_id: str, cush: str) -> str:
    payload = {
        "arch": cfg["architecture"],
        "mat": mat_id,
        "cush": cush,
        "od": round(float(cfg["cage_outer_size_mm"]), 1),
        "bay": round(float(cfg["p2_inner_cradle_outer_r_mm"]), 1),
        "di": round(float(cfg["p2_d_inner_mm"]), 2),
        "do": round(float(cfg["p2_d_outer_mm"]), 2),
        "hr": round(float(cfg.get("p2_hollow_ratio", 0.0)), 2),
        "bow": round(float(cfg.get("p2_bow_amp_mm", 2.0)), 2),
        "ps": round(float(cfg.get("tpu_plateau_scale", 1.0)), 2),
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:16]


def _subdivide_graph_beams(graph: LatticeGraph, n_sub: int = 3) -> LatticeGraph:
    """Subdivide every lattice strut into n_sub equal segments for mesh-convergence verification."""
    nodes = list(graph.nodes.copy())
    new_edges = []
    new_radii = []
    new_inner = []
    ir = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)
    for (u, v), ro, ri in zip(graph.edges, graph.radii, ir):
        p0, p1 = nodes[int(u)], nodes[int(v)]
        prev = int(u)
        for k_s in range(1, n_sub):
            pt = p0 + (k_s / float(n_sub)) * (p1 - p0)
            m_idx = len(nodes)
            nodes.append(pt)
            new_edges.append([prev, m_idx])
            new_radii.append(float(ro))
            new_inner.append(float(ri))
            prev = m_idx
        new_edges.append([prev, int(v)])
        new_radii.append(float(ro))
        new_inner.append(float(ri))
    return LatticeGraph(
        nodes=np.asarray(nodes, dtype=np.float64),
        edges=np.asarray(new_edges, dtype=np.int64),
        radii=np.asarray(new_radii, dtype=np.float64),
        inner_radii=np.asarray(new_inner, dtype=np.float64) if graph.inner_radii is not None else None,
        node_tags=None,
    )


def _load_existing_trial_cache() -> dict[str, dict[str, Any]]:
    cache: dict[str, dict[str, Any]] = {}
    if TRIALS_JSONL.exists():
        for line in TRIALS_JSONL.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
                h = rec.get("config_hash")
                if h and rec.get("status") != "FAILED":
                    cache[h] = rec
            except Exception:
                continue
    return cache


def _append_trial_log(rec: dict[str, Any]) -> None:
    with TRIALS_JSONL.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec) + "\n")


def _process_min_feature(mat_id: str) -> float:
    if "MJF" in mat_id:
        return 0.85
    if "SLS" in mat_id:
        return 1.00
    return 1.15


def run_optuna_official_score_search(
    mats: dict[str, Any],
    n_trials: int,
    n_jobs: int,
    seed: int,
    resume: bool,
    height_cap_ft: float | None = None,
) -> list[dict[str, Any]]:
    """Run checkpointed Optuna TPE search maximizing official_competition_score.

    With ``height_cap_ft`` (WS-C light-cage mode) the study, trial log and objective are separate:
    heights are swept only up to the venue cap, scores use min(H, cap), the search is limited to the
    TOPO_DUAL family (keeps the P1-TD-012 pairing) on MJF/SLS nylon, and lighter cages are favoured.
    """
    storage_url = f"sqlite:///{DB_PATH.as_posix()}"
    capped = height_cap_ft is not None
    study_name = f"icamc2027_light_cap{int(height_cap_ft)}ft_v1" if capped else "icamc2027_official_score_v1"
    archs = ["topo_dual"] if capped else SEARCH_ARCHS
    mats_space = ["PA12_MJF", "PA11_SLS"] if capped else SEARCH_MATS
    cushions = ["tensegrity", "serpentine"] if capped else SEARCH_CUSHIONS
    sweep_heights = tuple(float(h) for h in range(4, int(height_cap_ft) + 1, 2)) if capped else (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0)
    prot_limit_g = 58.0 if capped else 85.0
    if capped and not resume and TRIALS_JSONL.exists():
        TRIALS_JSONL.unlink()
    if not resume and not capped:
        if DB_PATH.exists():
            DB_PATH.unlink()
        if TRIALS_JSONL.exists():
            TRIALS_JSONL.unlink()

    study = optuna.create_study(
        study_name=study_name,
        storage=storage_url,
        load_if_exists=True,
        direction="maximize",
        sampler=optuna.samplers.TPESampler(seed=seed, n_startup_trials=14),
    )

    cached_by_hash = _load_existing_trial_cache()
    records: list[dict[str, Any]] = list(cached_by_hash.values())

    # Enqueue anchor seeds only on fresh study creation
    if len(study.trials) == 0 and capped:
        # Light TOPO_DUAL anchors around screening trials TR_000 / TR_003 / TR_015 (16 ft @ 46-47 g)
        for a in (
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 250.0, "p2_inner_cradle_outer_r_mm": 68.0, "p2_d_inner_mm": 2.30, "p2_d_outer_mm": 2.00, "tpu_plateau_scale": 1.30},
            {"architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "tensegrity", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 69.0, "p2_d_inner_mm": 2.30, "p2_d_outer_mm": 1.95, "tpu_plateau_scale": 1.28},
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 245.0, "p2_inner_cradle_outer_r_mm": 66.0, "p2_d_inner_mm": 2.20, "p2_d_outer_mm": 1.90, "tpu_plateau_scale": 1.32},
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 240.0, "p2_inner_cradle_outer_r_mm": 64.0, "p2_d_inner_mm": 2.25, "p2_d_outer_mm": 1.95, "tpu_plateau_scale": 1.34},
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "serpentine", "cage_outer_size_mm": 250.0, "p2_inner_cradle_outer_r_mm": 67.0, "p2_d_inner_mm": 2.20, "p2_d_outer_mm": 1.90, "tpu_plateau_scale": 1.25},
        ):
            study.enqueue_trial(a)
    elif len(study.trials) == 0:
        anchors = [
            # Buckling-resolved anchors (000 000 rigid joints + subdivide=2): medium/thick & hollow struts that avoid toothpick collapse
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 250.0, "p2_inner_cradle_outer_r_mm": 68.0, "p2_d_inner_mm": 2.30, "p2_d_outer_mm": 2.00, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.30},
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 265.0, "p2_inner_cradle_outer_r_mm": 72.0, "p2_d_inner_mm": 2.25, "p2_d_outer_mm": 1.85, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.28},
            {"architecture": "topo_dual", "material": "PA12_MJF", "cushion_type": "serpentine", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 69.0, "p2_d_inner_mm": 2.25, "p2_d_outer_mm": 1.95, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.25},
            {"architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "tensegrity", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 69.0, "p2_d_inner_mm": 2.30, "p2_d_outer_mm": 1.95, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.28},
            {"architecture": "topo_dual", "material": "ASA_FDM", "cushion_type": "tensegrity", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 68.0, "p2_d_inner_mm": 2.20, "p2_d_outer_mm": 1.85, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.25},
            {"architecture": "bccz", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 260.0, "p2_inner_cradle_outer_r_mm": 63.0, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.85, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.28},
            {"architecture": "bccz", "material": "PA12_MJF", "cushion_type": "serpentine", "cage_outer_size_mm": 265.0, "p2_inner_cradle_outer_r_mm": 64.5, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.90, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.25},
            {"architecture": "bccz", "material": "PA11_SLS", "cushion_type": "serpentine", "cage_outer_size_mm": 270.0, "p2_inner_cradle_outer_r_mm": 65.5, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.90, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.25},
            {"architecture": "bccz", "material": "ASA_FDM", "cushion_type": "serpentine", "cage_outer_size_mm": 258.0, "p2_inner_cradle_outer_r_mm": 62.5, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.85, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.22},
            {"architecture": "aegis_v2", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 67.0, "p2_d_inner_mm": 2.25, "p2_d_outer_mm": 1.95, "p2_hollow_ratio": 0.36, "tpu_plateau_scale": 1.26},
            {"architecture": "helical_vortex", "material": "PA12_MJF", "cushion_type": "serpentine", "cage_outer_size_mm": 255.0, "p2_inner_cradle_outer_r_mm": 64.0, "p2_d_inner_mm": 2.20, "p2_d_outer_mm": 1.90, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.22},
            {"architecture": "cosine_crumple", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 248.0, "p2_inner_cradle_outer_r_mm": 64.0, "p2_d_inner_mm": 2.25, "p2_d_outer_mm": 1.95, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.24},
        ]
        for a in anchors:
            study.enqueue_trial(a)

    remaining = max(0, n_trials - len([t for t in study.trials if t.state == optuna.trial.TrialState.COMPLETE]))
    # On resume up to >=46 trials, enqueue lightweight hollow BCCZ seeds so BCCZ ceiling is fairly tested
    if resume and not capped and len(study.trials) <= 40 and n_trials >= 44:
        for bccz_seed in (
            {"architecture": "bccz", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 275.0, "p2_inner_cradle_outer_r_mm": 66.0, "p2_d_inner_mm": 1.85, "p2_d_outer_mm": 1.55, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.32},
            {"architecture": "bccz", "material": "PA12_MJF", "cushion_type": "serpentine", "cage_outer_size_mm": 295.0, "p2_inner_cradle_outer_r_mm": 71.0, "p2_d_inner_mm": 1.95, "p2_d_outer_mm": 1.65, "p2_hollow_ratio": 0.34, "tpu_plateau_scale": 1.32},
            {"architecture": "bccz", "material": "PA11_SLS", "cushion_type": "tensegrity", "cage_outer_size_mm": 288.0, "p2_inner_cradle_outer_r_mm": 69.5, "p2_d_inner_mm": 1.80, "p2_d_outer_mm": 1.50, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.34},
            {"architecture": "bccz", "material": "PA11_SLS", "cushion_type": "serpentine", "cage_outer_size_mm": 280.0, "p2_inner_cradle_outer_r_mm": 67.5, "p2_d_inner_mm": 1.90, "p2_d_outer_mm": 1.60, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.30},
            {"architecture": "aegis_v2", "material": "PA12_MJF", "cushion_type": "tensegrity", "cage_outer_size_mm": 275.0, "p2_inner_cradle_outer_r_mm": 68.0, "p2_d_inner_mm": 1.85, "p2_d_outer_mm": 1.55, "p2_hollow_ratio": 0.0, "tpu_plateau_scale": 1.30},
        ):
            study.enqueue_trial(bccz_seed)
    if remaining == 0:
        print(f"Optuna study already has {len(study.trials)} completed trials; skipping Optuna step.", flush=True)
        return records

    def objective(trial: optuna.Trial) -> float:
        arch = trial.suggest_categorical("architecture", archs)
        mat_id = trial.suggest_categorical("material", mats_space)
        cush = trial.suggest_categorical("cushion_type", cushions)
        od_mm = trial.suggest_float("cage_outer_size_mm", 215.0, 335.0)
        # Keep bay_r <= 0.245*od_mm for bccz so 4x4x4 inner cell nodes remain connected cleanly
        max_bay_r = min(80.0, 0.245 * od_mm) if arch == "bccz" else min(78.0, 0.31 * od_mm)
        bay_r = trial.suggest_float("p2_inner_cradle_outer_r_mm", min(52.0, max_bay_r - 2.0), max_bay_r)
        min_f = _process_min_feature(mat_id)
        d_in = trial.suggest_float("p2_d_inner_mm", max(1.80, min_f + 0.45), 2.85)
        d_out = trial.suggest_float("p2_d_outer_mm", max(1.60, min_f + 0.30), max(1.75, d_in))
        p_scale = trial.suggest_float("tpu_plateau_scale", 0.90, 1.36)

        if ("SLS" in mat_id or "MJF" in mat_id) and d_out >= 1.85:
            h_ratio = trial.suggest_float("p2_hollow_ratio", 0.0, 0.44)
            if h_ratio < 0.20 or 0.5 * d_out * (1.0 - h_ratio) < 0.55:
                h_ratio = 0.0
        else:
            h_ratio = 0.0

        bow_amp = trial.suggest_float("p2_bow_amp_mm", 1.8, 3.4) if arch in ("aegis_v2", "cosine_crumple") else 2.0

        cfg = {
            "architecture": arch,
            "cage_outer_size_mm": round(od_mm, 1),
            "p2_n_cells": 4,
            "p2_inner_cradle_outer_r_mm": round(bay_r, 1),
            "p2_outer_truncation_r_mm": round(0.50 * od_mm, 1),
            "p2_d_inner_mm": round(d_in, 2),
            "p2_d_outer_mm": round(d_out, 2),
            "p2_hollow_ratio": round(h_ratio, 2),
            "p2_bow_amp_mm": round(bow_amp, 2),
            "tpu_plateau_scale": round(p_scale, 3),
            "p2_fast_graph_only": True,
        }
        chash = _config_hash(cfg, mat_id, cush)
        if chash in cached_by_hash:
            prev = cached_by_hash[chash]
            return float(prev.get("opt_objective", -5.0))

        mat = mats[mat_id]
        try:
            graph, cage_mass_g, _, shell_stroke, r_out = build_p2_graph_for_arch(cfg, mat)
            bay_clear = max(6.0, float(cfg["p2_inner_cradle_outer_r_mm"]) - 23.5)
            cs = CUSHION_SPECS[cush]
            is_sls = ("SLS" in mat_id) or ("MJF" in mat_id)
            cradle_m = cs["mass_peba_g"] if is_sls else cs["mass_tpu_g"]
            prot_m = cage_mass_g + cradle_m + DEFAULT_FITTINGS_G + DEFAULT_ADHESIVE_G

            if len(graph.edges) < 16 or cage_mass_g < 10.0 or prot_m > prot_limit_g or bay_clear < 18.0:
                rec_fail = {
                    "trial_id": trial.number, "config_hash": chash, "status": "REJECTED_GEOM",
                    **cfg, "material": mat_id, "cushion_type": cush,
                    "protector_mass_g": round(prot_m, 2), "official_competition_score": 0.0,
                    "opt_objective": -5.0,
                }
                cached_by_hash[chash] = rec_fail
                _append_trial_log(rec_fail)
                return -5.0

            # OpenCourant explicit sweep at BOTH nominal 50g egg & worst-case 60g egg!
            sw50 = run_explicit_height_sweep(
                graph=graph, cage_mass_g=cage_mass_g, cushion_type=cush, mat=mat,
                work_dir=OC_DIR / f"tr{trial.number:03d}_50g", design_tag=f"TR{trial.number:03d}_50g",
                outer_diam_mm=cfg["cage_outer_size_mm"], bay_radial_clearance_mm=bay_clear,
                outer_shell_stroke_mm=shell_stroke,
                heights_ft=sweep_heights,
                egg_mass_g=50.0, fittings_mass_g=DEFAULT_FITTINGS_G, adhesive_mass_g=DEFAULT_ADHESIVE_G,
                tpu_plateau_scale=p_scale, damping_ratio_zeta=0.06,
                repeated_drop_check=False, stop_on_all_orient_fail=True,
            )
            cradle_m = float(sw50["cradle_mass_g"])
            prot_m = float(sw50["protector_mass_g"])
            h50 = float(sw50["max_verified_all_orient_ft"])
            h_best = float(sw50["max_verified_best_orient_ft"])
            rows_at_h = [r for r in sw50["sweep_rows"] if abs(r["height_ft"] - max(4.0, h50)) < 0.1]
            min_mc_50 = min([r["mc_P_intact_pct"] for r in rows_at_h]) if rows_at_h else 0.0
            worst_g_50 = max([r["effective_peak_G"] for r in rows_at_h]) if rows_at_h else 999.0

            # Also check 60g heavy egg at h50 (fast single Corner check to guard lock-up on heavy eggs!)
            h60 = 0.0
            if h50 >= 4.0:
                sw60 = run_explicit_height_sweep(
                    graph=graph, cage_mass_g=cage_mass_g, cushion_type=cush, mat=mat,
                    work_dir=OC_DIR / f"tr{trial.number:03d}_60g", design_tag=f"TR{trial.number:03d}_60g",
                    outer_diam_mm=cfg["cage_outer_size_mm"], bay_radial_clearance_mm=bay_clear,
                    outer_shell_stroke_mm=shell_stroke,
                    heights_ft=tuple(h for h in sweep_heights if h <= h50 and (capped or h <= 16.0)),
                    orientations=(("face", (0.0, 0.0, 0.0)), ("corner", (54.735, 45.0, 0.0))),
                    egg_mass_g=60.0, fittings_mass_g=DEFAULT_FITTINGS_G, adhesive_mass_g=DEFAULT_ADHESIVE_G,
                    tpu_plateau_scale=p_scale, damping_ratio_zeta=0.06,
                    repeated_drop_check=False, stop_on_all_orient_fail=True,
                )
                h60 = float(sw60["max_verified_all_orient_ft"])

            m50 = compute_competition_metrics(cage_mass_g, cradle_m, DEFAULT_FITTINGS_G, DEFAULT_ADHESIVE_G, 50.0, h50, height_cap_ft=height_cap_ft)
            m60 = compute_competition_metrics(cage_mass_g, cradle_m, DEFAULT_FITTINGS_G, DEFAULT_ADHESIVE_G, 60.0, h60, height_cap_ft=height_cap_ft)

            obj_val = (
                0.6 * float(m50["official_competition_score"])
                + 0.4 * float(m60["official_competition_score"])
                + 0.0005 * min_mc_50
            ) if capped and h50 >= 4.0 else (
                float(m50["official_competition_score"])
                + 0.20 * float(m60["official_competition_score"])
                + 0.0005 * min_mc_50
            ) if h50 >= 4.0 else (0.01 * h_best + 0.0002 * min_mc_50 - 0.5)

            rec = {
                "trial_id": trial.number,
                "config_hash": chash,
                "status": "OK" if h50 >= 4.0 else "FAILED_DROP",
                **cfg,
                "material": mat_id,
                "cushion_type": cush,
                **m50,
                "h_50g_ft": h50,
                "h_60g_ft": h60,
                "h_best_orient_ft": h_best,
                "official_score_60g": m60["official_competition_score"],
                "height_cap_ft": height_cap_ft,
                "min_mc_pct": round(min_mc_50, 2),
                "worst_G_at_max": round(worst_g_50, 1),
                "opt_objective": round(obj_val, 5),
            }
            cached_by_hash[chash] = rec
            records.append(rec)
            _append_trial_log(rec)
            print(
                f"  [TR{trial.number:03d}] {arch[:7]:7s} {mat_id[:6]:6s} {cush[:4]:4s} OD={cfg['cage_outer_size_mm']:5.1f} "
                f"prot={m50['protector_mass_g']:4.1f}g H50={h50:4.1f} H60={h60:4.1f} -> "
                f"Official_P50={m50['official_competition_score']:.4f} (G={worst_g_50:.0f}, MC={min_mc_50:.1f}%)",
                flush=True,
            )
            return float(obj_val)
        except Exception as exc:
            err_rec = {
                "trial_id": trial.number, "config_hash": chash, "status": "ERROR",
                "error": str(exc), **cfg, "material": mat_id, "cushion_type": cush,
                "official_competition_score": 0.0, "opt_objective": -10.0,
            }
            (LOGS_DIR / f"tr{trial.number:03d}_error.log").write_text(str(exc), encoding="utf-8")
            _append_trial_log(err_rec)
            return -10.0

    study.optimize(objective, n_trials=remaining, n_jobs=min(2, max(1, n_jobs)), timeout=None)
    return list(cached_by_hash.values())


def verify_candidate_high_fidelity(
    cand: dict[str, Any],
    mats: dict[str, Any],
    tag: str,
    fittings_g: float,
    adhesive_g: float,
) -> dict[str, Any]:
    """Run exhaustive Task 3 & Task 4 high-fidelity OpenCourant + egg-mass sweep + credibility audit."""
    mat_id = str(cand["material"])
    cush = str(cand["cushion_type"])
    mat = mats[mat_id]
    cfg = {
        "architecture": str(cand["architecture"]),
        "cage_outer_size_mm": float(cand["cage_outer_size_mm"]),
        "p2_n_cells": 4,
        "p2_inner_cradle_outer_r_mm": float(cand["p2_inner_cradle_outer_r_mm"]),
        "p2_outer_truncation_r_mm": round(0.50 * float(cand["cage_outer_size_mm"]), 1),
        "p2_d_inner_mm": float(cand["p2_d_inner_mm"]),
        "p2_d_outer_mm": float(cand["p2_d_outer_mm"]),
        "p2_hollow_ratio": float(cand.get("p2_hollow_ratio", 0.0)),
        "p2_bow_amp_mm": float(cand.get("p2_bow_amp_mm", 2.0)),
        "tpu_plateau_scale": float(cand.get("tpu_plateau_scale", 1.0)),
        "p2_fast_graph_only": True,
    }
    graph, cage_mass_g, _, shell_stroke, r_out = build_p2_graph_for_arch(cfg, mat)
    bay_clear = max(6.0, cfg["p2_inner_cradle_outer_r_mm"] - 23.5)
    base_cs = CUSHION_SPECS[cush]
    p_scale = float(cfg["tpu_plateau_scale"])
    cs = dict(base_cs)
    cs["tpu_plateau_n"] = round(float(base_cs["tpu_plateau_n"]) * p_scale, 2)
    cs["k_tpu_n_per_mm"] = round(float(base_cs["k_tpu_n_per_mm"]) * p_scale, 2)
    is_sls = ("SLS" in mat_id) or ("MJF" in mat_id)
    base_cradle_m = base_cs["mass_peba_g"] if is_sls else base_cs["mass_tpu_g"]
    cradle_m = round(base_cradle_m * (0.45 + 0.55 * (p_scale ** 0.67)), 2)
    law = derive_structural_crush_law_from_graph(
        graph, cfg["p2_inner_cradle_outer_r_mm"], r_out,
        float(mat["youngs_modulus_z_mpa"]["nominal"]), float(mat["poisson_ratio"]),
        float(mat["yield_strength_compression_mpa"]["nominal"]), float(mat["elongation_at_break_pct"]["nominal"]),
    )
    heights_eval = (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0, 24.0)

    # 1) Full egg-mass grid sweep: {40, 45, 50, 55, 60} g in OpenCourant (Face, Edge, Corner)
    height_by_egg: dict[float, float] = {}
    sweep_by_egg: dict[str, Any] = {}
    for m_egg in EGG_MASS_GRID_G:
        sw = run_explicit_height_sweep(
            graph=graph, cage_mass_g=cage_mass_g, cushion_type=cush, mat=mat,
            work_dir=OC_DIR / f"{tag}_egg{int(m_egg)}", design_tag=f"{tag}_{int(m_egg)}g",
            outer_diam_mm=cfg["cage_outer_size_mm"], bay_radial_clearance_mm=bay_clear,
            outer_shell_stroke_mm=shell_stroke, heights_ft=heights_eval,
            egg_mass_g=m_egg, fittings_mass_g=fittings_g, adhesive_mass_g=adhesive_g,
            tpu_plateau_scale=p_scale, damping_ratio_zeta=0.06,
            structural_stiffness_n_mm=law["face"]["k_n_per_mm"],
            repeated_drop_check=(m_egg == 50.0), stop_on_all_orient_fail=True,
        )
        height_by_egg[m_egg] = float(sw["max_verified_all_orient_ft"])
        sweep_by_egg[f"{int(m_egg)}g"] = {
            "survived_ft": sw["max_verified_all_orient_ft"],
            "best_orient_ft": sw["max_verified_best_orient_ft"],
            "official_score": sw["official_competition_score"],
            "repeated_drop_2": sw.get("repeated_drop_2_at_max"),
            "sweep_rows": sw["sweep_rows"],
        }

    grid = evaluate_egg_mass_grid(
        outer_cage_mass_g=cage_mass_g,
        cushion_mass_g=cradle_m,
        fittings_mass_g=fittings_g,
        adhesive_mass_g=adhesive_g,
        height_by_egg_mass_g=height_by_egg,
    )
    h50 = height_by_egg[50.0]

    # 2) Task 4 Credibility Sensitivity Audits at h_test = max(4.0, h50) on Corner orientation
    h_cred = max(4.0, h50)
    eff_bay = max(4.5, bay_clear * float(cs["bay_efficiency"]))
    credibility: dict[str, Any] = {"tested_height_ft": h_cred}

    # 2a) Damping sensitivity: zeta = 0.04 (near-undamped) vs 0.16 (nominal) vs 0.28 (heavy)
    damp_rows = {}
    for zeta in (0.04, 0.16, 0.28):
        raw_d = run_audited_opencourant_drop(
            graph=graph, cage_mass_g=cage_mass_g + fittings_g + adhesive_g, tpu_cradle_mass_g=cradle_m,
            drop_height_ft=h_cred, mat=mat, work_dir=OC_DIR / f"{tag}_zeta_{int(zeta*100)}",
            job_name=f"{tag}_z{int(zeta*100)}", rot_euler_deg=(54.735, 45.0, 0.0),
            egg_mass_g=50.0, tpu_total_stiffness_n_per_mm=cs["k_tpu_n_per_mm"],
            tpu_plateau_n=cs["tpu_plateau_n"], eff_bay_clear_mm=eff_bay, damping_ratio_zeta=zeta, t_end_s=0.026,
        )
        if "error" not in raw_d:
            aud = inspect_t01_energy_balance(Path(raw_d["csv_path"]), c_tot_n_s_mm=raw_d["c_tot_n_s_mm"])
            sh = evaluate_cushion_and_eggshell(aud, bay_clear, shell_stroke, cs, 50.0, law["face"]["k_n_per_mm"], n_mc=100)
            damp_rows[f"zeta_{zeta:.2f}"] = {
                "peak_G": sh["effective_peak_G"], "sigma_MPa": sh["peak_eggshell_tensile_MPa"],
                "mc_pct": sh["mc_P_intact_pct"], "damped_pct": aud["damped_energy_fraction_pct"],
                "non_phys_gain_pct": aud["non_physical_energy_gain_pct"],
            }
    credibility["damping_sensitivity"] = damp_rows

    # 2b) Beam element 3x subdivision mesh-convergence test (vs baseline 2x Euler-buckling mesh)
    raw_f = run_audited_opencourant_drop(
        graph=graph, cage_mass_g=cage_mass_g + fittings_g + adhesive_g, tpu_cradle_mass_g=cradle_m,
        drop_height_ft=h_cred, mat=mat, work_dir=OC_DIR / f"{tag}_mesh3x",
        job_name=f"{tag}_m3x", rot_euler_deg=(54.735, 45.0, 0.0),
        egg_mass_g=50.0, tpu_total_stiffness_n_per_mm=cs["k_tpu_n_per_mm"],
        tpu_plateau_n=cs["tpu_plateau_n"], eff_bay_clear_mm=eff_bay, damping_ratio_zeta=0.06, t_end_s=0.026,
        subdivide_per_strut=3,
    )
    if "error" not in raw_f:
        aud_f = inspect_t01_energy_balance(Path(raw_f["csv_path"]), c_tot_n_s_mm=raw_f["c_tot_n_s_mm"])
        sh_f = evaluate_cushion_and_eggshell(aud_f, bay_clear, shell_stroke, cs, 50.0, law["face"]["k_n_per_mm"], n_mc=100)
        credibility["mesh_3x_vs_2x_beam_subdivision"] = {
            "baseline_2x_beams": int(2 * len(graph.edges)), "refined_3x_beams": int(3 * len(graph.edges)),
            "dt_min_us": aud_f["dt_min_us"], "peak_G": sh_f["effective_peak_G"],
            "sigma_MPa": sh_f["peak_eggshell_tensile_MPa"], "mc_pct": sh_f["mc_P_intact_pct"],
            "cage_crush_mm": aud_f["cage_crush_stroke_mm"], "cushion_stroke_mm": aud_f["relative_cushion_stroke_mm"],
            "bottomed_out": sh_f["cushion_bottomed_out"],
        }

    # 2c) 3 oblique non-symmetric impact angles
    oblique = {}
    for oname, rot in (("oblique_22_17", (22.5, 17.0, 11.0)), ("oblique_68_31", (68.0, 31.0, 19.0)), ("oblique_37_73", (37.0, 73.0, 29.0))):
        raw_o = run_audited_opencourant_drop(
            graph=graph, cage_mass_g=cage_mass_g + fittings_g + adhesive_g, tpu_cradle_mass_g=cradle_m,
            drop_height_ft=h_cred, mat=mat, work_dir=OC_DIR / f"{tag}_{oname}",
            job_name=f"{tag}_{oname[:7]}", rot_euler_deg=rot, egg_mass_g=50.0,
            tpu_total_stiffness_n_per_mm=cs["k_tpu_n_per_mm"], tpu_plateau_n=cs["tpu_plateau_n"],
            eff_bay_clear_mm=eff_bay, damping_ratio_zeta=0.06, t_end_s=0.026,
        )
        if "error" not in raw_o:
            aud_o = inspect_t01_energy_balance(Path(raw_o["csv_path"]), c_tot_n_s_mm=raw_o["c_tot_n_s_mm"])
            sh_o = evaluate_cushion_and_eggshell(aud_o, bay_clear, shell_stroke, cs, 50.0, law["face"]["k_n_per_mm"], n_mc=100)
            oblique[oname] = {"peak_G": sh_o["effective_peak_G"], "sigma_MPa": sh_o["peak_eggshell_tensile_MPa"], "mc_pct": sh_o["mc_P_intact_pct"], "bottomed_out": sh_o["cushion_bottomed_out"]}
    credibility["oblique_3orient"] = oblique

    # 2d) Material / cushion plateau +-15% uncertainty stress-test (corner drop)
    mat_var = {}
    for mtag, scale_E, scale_F in (("soft_minus15pct", 0.85, 0.85), ("stiff_plus15pct", 1.15, 1.15)):
        m_mod = json.loads(json.dumps(mat))
        m_mod["youngs_modulus_z_mpa"]["nominal"] *= scale_E
        m_mod["yield_strength_compression_mpa"]["nominal"] *= scale_E
        raw_m = run_audited_opencourant_drop(
            graph=graph, cage_mass_g=cage_mass_g + fittings_g + adhesive_g, tpu_cradle_mass_g=cradle_m,
            drop_height_ft=h_cred, mat=m_mod, work_dir=OC_DIR / f"{tag}_{mtag}",
            job_name=f"{tag}_{mtag[:6]}", rot_euler_deg=(54.735, 45.0, 0.0), egg_mass_g=50.0,
            tpu_total_stiffness_n_per_mm=cs["k_tpu_n_per_mm"] * scale_F, tpu_plateau_n=cs["tpu_plateau_n"] * scale_F,
            eff_bay_clear_mm=eff_bay, damping_ratio_zeta=0.06, t_end_s=0.026,
        )
        if "error" not in raw_m:
            aud_m = inspect_t01_energy_balance(Path(raw_m["csv_path"]), c_tot_n_s_mm=raw_m["c_tot_n_s_mm"])
            sh_m = evaluate_cushion_and_eggshell(aud_m, bay_clear, shell_stroke, dict(cs, tpu_plateau_n=cs["tpu_plateau_n"] * scale_F), 50.0, law["face"]["k_n_per_mm"], n_mc=100)
            mat_var[mtag] = {"peak_G": sh_m["effective_peak_G"], "sigma_MPa": sh_m["peak_eggshell_tensile_MPa"], "mc_pct": sh_m["mc_P_intact_pct"], "bottomed_out": sh_m["cushion_bottomed_out"]}
    credibility["material_cushion_plusminus15"] = mat_var

    s50_rows = sweep_by_egg["50g"]["sweep_rows"]
    rows_h50 = [r for r in s50_rows if abs(r["height_ft"] - max(4.0, h50)) < 0.1]
    worst_50 = min(rows_h50, key=lambda x: x["mc_P_intact_pct"]) if rows_h50 else {}

    return {
        "candidate_id": tag,
        **cfg,
        "material_id": mat_id,
        "cushion_type": cush,
        **grid["nominal_50g"],
        "official_score_40g": grid["official_score_40g"],
        "official_score_45g": grid["official_score_45g"],
        "official_score_50g": grid["official_score_50g"],
        "official_score_55g": grid["official_score_55g"],
        "official_score_60g": grid["official_score_60g"],
        "official_score_mean_40_60": grid["official_score_mean_40_60"],
        "official_score_worst_40_60": grid["official_score_worst_40_60"],
        "heights_by_egg_ft": {f"{int(k)}g": v for k, v in height_by_egg.items()},
        "best_orient_50g_ft": sweep_by_egg["50g"]["best_orient_ft"],
        "worst_G_at_h50": worst_50.get("effective_peak_G"),
        "worst_sigma_MPa_at_h50": worst_50.get("peak_eggshell_tensile_MPa"),
        "mc_pct_at_h50": worst_50.get("mc_P_intact_pct"),
        "drop2_mc_pct_at_h50": (sweep_by_egg["50g"]["repeated_drop_2"] or {}).get("mc_P_intact_pct"),
        "cor_at_h50": worst_50.get("COR"),
        "non_physical_gain_pct": worst_50.get("non_physical_energy_gain_pct"),
        "credibility_audit": credibility,
        "sweep_50g_rows": s50_rows,
    }


def run_high_score_exploratory_study(mats: dict[str, Any]) -> dict[str, Any]:
    """Task 5: Explore physical possibility & geometric envelope for >0.25, >0.30, and >0.40 ft/g without drag devices."""
    # Part A: Parametric kinetic-stroke-to-fracture bound across outer diameter [220..440 mm] & egg mass [40..60 g]
    bound_rows = []
    for od_mm, m_cage_g, bay_r in (
        (220.0, 24.0, 62.0), (250.0, 27.5, 68.0), (280.0, 31.0, 72.0),
        (310.0, 35.0, 75.0), (340.0, 39.0, 78.0), (380.0, 44.0, 82.0), (420.0, 50.0, 86.0),
    ):
        m_cush_g = 7.40
        m_fit_g, m_adh_g = 0.80, 0.20
        m_prot = m_cage_g + m_cush_g + m_fit_g + m_adh_g
        r_out = 0.5 * od_mm
        shell_stroke = (r_out - bay_r) * 0.72
        bay_clear = (bay_r - 24.5) * 0.85
        f_tpu = 42.0  # Max safe plateau ~42 N keeping cushioned patch sigma < 10 MPa
        f_outer = f_tpu * (1.0 + (m_cage_g + m_fit_g + m_adh_g + 0.5 * m_cush_g) / (50.0 + 0.5 * m_cush_g))

        egg_scores = {}
        for m_egg in (40.0, 50.0, 60.0):
            best_h = 0.0
            for h in (6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0, 24.0, 28.0, 32.0):
                res = _run_2dof_batch(
                    h, np.array([m_cage_g + m_fit_g + m_adh_g]), np.array([m_cush_g]), np.array([m_egg]),
                    np.array([180.0]), np.array([f_outer]), np.array([shell_stroke]),
                    np.array([f_tpu / 4.2]), np.array([f_tpu]), bay_clear, egg_g_limit=105.0,
                )
                if bool(res["survived"][0]):
                    best_h = h
                else:
                    break
            met = compute_competition_metrics(m_cage_g, m_cush_g, m_fit_g, m_adh_g, m_egg, best_h)
            egg_scores[f"{int(m_egg)}g"] = met["official_competition_score"]
            egg_scores[f"h_{int(m_egg)}g"] = best_h
        bound_rows.append({
            "outer_diam_mm": od_mm,
            "protector_mass_g": round(m_prot, 2),
            "total_50g_mass_g": round(m_prot + 50.0, 2),
            "shell_plus_bay_stroke_mm": round(shell_stroke + bay_clear, 1),
            **egg_scores,
        })

    # Part B: Genuine 3D OpenCourant test of scaled wide-envelope progressive PA11 BCCZ designs (OD=320, 360 mm)
    oc_probes = []
    mat_pa11 = mats["PA11_SLS"]
    for od_mm, bay_r, di, do in ((320.0, 76.0, 2.25, 1.95), (360.0, 80.0, 2.35, 2.05)):
        cfg = {
            "architecture": "bccz", "cage_outer_size_mm": od_mm, "p2_n_cells": 4,
            "p2_inner_cradle_outer_r_mm": bay_r, "p2_outer_truncation_r_mm": 0.5 * od_mm,
            "p2_d_inner_mm": di, "p2_d_outer_mm": do, "p2_hollow_ratio": 0.40, "p2_fast_graph_only": True,
        }
        g, m_c, bc, ss, _ = build_p2_graph_for_arch(cfg, mat_pa11)
        sw = run_explicit_height_sweep(
            graph=g, cage_mass_g=m_c, cushion_type="serpentine", mat=mat_pa11,
            work_dir=OC_DIR / f"exp_bccz_{int(od_mm)}", design_tag=f"EXP_BCCZ_{int(od_mm)}",
            outer_diam_mm=od_mm, bay_radial_clearance_mm=bc, outer_shell_stroke_mm=ss,
            heights_ft=(8.0, 12.0, 16.0, 20.0, 24.0), egg_mass_g=50.0,
            fittings_mass_g=DEFAULT_FITTINGS_G, adhesive_mass_g=DEFAULT_ADHESIVE_G,
            repeated_drop_check=False, stop_on_all_orient_fail=True,
        )
        oc_probes.append({
            "outer_diam_mm": od_mm,
            "protector_mass_g": sw["protector_mass_g"],
            "total_50g_mass_g": sw["total_assembly_mass_g"],
            "oc_all_orient_50g_ft": sw["max_verified_all_orient_ft"],
            "oc_best_orient_50g_ft": sw["max_verified_best_orient_ft"],
            "official_competition_score_50g": sw["official_competition_score"],
        })

    return {"parametric_stroke_bounds": bound_rows, "opencourant_wide_envelope_probes": oc_probes}


def main() -> int:
    parser = argparse.ArgumentParser(description="Persistent resumable official-score optimization & verification")
    parser.add_argument("--resume", action="store_true", help="Resume existing Optuna SQLite study & checkpoints")
    parser.add_argument("--n-trials", type=int, default=42, help="Total target Optuna trials")
    parser.add_argument("--n-jobs", type=int, default=2, help="Max concurrent Optuna threads (<=2 recommended)")
    parser.add_argument("--verify-top", type=int, default=5, help="Number of diverse finalists to audit in high-fidelity")
    parser.add_argument("--skip-opt", action="store_true", help="Skip Optuna search and reuse saved trials")
    parser.add_argument("--seed", type=int, default=2027)
    parser.add_argument("--height-cap", type=float, default=None,
                        help="WS-C light-cage mode: venue cap in ft (separate study + trials_cap<N>ft.jsonl; implies --opt-only)")
    parser.add_argument("--opt-only", action="store_true", help="Stop after the Optuna stage (no high-fidelity verification)")
    args = parser.parse_args()

    global TRIALS_JSONL, CHECKPOINT_JSON, OC_DIR
    if args.height_cap is not None:
        tag = f"cap{int(args.height_cap)}ft"
        OC_DIR = ROOT / "simulations" / "impact" / f"official_opt_oc_{tag}"
        TRIALS_JSONL = OUT_OPT / f"official_score_trials_{tag}.jsonl"
        CHECKPOINT_JSON = OUT_OPT / f"official_score_checkpoint_{tag}.json"
        args.opt_only = True

    t0 = time.perf_counter()
    for d in (OUT_OPT, LOGS_DIR, OC_DIR):
        d.mkdir(parents=True, exist_ok=True)

    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    for _mid, _md in mats.items():
        _md["id"] = _mid

    print("=== STAGE 1: PERSISTENT OPTUNA OFFICIAL-SCORE OPTIMIZATION ===", flush=True)
    if args.skip_opt:
        trials = list(_load_existing_trial_cache().values())
    else:
        trials = run_optuna_official_score_search(mats, args.n_trials, args.n_jobs, args.seed, args.resume,
                                                  height_cap_ft=args.height_cap)

    valid_trials = [r for r in trials if r.get("status") == "OK"]
    valid_trials.sort(key=lambda r: (float(r.get("official_competition_score", 0.0)), float(r.get("official_score_60g", 0.0))), reverse=True)
    CHECKPOINT_JSON.write_text(json.dumps({"optuna_trials_count": len(trials), "valid_count": len(valid_trials), "top10_optuna": valid_trials[:10]}, indent=2), encoding="utf-8")

    print(f"\nValid Optuna candidates: {len(valid_trials)} / {len(trials)}", flush=True)
    for r in valid_trials[:6]:
        print(
            f"  Optuna Top: {r['architecture']} | {r['material']} | {r['cushion_type']} | "
            f"OD={r['cage_outer_size_mm']} prot={r['protector_mass_g']}g H50={r['h_50g_ft']}ft "
            f"H60={r['h_60g_ft']}ft -> Official_P50={r['official_competition_score']}",
            flush=True,
        )
    if args.opt_only:
        print(f"--opt-only: stopping after Optuna stage ({time.perf_counter() - t0:.0f}s) -> {TRIALS_JSONL.name}", flush=True)
        return 0

    # Select diverse finalists (Best per top architecture + historic champions under calibrated audit)
    shortlist_specs: list[tuple[str, dict[str, Any]]] = []
    seen_arch_cush: set[tuple[str, str, str]] = set()
    for r in valid_trials:
        sig = (r["architecture"], r["material"], r["cushion_type"])
        if sig not in seen_arch_cush:
            idx_s = len(shortlist_specs) + 1
            shortlist_specs.append((f"OPT4_{idx_s:02d}_{r['architecture'][:4].upper()}_{r['cushion_type'][:4].upper()}_{r['material']}", r))
            seen_arch_cush.add(sig)
        if len(shortlist_specs) >= args.verify_top:
            break
    # Ensure TOPO_DUAL, BCCZ, and AEGIS_V2 are always audited head-to-head
    for req_arch in ("bccz", "topo_dual", "aegis_v2"):
        if not any(s[1]["architecture"] == req_arch for s in shortlist_specs):
            sub = [r for r in valid_trials if r["architecture"] == req_arch]
            if sub:
                r = sub[0]
                idx_s = len(shortlist_specs) + 1
                shortlist_specs.append((f"OPT4_{idx_s:02d}_{r['architecture'][:4].upper()}_{r['cushion_type'][:4].upper()}_{r['material']}", r))

    # Add historical champions re-audited under calibrated Eggshell + Lockup + Hardware checks
    shortlist_specs.extend([
        (
            "HIST_BCCZ_SERP_AUDIT",
            {
                "architecture": "bccz", "material": "PA11_SLS", "cushion_type": "serpentine",
                "cage_outer_size_mm": 269.2, "p2_inner_cradle_outer_r_mm": 67.5,
                "p2_d_inner_mm": 2.09, "p2_d_outer_mm": 2.07, "p2_hollow_ratio": 0.0,
            },
        ),
        (
            "HIST_TOPO_TENS_AUDIT",
            {
                "architecture": "topo_dual", "material": "PA11_SLS", "cushion_type": "tensegrity",
                "cage_outer_size_mm": 236.0, "p2_inner_cradle_outer_r_mm": 60.0,
                "p2_d_inner_mm": 1.85, "p2_d_outer_mm": 1.45, "p2_hollow_ratio": 0.0,
            },
        ),
    ])

    print(f"\n=== STAGE 2: HIGH-FIDELITY MULTI-EGG [40..60 g] + CREDIBILITY AUDIT ({len(shortlist_specs)} finalists) ===", flush=True)
    verified: list[dict[str, Any]] = []
    for tag, cand in shortlist_specs:
        is_hist = tag.startswith("HIST_")
        f_g = 0.0 if is_hist else DEFAULT_FITTINGS_G
        a_g = 0.0 if is_hist else DEFAULT_ADHESIVE_G
        v = verify_candidate_high_fidelity(cand, mats, tag, fittings_g=f_g, adhesive_g=a_g)
        verified.append(v)
        CHECKPOINT_JSON.write_text(json.dumps({"verified_progress": [{k: x[k] for k in x if k != "sweep_50g_rows"} for x in verified]}, indent=2), encoding="utf-8")
        print(
            f"  [{tag:26s}] Prot={v['protector_mass_g']:5.2f}g | H(40/50/60)="
            f"{v['heights_by_egg_ft']['40g']:.0f}/{v['heights_by_egg_ft']['50g']:.0f}/{v['heights_by_egg_ft']['60g']:.0f}ft | "
            f"P50={v['official_score_50g']:.4f} P60={v['official_score_60g']:.4f} (worstG={v['worst_G_at_h50']}, MC={v['mc_pct_at_h50']}%)",
            flush=True,
        )

    ranked_verified = rank_candidates_by_official_score(verified, score_key="official_score_50g")

    print("\n=== STAGE 3: TASK 5 EXPLORATORY HIGHER OFFICIAL SCORE (>0.25, 0.30, 0.40 ft/g) ===", flush=True)
    high_score_study = run_high_score_exploratory_study(mats)
    for row in high_score_study["opencourant_wide_envelope_probes"]:
        print(f"  [OC Wide Probe OD={row['outer_diam_mm']}mm] Tot50={row['total_50g_mass_g']}g H50={row['oc_all_orient_50g_ft']}ft -> P50={row['official_competition_score_50g']:.4f}", flush=True)

    summary = {
        "runtime_sec": round(time.perf_counter() - t0, 1),
        "optuna_trials_total": len(trials),
        "optuna_trials_valid": len(valid_trials),
        "hardware_allowance_defaults_g": {"fittings_mass_g": DEFAULT_FITTINGS_G, "adhesive_mass_g": DEFAULT_ADHESIVE_G},
        "verified_finalists": [{k: v for k, v in r.items() if k != "sweep_50g_rows"} for r in ranked_verified],
        "top_champion_sweep_50g": ranked_verified[0].get("sweep_50g_rows") if ranked_verified else [],
        "high_score_exploratory_study": high_score_study,
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nDONE Official-Score Optimization in {summary['runtime_sec']}s -> {SUMMARY_JSON}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
