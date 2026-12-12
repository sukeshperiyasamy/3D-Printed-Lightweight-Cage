"""WS-B Step 2: P1 TOPO_DUAL strength-per-gram sweep (same density field -> same architecture).

Knobs (all reuse the frozen optimization/_topo_dual_cache.json density field, so the P2 cage
derived from that field is unchanged and REQ-A01 "same architecture" is preserved):
  * vf     : uniform threshold volume fraction (densify / thin every member together)
  * graded : z-graded threshold (min_layer_fill_ratio) removing the necked low-z slice found
             by scripts/p1_topo_dual_failure_map.py
Each candidate: CAD build -> rule checks -> STL-voxel C3D8I quarter model -> linear + NLGEOM/PLASTIC.
Results append to optimization/p1_topo_dual_sweep.jsonl (resumable, failures kept).

Data class: SOLID FEA, uncalibrated PA12_MJF datasheet values. Not a measured load.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from cad.geometry_checks import evaluate_geometry_and_rules  # noqa: E402
from cad.topo_opt import build_topo_dual_solids  # noqa: E402
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea  # noqa: E402

LOG = ROOT / "optimization" / "p1_topo_dual_sweep.jsonl"
WORK = ROOT / "simulations" / "p1_redesign" / "runs"
MASS_BUDGET_G = 190.0  # 200 g rule minus 10 g margin for fittings / print scatter

# (id, vol_frac_target, min_layer_fill_ratio, pitch_mm, note)
CANDIDATES = [
    ("P1-TD-000", 0.095, None, 1.25, "frozen baseline repro (audit pitch)"),
    ("P1-TD-001", 0.095, None, 1.00, "frozen baseline, mesh refinement check"),
    ("P1-TD-010", 0.13, None, 1.00, "uniform densify"),
    ("P1-TD-011", 0.17, None, 1.00, "uniform densify"),
    # vf >= 0.17 saturates: build_topo_dual_solids clips the threshold at 0.25 (128.9 g), so heavier
    # variants come from the graded threshold instead.
    ("P1-TD-012", 0.17, 1.25, 1.00, "graded above median, heavy"),
    ("P1-TD-013", 0.17, 1.5, 1.00, "graded 1.5x median, heaviest"),
    # mesh-convergence bracket for the sweep leader P1-TD-012 (0.85 mm exceeds the C3D8I cap -> C3D8)
    ("P1-TD-012A", 0.17, 1.25, 1.25, "mesh check of TD-012, coarse"),
    ("P1-TD-012B", 0.17, 1.25, 0.85, "mesh check of TD-012, fine (C3D8 if >54k hex)"),
    ("P1-TD-020", 0.095, 1.0, 1.00, "graded: lift weak layers to median fill"),
    ("P1-TD-021", 0.13, 1.0, 1.00, "graded + densify"),
    ("P1-TD-022", 0.17, 1.0, 1.00, "graded + densify"),
    ("P1-TD-023", 0.13, 1.25, 1.00, "graded above median"),
]


def done_ids() -> set[str]:
    if not LOG.exists():
        return set()
    return {json.loads(ln)["candidate_id"] for ln in LOG.read_text(encoding="utf-8").splitlines() if ln.strip()}


def voxel_sdf_from_manifold(body, pitch: float) -> np.ndarray:
    """Inside/outside field on the quarter grid (x,y in 0..50, z in 0..100), like the reconciliation audit."""
    import pyvista as pv

    mesh = body.to_mesh()
    verts = np.asarray(mesh.vert_properties)[:, :3]
    tris = np.asarray(mesh.tri_verts, dtype=np.int64)
    faces = np.hstack([np.full((len(tris), 1), 3, dtype=np.int64), tris]).ravel()
    surf = pv.PolyData(verts, faces)
    nx, ny, nz = int(round(50.0 / pitch)), int(round(50.0 / pitch)), int(round(100.0 / pitch))
    xs = (np.arange(nx) + 0.5) * (50.0 / nx)
    ys = (np.arange(ny) + 0.5) * (50.0 / ny)
    zs = (np.arange(nz) + 0.5) * (100.0 / nz)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    pts = pv.PolyData(np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()]))
    sel = pts.select_enclosed_points(surf, check_surface=False)
    inside = np.asarray(sel["SelectedPoints"], dtype=bool).reshape((nx, ny, nz))
    return np.where(inside, 1.0, -1.0)


def slice_stats(sdf_q: np.ndarray, pitch: float) -> dict:
    area = (sdf_q >= 0).sum(axis=(0, 1)) * pitch * pitch * 4.0
    z = (np.arange(len(area)) + 0.5) * (100.0 / len(area))
    m = (z > 4.0) & (z < 96.0)
    i = int(np.argmin(np.where(m, area, np.inf)))
    return {"min_slice_area_mm2": round(float(area[i]), 1), "min_slice_z_mm": round(float(z[i]), 1),
            "mean_slice_area_mm2": round(float(area[m].mean()), 1), "slice_area_cov": round(float(area[m].std() / area[m].mean()), 3)}


def run_one(cid, vf, ratio, pitch, note, base_cfg, rho_full, pa12, rho_g_mm3, threads) -> dict:
    rec: dict = {"candidate_id": cid, "vol_frac_target": vf, "min_layer_fill_ratio": ratio, "pitch_mm": pitch,
                 "note": note, "data_class": "solid FEA (uncalibrated PA12_MJF nominal)", "status": "started"}
    t0 = time.perf_counter()
    cfg = {**base_cfg, "design_id": cid, "architecture": "topo_dual", "material_id": "PA12_MJF", "print_fill_factor": 0.99}
    body, plug, _, meta = build_topo_dual_solids(cfg, vol_frac_target=vf, out_grid_n=71, rho_full=rho_full,
                                                 min_layer_fill_ratio=ratio)
    geo = evaluate_geometry_and_rules(body, cfg, float(pa12["density_g_cm3"]["nominal"]), plug_solid=plug)
    mass_g = round((float(body.volume()) + (float(plug.volume()) if plug else 0.0)) * rho_g_mm3, 2)
    rec.update({"cad_mass_g": mass_g, "geometry_checks": geo["checks"], "all_checks_passed": geo["all_checks_passed"],
                "threshold_meta": {k: v for k, v in meta.items() if k in ("threshold_used", "graded_threshold")}})
    if mass_g > MASS_BUDGET_G:
        rec.update(status="rejected", failure_reason=f"mass {mass_g} g > budget {MASS_BUDGET_G} g")
        return rec
    sdf_q = voxel_sdf_from_manifold(body, pitch)
    rec["voxel_slices"] = slice_stats(sdf_q, pitch)
    res = run_solid_linear_and_nonlinear_fea(
        cfg, work_dir=WORK / cid, job_name=cid.replace("-", "_"),
        E_mpa=float(pa12["youngs_modulus_z_mpa"]["nominal"]), poisson=float(pa12["poisson_ratio"]),
        sigma_yield_comp_mpa=float(pa12["yield_strength_compression_mpa"]["nominal"]),
        sigma_tensile_z_mpa=float(pa12["tensile_strength_z_mpa"]["nominal"]),
        estimated_mass_g=mass_g, precomputed_sdf=sdf_q, pitch_mm=pitch, run_nonlinear=True,
        max_comp_disp_mm=4.0, imperfection_amp_mm=0.20, n_threads=threads, nl_timeout_s=1800.0,
    )
    nl = res.get("nonlinear", {})
    curve = nl.get("load_disp_curve", [])
    rec.update({
        "n_hex_quarter": res["n_hex_elements"], "element_type": res["element_type"],
        "meshed_mass_g": round(res["meshed_full_volume_mm3"] * rho_g_mm3, 2),
        "lin_stiffness_N_per_mm": res["lin_stiffness_N_per_mm"],
        "lin_load_p99_yield_N": res["lin_load_p99_yield_N"],
        "lin_load_interlayer_tens_N": res["lin_load_interlayer_tens_N"],
        "nl_peak_N": nl.get("peak_nonlinear_load_N"),
        "nl_peak_kgf": nl.get("peak_nonlinear_load_kgf"),
        "nl_specific_N_per_g": round(nl["peak_nonlinear_load_N"] / mass_g, 2) if nl.get("peak_nonlinear_load_N") else None,
        "nl_peak_at_end_of_stroke": bool(curve) and max(curve, key=lambda p: p["load_N"]) is curve[-1],
        "nl_max_disp_reached_mm": nl.get("max_disp_reached_mm"),
        "nl_cavity_inward_mm": nl.get("max_cavity_inward_disp_mm"),
        "nl_rc": nl.get("converged_rc"), "nl_error": nl.get("error"),
        "load_disp_curve": curve,
    })
    rec["status"] = "ok" if rec["nl_peak_N"] and not rec["nl_error"] else "fea_failed"
    if rec["status"] != "ok":
        rec["failure_reason"] = rec["nl_error"] or "no NL peak"
    rec["runtime_s"] = round(time.perf_counter() - t0, 1)
    return rec


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", nargs="*", help="subset of candidate IDs")
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--rerun", action="store_true")
    args = ap.parse_args()

    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    pa12 = mats["PA12_MJF"]
    rho_g_mm3 = float(pa12["density_g_cm3"]["nominal"]) * 0.99 * 1e-3
    base_cfg = json.loads((ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    rho_full = np.asarray(json.loads((ROOT / "optimization" / "_topo_dual_cache.json").read_text(encoding="utf-8"))["density_full"], dtype=np.float64)

    skip = set() if args.rerun else done_ids()
    LOG.parent.mkdir(parents=True, exist_ok=True)
    for cid, vf, ratio, pitch, note in CANDIDATES:
        if args.ids and cid not in args.ids:
            continue
        if cid in skip:
            print(f"[skip] {cid} already logged", flush=True)
            continue
        try:
            rec = run_one(cid, vf, ratio, pitch, note, base_cfg, rho_full, pa12, rho_g_mm3, args.threads)
        except Exception as exc:  # preserve failed runs
            rec = {"candidate_id": cid, "vol_frac_target": vf, "min_layer_fill_ratio": ratio, "pitch_mm": pitch,
                   "status": "error", "failure_reason": f"{type(exc).__name__}: {exc}", "trace": traceback.format_exc()[-800:]}
        with LOG.open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec) + "\n")
        short = {k: rec.get(k) for k in ("candidate_id", "status", "cad_mass_g", "n_hex_quarter", "nl_peak_N",
                                         "nl_specific_N_per_g", "nl_peak_at_end_of_stroke", "nl_cavity_inward_mm",
                                         "all_checks_passed", "runtime_s", "failure_reason")}
        print(json.dumps(short), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
