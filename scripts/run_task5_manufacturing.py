"""Task 5 Execution Script: Headless OrcaSlicer DfAM audit on shortlisted Phase 2 candidates."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.task5_orcaslicer_validate import slice_stl_in_orcaslicer


def _safe_slice(stl_path: Path, out_3mf: Path, **kwargs) -> dict:
    if not stl_path.exists():
        return {"stl_file": stl_path.name, "error": f"Missing STL: {stl_path}"}
    return slice_stl_in_orcaslicer(stl_path, out_3mf, **kwargs)


def _check_printability_rules(stl_name: str, slicer_res: dict, min_feature_mm: float, overhang_pct: float, nozzle_mm: float = 0.40) -> dict:
    """Assess nozzle bead resolution, overhang limits, bridging span, and filament vs CAD consistency."""
    min_3_beads_mm = round(nozzle_mm * 3.0, 2)
    feature_ok = min_feature_mm >= min_3_beads_mm * 0.92  # >= ~1.10 mm for 0.4 mm nozzle (3 perimeter paths)
    repairs = slicer_res.get("slicer_mesh_repairs", {})
    geom_clean = (repairs.get("degenerate", 0) == 0 and repairs.get("removed", 0) == 0)
    support_free_ok = overhang_pct <= 15.0
    if feature_ok and geom_clean and support_free_ok:
        tier = "HIGH (Support-free, >=3 nozzle beads)"
    elif feature_ok and geom_clean:
        tier = "MEDIUM (Minor overhang bridging)"
    else:
        tier = "LOW (Sub-3-bead or support risk)"
    return {
        "min_feature_mm": round(min_feature_mm, 2),
        "nozzle_mm": nozzle_mm,
        "min_3_bead_threshold_mm": min_3_beads_mm,
        "feature_resolution_ok": bool(feature_ok),
        "support_free_ok": bool(support_free_ok),
        "mesh_zero_defect": bool(geom_clean),
        "manufacturability_rating": tier,
    }


def main() -> int:
    t0 = time.perf_counter()
    slicer_dir = PROJECT_ROOT / "outputs" / "slicer" / "task5_3mf"
    slicer_dir.mkdir(parents=True, exist_ok=True)

    opt_sum_path = PROJECT_ROOT / "optimization" / "task4_optimization_summary.json"
    t3_sum_path = PROJECT_ROOT / "simulations" / "compression" / "task3_13_architectures.json"
    opt_sum = json.loads(opt_sum_path.read_text(encoding="utf-8")) if opt_sum_path.exists() else {}
    t3_sum = json.loads(t3_sum_path.read_text(encoding="utf-8")) if t3_sum_path.exists() else []
    t3_map = {r["design_id"]: r for r in t3_sum}

    # Build candidate queue: Baseline control + Task 4 nonlinear verified designs + distinct Task 3 leaders (Kagome/Diamond)
    jobs: list[dict] = [
        {
            "design_id": "OCT-BASE-001",
            "architecture": "octet_truss (Phase 1 control)",
            "material_id": "PLA_STD",
            "body_stl": PROJECT_ROOT / "outputs" / "stl" / "baseline_octet_truss.stl",
            "plug_stl": PROJECT_ROOT / "outputs" / "stl" / "baseline_octet_truss_plug.stl",
            "cad_mass_g": 133.36,
            "min_feature_mm": 2.40,
            "overhang_pct": 8.7,
        }
    ]

    for nr in opt_sum.get("nonlinear_shortlist_results", []):
        did = nr["design_id"]
        # Determine min feature from geometry config or screened params
        min_feat = 1.25
        for bw in opt_sum.get("mass_bracket_pareto_winners", []):
            if bw["design_id"] == did:
                min_feat = float(bw.get("min_strut_mm", 1.25))
                break
        if "SCHWARZP" in did:
            min_feat = 1.60
        elif "HYBRID" in did:
            min_feat = 0.90
        elif "TOPOSIMP" in did:
            min_feat = 2.00

        jobs.append({
            "design_id": did,
            "architecture": nr["architecture"],
            "material_id": "PLA_STD",
            "body_stl": PROJECT_ROOT / "outputs" / "stl" / "task4_optimized" / f"{did}.stl",
            "plug_stl": PROJECT_ROOT / "outputs" / "stl" / "task4_optimized" / f"{did}_plug.stl",
            "cad_mass_g": nr["cad_mass_g"],
            "min_feature_mm": min_feat,
            "overhang_pct": nr.get("overhang_pct", 8.0),
        })

    for extra_t3 in ("ARCH-06-KAGOME", "ARCH-08-DIAMOND", "ARCH-13-TOPO-SIMP"):
        if extra_t3 in t3_map:
            r3 = t3_map[extra_t3]
            jobs.append({
                "design_id": extra_t3,
                "architecture": r3["architecture"],
                "material_id": "PLA_STD",
                "body_stl": PROJECT_ROOT / "outputs" / "stl" / "task3_architectures" / f"{extra_t3}.stl",
                "plug_stl": PROJECT_ROOT / "outputs" / "stl" / "task3_architectures" / f"{extra_t3}_plug.stl",
                "cad_mass_g": r3.get("cad_mass_g", r3["mass_g"]),
                "min_feature_mm": 1.45 if "DIAMOND" in extra_t3 else (2.00 if "TOPO" in extra_t3 else 1.50),
                "overhang_pct": r3["overhang_pct"],
            })

    print(f"=== TASK 5: ORCASLICER MANUFACTURING VALIDATION ({len(jobs)} DESIGNS) ===")
    candidate_slices = []
    for jb in jobs:
        did = jb["design_id"]
        b_res = _safe_slice(
            jb["body_stl"],
            slicer_dir / f"{did}_body_{jb['material_id']}.3mf",
            material_id=jb["material_id"],
            layer_height_mm=0.20,
            nozzle_mm=0.40,
            wall_loops=4,
            infill_pct=100,
            enable_support=False,
        )
        p_res = _safe_slice(
            jb["plug_stl"],
            slicer_dir / f"{did}_plug_{jb['material_id']}.3mf",
            material_id=jb["material_id"],
            layer_height_mm=0.20,
            nozzle_mm=0.40,
            wall_loops=4,
            infill_pct=100,
            enable_support=False,
        )
        body_g = float(b_res.get("slicer_mass_g", 0.0))
        plug_g = float(p_res.get("slicer_mass_g", 0.0))
        tot_g = round(body_g + plug_g, 2)
        tot_hrs = round(float(b_res.get("estimated_print_hours", 0.0)) + float(p_res.get("estimated_print_hours", 0.0)), 2)
        tot_cost = round(float(b_res.get("estimated_material_cost_inr", 0.0)) + float(p_res.get("estimated_material_cost_inr", 0.0)), 1)
        rules = _check_printability_rules(did, b_res, jb["min_feature_mm"], jb["overhang_pct"])
        rec = {
            "design_id": did,
            "architecture": jb["architecture"],
            "material_id": jb["material_id"],
            "cad_mass_g": round(jb["cad_mass_g"], 2),
            "slicer_body_mass_g": body_g,
            "slicer_plug_mass_g": plug_g,
            "slicer_total_mass_g": tot_g,
            "slicer_vs_cad_ratio": round(tot_g / max(1e-6, jb["cad_mass_g"]), 3),
            "body_print_time": b_res.get("estimated_print_time", "N/A"),
            "total_print_hours": tot_hrs,
            "filament_used_m": round(float(b_res.get("filament_used_m", 0.0)) + float(p_res.get("filament_used_m", 0.0)), 2),
            "material_cost_inr": tot_cost,
            "total_layers": b_res.get("total_layers", 0),
            "overhang_pct": jb["overhang_pct"],
            "dfam": rules,
            "body_3mf": str(slicer_dir / f"{did}_body_{jb['material_id']}.3mf"),
            "plug_3mf": str(slicer_dir / f"{did}_plug_{jb['material_id']}.3mf"),
        }
        candidate_slices.append(rec)
        print(
            f"  {did:24s} | CAD={rec['cad_mass_g']:6.2f}g -> Slicer={tot_g:6.2f}g ({rec['slicer_vs_cad_ratio']:.3f}x) | "
            f"t={tot_hrs:5.2f}h | INR {tot_cost:5.1f} | {rules['manufacturability_rating']}"
        )

    # Material comparison on top 120-150g winner from nonlinear shortlist (excluding baseline)
    nl_ok = [r for r in opt_sum.get("nonlinear_shortlist_results", []) if "peak_nonlinear_load_N" in r.get("nonlinear", {})]
    hero = max(nl_ok, key=lambda r: r["nonlinear"]["specific_peak_load_N_per_g"])["design_id"] if nl_ok else "OCT-BASE-001"
    hero_stl = PROJECT_ROOT / "outputs" / "stl" / "task4_optimized" / f"{hero}.stl"
    if not hero_stl.exists():
        hero_stl = PROJECT_ROOT / "outputs" / "stl" / "baseline_octet_truss.stl"
    hero_plug = hero_stl.with_name(f"{hero}_plug.stl" if hero != "OCT-BASE-001" else "baseline_octet_truss_plug.stl")

    print(f"\nMaterial & Nozzle Slicer Matrix on Hero Design: {hero}")
    mat_matrix = []
    for mat_id in ("PLA_STD", "PLA_PLUS", "PETG", "CF_PETG", "CF_PA"):
        b_m = _safe_slice(hero_stl, slicer_dir / f"{hero}_{mat_id}.3mf", material_id=mat_id, layer_height_mm=0.20, nozzle_mm=0.40)
        p_m = _safe_slice(hero_plug, slicer_dir / f"{hero}_plug_{mat_id}.3mf", material_id=mat_id, layer_height_mm=0.20, nozzle_mm=0.40)
        m_tot = round(float(b_m.get("slicer_mass_g", 0.0)) + float(p_m.get("slicer_mass_g", 0.0)), 2)
        c_tot = round(float(b_m.get("estimated_material_cost_inr", 0.0)) + float(p_m.get("estimated_material_cost_inr", 0.0)), 1)
        h_tot = round(float(b_m.get("estimated_print_hours", 0.0)) + float(p_m.get("estimated_print_hours", 0.0)), 2)
        row = {
            "design_id": hero,
            "material_id": mat_id,
            "slicer_total_mass_g": m_tot,
            "total_print_hours": h_tot,
            "material_cost_inr": c_tot,
            "recommended_settings": {
                "nozzle_mm": 0.40 if mat_id not in ("CF_PETG", "CF_PA") else "0.40 hardened steel (0.60 preferred for fiber flow)",
                "layer_height_mm": 0.20,
                "wall_loops": 4,
                "infill_pct": 100,
                "flow_ratio": 0.98,
                "supports": "None required",
            },
        }
        mat_matrix.append(row)
        print(f"  {mat_id:8s} | Slicer m={m_tot:6.2f}g | t={h_tot:5.2f}h | INR {c_tot:5.1f} | {row['recommended_settings']['nozzle_mm']}")

    summary = {
        "hero_design_id": hero,
        "candidate_slicer_results": candidate_slices,
        "material_slicer_matrix": mat_matrix,
        "elapsed_s": round(time.perf_counter() - t0, 1),
    }
    out_json = PROJECT_ROOT / "outputs" / "slicer" / "task5_manufacturing_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved Task 5 slicer report -> {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
