"""Forensic Multi-Fidelity Audit of PARETO-100G-FCC (20,217.8 N Nonlinear Peak) & PARETO-150G-BCCZ."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.topology_graphs import build_graph_solids
from cad.geometry_checks import evaluate_geometry_and_rules
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea


def main() -> int:
    t0 = time.perf_counter()
    opt = json.loads((ROOT / "optimization" / "task4_optimization_summary.json").read_text(encoding="utf-8"))
    winners = {w["design_id"]: w for w in opt["mass_bracket_pareto_winners"]}
    fcc = winners["PARETO-100G-FCC"]

    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    pla = mats["PLA_STD"]

    cfg = {
        "design_id": "PARETO-100G-FCC",
        "external_size_mm": [100.0, 100.0, 100.0],
        "n_cells": [5, 5, 5],
        "strut_segments": 8,
        "inset_envelope": True,
        "outer_boundary_frame": True,
        "prune_dangling_struts": True,
        "top_plate_thickness_mm": 1.6,
        "bottom_plate_thickness_mm": 1.6,
        "bottom_hole_diameter_mm": 38.0,
        "print_fill_factor": 0.97,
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
    cfg.update(fcc["params"])

    body, plug, graph = build_graph_solids(cfg)
    rho = float(pla["density_g_cm3"]["nominal"])
    geom = evaluate_geometry_and_rules(body, cfg, rho, plug_solid=plug)
    cad_vol_cm3 = float(body.volume()) * 1e-3

    audit_dir = ROOT / "simulations" / "compression" / "audit_fcc"
    audit_dir.mkdir(parents=True, exist_ok=True)

    # 1) Fine quarter-symmetry mesh (0.78 mm pitch -> eliminates 1.00 mm voxel over-volume!)
    res_fine = run_solid_linear_and_nonlinear_fea(
        cfg, audit_dir / "qsym_fine", "fcc_qsym_078",
        E_mpa=float(pla["youngs_modulus_z_mpa"]["nominal"]), poisson=float(pla["poisson_ratio"]),
        sigma_yield_comp_mpa=float(pla["yield_strength_compression_mpa"]["nominal"]),
        sigma_tensile_z_mpa=float(pla["tensile_strength_z_mpa"]["nominal"]),
        estimated_mass_g=float(geom["estimated_total_mass_g"]), graph=graph,
        use_quarter_symmetry=True, pitch_mm=0.78, run_nonlinear=True,
        max_comp_disp_mm=3.2, imperfection_amp_mm=0.25,
    )

    # 2) Full-Cube Asymmetric Nonlinear Solve (NO SYMX/SYMY mirror locks -> captures sway/torsion!)
    res_full = run_solid_linear_and_nonlinear_fea(
        cfg, audit_dir / "full_asym", "fcc_full_128",
        E_mpa=float(pla["youngs_modulus_z_mpa"]["nominal"]), poisson=float(pla["poisson_ratio"]),
        sigma_yield_comp_mpa=float(pla["yield_strength_compression_mpa"]["nominal"]),
        sigma_tensile_z_mpa=float(pla["tensile_strength_z_mpa"]["nominal"]),
        estimated_mass_g=float(geom["estimated_total_mass_g"]), graph=graph,
        use_quarter_symmetry=False, pitch_mm=1.28, run_nonlinear=True,
        max_comp_disp_mm=3.2, imperfection_amp_mm=0.30,
    )

    # 3) Lower-Bound Defect Sensitivity (E_min=2100 MPa, sy_min=45 MPa, stz_min=18 MPa, 1/4-sym @ 0.85 mm)
    res_low = run_solid_linear_and_nonlinear_fea(
        cfg, audit_dir / "lower_bound", "fcc_low_085",
        E_mpa=float(pla["youngs_modulus_z_mpa"]["min"]), poisson=float(pla["poisson_ratio"]),
        sigma_yield_comp_mpa=float(pla["yield_strength_compression_mpa"]["min"]),
        sigma_tensile_z_mpa=float(pla["tensile_strength_z_mpa"]["min"]),
        estimated_mass_g=float(geom["estimated_total_mass_g"]), graph=graph,
        use_quarter_symmetry=True, pitch_mm=0.85, run_nonlinear=True,
        max_comp_disp_mm=3.2, imperfection_amp_mm=0.35,
    )

    out = {
        "cad_body_vol_cm3": round(cad_vol_cm3, 2),
        "cad_total_mass_g": geom["estimated_total_mass_g"],
        "slicer_total_mass_g": 97.69,
        "phase2_orig_pitch100": {"vol_cm3": 93.75, "peak_nl_N": 20217.8, "interlayer_tens_N": 14171.2, "cavity_disp_nl_mm": 3.078},
        "fine_qsym_078": res_fine,
        "full_cube_asym_128": res_full,
        "lower_bound_defect_085": res_low,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    (audit_dir / "fcc_audit_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("Audit complete:", out["elapsed_s"], "s")
    for k in ("fine_qsym_078", "full_cube_asym_128", "lower_bound_defect_085"):
        r = out[k]
        nl = r.get("nonlinear") or {}
        print(f"  {k:24s}: vol={r['meshed_full_volume_mm3']/1000:.2f}cm3 lin_K={r['lin_stiffness_N_per_mm']} "
              f"interlayer_lim={r['lin_load_interlayer_tens_N']}N nl_peak={nl.get('peak_nonlinear_load_N')}N "
              f"cav_nl={nl.get('max_cavity_inward_disp_mm')}mm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
