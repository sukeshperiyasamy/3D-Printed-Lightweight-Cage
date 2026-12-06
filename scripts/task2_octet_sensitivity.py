"""Task 2: Systematic sensitivity and ablation study on octet-truss optimization levers."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import time
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from simulations.beam_fea import run_beam_compression_fea
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea


def make_variant(base_cfg: dict, vid: str, overrides: dict) -> dict:
    c = copy.deepcopy(base_cfg)
    c["design_id"] = vid
    c.update(overrides)
    return c


def main() -> int:
    base_cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    # Set audit-corrected defaults for Task 2 base
    base_cfg["architecture"] = "octet_uniform"
    base_cfg["inset_envelope"] = True
    base_cfg["egg_insertion_opening"]["opening_diameter_mm"] = 51.0
    base_cfg["egg_insertion_opening"]["plug_flange_thickness_mm"] = 1.2
    base_cfg["egg_insertion_opening"]["plug_ledge_width_mm"] = 2.4
    base_cfg["plate_style"] = "annular"
    base_cfg["strut_segments"] = 10

    mat = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]["PLA_STD"]
    rho = float(mat["density_g_cm3"]["nominal"])
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sig_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sig_tz = float(mat["tensile_strength_z_mpa"]["nominal"])

    variants = [
        ("OCT-CLIPPED-CTRL", {"inset_envelope": False, "architecture": "octet_uniform"}),
        ("OCT-INSET-BASE", {"inset_envelope": True, "architecture": "octet_uniform"}),
        ("OCT-NO-MIDHORIZ", {"inset_envelope": True, "architecture": "octet_uniform", "include_mid_horiz_frame": False}),
        ("OCT-RIBBED-RING", {"inset_envelope": True, "architecture": "octet_uniform", "plate_style": "ribbed_ring", "include_mid_horiz_frame": False}),
        ("OCT-VCOL-28", {"architecture": "octet_graded", "d_vert_mm": 2.8, "d_diag_mm": 2.0, "d_horiz_mm": 1.6, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-VCOL-32", {"architecture": "octet_graded", "d_vert_mm": 3.2, "d_diag_mm": 1.8, "d_horiz_mm": 1.5, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-RADGRAD", {"architecture": "octet_graded", "d_vert_mm": 2.8, "d_diag_mm": 2.0, "d_horiz_mm": 1.6, "radial_grade": 0.30, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-ZGRAD", {"architecture": "octet_graded", "d_vert_mm": 2.8, "d_diag_mm": 2.0, "d_horiz_mm": 1.6, "z_grade": 0.20, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-CELL-3X3X3", {"architecture": "octet_graded", "n_cells": [3, 3, 3], "d_vert_mm": 3.4, "d_diag_mm": 2.5, "d_horiz_mm": 2.0, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-CELL-5X5X5", {"architecture": "octet_graded", "n_cells": [5, 5, 5], "d_vert_mm": 2.3, "d_diag_mm": 1.6, "d_horiz_mm": 1.4, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-ANISO-443", {"architecture": "octet_graded", "n_cells": [4, 4, 3], "d_vert_mm": 3.0, "d_diag_mm": 2.1, "d_horiz_mm": 1.6, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
        ("OCT-FILLET-140", {"architecture": "octet_graded", "d_vert_mm": 3.2, "d_diag_mm": 1.8, "d_horiz_mm": 1.5, "junction_node_scale": 1.40, "add_vertical_columns": True, "include_mid_horiz_frame": False, "plate_style": "ribbed_ring"}),
    ]

    results = []
    for vid, ov in variants:
        t0 = time.perf_counter()
        c = make_variant(base_cfg, vid, ov)
        g = build_architecture_graph(c)
        body, plug, g = build_graph_solids(c, graph=g)
        geom = evaluate_geometry_and_rules(body, c, rho, plug_solid=plug)
        mass_g = float(geom["estimated_total_mass_g"])

        fea = run_beam_compression_fea(
            g, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz,
            platen_friction="frictionless", estimated_mass_g=mass_g, subdivide_per_strut=2,
        )
        # Coupled local-global elastic buckling load (resolved via n_sub=2) & pinned lower bound
        row = {
            "design_id": vid,
            "mass_g": mass_g,
            "all_checks": geom["all_checks_passed"],
            "overhang_pct": geom["steep_overhang_pct"],
            "n_struts": len(g.edges),
            "stiffness_N_per_mm": fea["effective_stiffness_n_per_mm"],
            "euler_pin_K1_N": fea["load_local_euler_pin_k1_n"],
            "coupled_eigen_buckle_N": fea["load_global_eigen_buckle_n"],
            "first_comp_yield_N": fea["load_first_comp_yield_n"],
            "cavity_intrusion_1mm": fea["cavity_inward_intrusion_mm_at_ref_disp"],
            "spec_stiffness_N_per_mm_g": round(fea["effective_stiffness_n_per_mm"] / mass_g, 2),
            "spec_coupled_buckle_N_per_g": round((fea["load_global_eigen_buckle_n"] or 0.0) / mass_g, 2),
            "spec_euler_k1_N_per_g": round((fea["load_local_euler_pin_k1_n"] or 0.0) / mass_g, 2),
            "spec_yield_N_per_g": round(fea["load_first_comp_yield_n"] / mass_g, 2),
            "time_s": round(time.perf_counter() - t0, 2),
        }
        results.append(row)
        print(
            f"{vid:18s} | m={mass_g:6.2f}g | K={row['stiffness_N_per_mm']:7.1f} | "
            f"EigBuckle={row['coupled_eigen_buckle_N']:8.1f}N ({row['spec_coupled_buckle_N_per_g']:5.1f} N/g) | "
            f"EulerK1={row['euler_pin_K1_N']:6.1f}N | Yield={row['first_comp_yield_N']:7.1f}N | OH={row['overhang_pct']:4.1f}%"
        )

    out_dir = PROJECT_ROOT / "simulations" / "compression"
    (out_dir / "task2_octet_sensitivity.json").write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Verify top Task 2 candidate vs OCT-INSET-BASE with 3D CalculiX C3D8I (0.90 mm safe quarter hex mesh)
    top_vid = max(results, key=lambda r: min(r["coupled_eigen_buckle_N"], r["first_comp_yield_N"]) / r["mass_g"])["design_id"]
    print(f"\nRunning 3D CalculiX C3D8I verification on OCT-INSET-BASE vs {top_vid}...")
    solid_checks = {}
    vmap = dict(variants)
    for check_vid in ("OCT-INSET-BASE", top_vid):
        ov = vmap[check_vid]
        c = make_variant(base_cfg, check_vid, ov)
        g = build_architecture_graph(c)
        body, plug, g = build_graph_solids(c, graph=g)
        geom = evaluate_geometry_and_rules(body, c, rho, plug_solid=plug)
        ccx_res = run_solid_linear_and_nonlinear_fea(
            cfg=c,
            work_dir=out_dir / "task2_3d",
            job_name=f"{check_vid}_090",
            E_mpa=E_z,
            poisson=nu,
            sigma_yield_comp_mpa=sig_c,
            sigma_tensile_z_mpa=sig_tz,
            estimated_mass_g=geom["estimated_total_mass_g"],
            graph=g,
            use_quarter_symmetry=True,
            pitch_mm=0.90,
            run_nonlinear=False,
        )
        solid_checks[check_vid] = ccx_res
        print(
            f"  3D C3D8I {check_vid}: m={geom['estimated_total_mass_g']}g, K={ccx_res['lin_stiffness_N_per_mm']} N/mm, "
            f"p99_VM={ccx_res['lin_p99_vm_mpa']} MPa, max_VM={ccx_res['lin_max_vm_mpa']} MPa, SCF={ccx_res['lin_scf']}x"
        )
    (out_dir / "task2_octet_3d_verification.json").write_text(json.dumps(solid_checks, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
