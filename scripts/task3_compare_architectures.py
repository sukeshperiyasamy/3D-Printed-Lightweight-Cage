"""Task 3: Implement, validate, and benchmark all 13 competing lattice architectures at matched ~120g mass."""

from __future__ import annotations

import copy
import json
from pathlib import Path
import sys
import time
import matplotlib.pyplot as plt
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.implicit_tpms import build_implicit_solids
from cad.topo_opt import build_topo_opt_solids
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from simulations.beam_fea import run_beam_compression_fea
from simulations.nonlinear_fea import run_solid_linear_and_nonlinear_fea


def base_template(mat_id: str = "PLA_STD") -> dict:
    return {
        "design_id": "TEMPLATE",
        "architecture": "octet_uniform",
        "material_id": mat_id,
        "external_size_mm": [100.0, 100.0, 100.0],
        "n_cells": [4, 4, 4],
        "strut_diameter_mm": 2.2,
        "strut_segments": 10,
        "junction_node_scale": 1.20,
        "gradient_distribution": "uniform",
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
        "min_printable_feature_mm": 1.15,
        "print_fill_factor": 0.97,
    }


def main() -> int:
    mat = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]["PLA_STD"]
    rho = float(mat["density_g_cm3"]["nominal"])
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sig_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sig_tz = float(mat["tensile_strength_z_mpa"]["nominal"])

    # Tuned near ~115-135 g equivalent mass window for apples-to-apples comparison
    specs = [
        ("ARCH-01-OCTET-UNIF", "graph", True, {"architecture": "octet_uniform", "strut_diameter_mm": 2.25, "plate_style": "ribbed_ring"}),
        ("ARCH-02-OCTET-GRAD", "graph", True, {"architecture": "octet_graded", "d_vert_mm": 3.0, "d_diag_mm": 2.0, "d_horiz_mm": 1.55, "radial_grade": 0.30, "add_vertical_columns": True, "include_mid_horiz_frame": True}),
        ("ARCH-03-BCC", "graph", True, {"architecture": "bcc", "strut_diameter_mm": 3.35, "include_mid_horiz_frame": True}),
        ("ARCH-04-BCCZ", "graph", True, {"architecture": "bccz", "d_vert_mm": 3.25, "d_diag_mm": 2.55, "d_horiz_mm": 1.60, "include_mid_horiz_frame": True}),
        ("ARCH-05-FCC", "graph", True, {"architecture": "fcc", "strut_diameter_mm": 2.65, "include_mid_horiz_frame": True}),
        ("ARCH-06-KAGOME", "graph", False, {"architecture": "kagome", "strut_diameter_mm": 2.35, "add_vertical_columns": True}),
        ("ARCH-07-GYROID", "tpms", False, {"architecture": "gyroid_tpms", "tpms_cell_size_mm": 33.33, "wall_thickness_mm": 1.55}),
        ("ARCH-08-DIAMOND", "tpms", False, {"architecture": "diamond_tpms", "tpms_cell_size_mm": 35.0, "wall_thickness_mm": 1.45}),
        ("ARCH-09-SCHWARZ-P", "tpms", True, {"architecture": "schwarz_p_tpms", "tpms_cell_size_mm": 25.0, "wall_thickness_mm": 1.55}),
        ("ARCH-10-HIERARCH", "graph", True, {"architecture": "hierarchical", "n_cells": [3, 3, 3], "strut_diameter_mm": 2.55, "hier_offset_mm": 2.2, "hier_sub_strut_mm": 1.35, "hier_column_bays": 3}),
        ("ARCH-11-AUXETIC", "graph", True, {"architecture": "auxetic_reentrant", "n_cells": [4, 4, 4], "strut_diameter_mm": 2.15, "auxetic_reentrant_ratio": 0.24, "auxetic_perimeter_cols": True}),
        ("ARCH-12-HYBRID", "tpms", True, {"architecture": "hybrid_truss_shell", "hybrid_shell_type": "schwarz_p_tpms", "tpms_cell_size_mm": 25.0, "wall_thickness_mm": 1.10, "d_vert_mm": 2.8, "radial_grade": 0.25, "cavity_rim_thickness_mm": 1.2}),
        ("ARCH-13-TOPO-SIMP", "topo", True, {"architecture": "topo_optimized", "topo_vol_frac": 0.115}),
    ]

    stl_dir = PROJECT_ROOT / "outputs" / "stl" / "task3_architectures"
    stl_dir.mkdir(parents=True, exist_ok=True)
    sim_dir = PROJECT_ROOT / "simulations" / "compression" / "task3_architectures"
    sim_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    for aid, kind, use_q_sym, ov in specs:
        t0 = time.perf_counter()
        cfg = base_template()
        cfg["design_id"] = aid
        cfg.update(ov)

        graph = None
        sdf_grid = None
        topo_meta = None

        if kind == "graph":
            graph = build_architecture_graph(cfg)
            body, plug, graph = build_graph_solids(cfg, graph=graph)
        elif kind == "tpms":
            body, plug, sdf_grid = build_implicit_solids(cfg, grid_n=91)
        else:
            body, plug, sdf_grid, topo_meta = build_topo_opt_solids(cfg, vol_frac_target=float(cfg.get("topo_vol_frac", 0.115)), out_grid_n=81)

        geom = evaluate_geometry_and_rules(body, cfg, rho, plug_solid=plug)
        mass_g = float(geom["estimated_total_mass_g"])
        manifold_to_trimesh(body).export(stl_dir / f"{aid}.stl")
        if plug is not None and not plug.is_empty():
            manifold_to_trimesh(plug).export(stl_dir / f"{aid}_plug.stl")

        # Beam screening for graph architectures
        beam_res = None
        if graph is not None:
            beam_res = run_beam_compression_fea(
                graph, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz,
                platen_friction="frictionless", estimated_mass_g=mass_g, subdivide_per_strut=2,
            )

        # Consistent 3D CalculiX solid evaluation (pitch 1.00 mm quarter or 1.11 mm full for chiral TPMS/Kagome)
        pitch = 1.00 if use_q_sym else 1.1111
        solid_res = run_solid_linear_and_nonlinear_fea(
            cfg=cfg, work_dir=sim_dir, job_name=aid, E_mpa=E_z, poisson=nu,
            sigma_yield_comp_mpa=sig_c, sigma_tensile_z_mpa=sig_tz, estimated_mass_g=mass_g,
            graph=graph, precomputed_sdf=sdf_grid, use_quarter_symmetry=use_q_sym,
            pitch_mm=pitch, run_nonlinear=False,
        )

        # Normalize stiffness by CAD mass for fair comparison
        k_solid = solid_res["lin_stiffness_N_per_mm"]
        load_p99 = solid_res["lin_load_p99_yield_N"]
        load_tz = solid_res["lin_load_interlayer_tens_N"]
        # Use coupled frame buckling where graph available, else solid yield/interlayer screening
        eig_buckle = beam_res["load_global_eigen_buckle_n"] if beam_res else None
        effective_onset = min([v for v in (load_p99, load_tz, eig_buckle) if v is not None])

        row = {
            "design_id": aid,
            "architecture": cfg["architecture"],
            "kind": kind,
            "symmetry": "1/4" if use_q_sym else "full",
            "mass_g": mass_g,
            "all_checks_passed": geom["all_checks_passed"],
            "overhang_pct": geom["steep_overhang_pct"],
            "solid_3d_stiffness_N_per_mm": k_solid,
            "solid_3d_spec_stiffness_N_per_mm_g": round(k_solid / mass_g, 2),
            "solid_p99_vm_MPa": solid_res["lin_p99_vm_mpa"],
            "solid_max_vm_MPa": solid_res["lin_max_vm_mpa"],
            "solid_scf": solid_res["lin_scf"],
            "solid_load_p99_yield_N": load_p99,
            "solid_load_interlayer_tens_N": load_tz,
            "beam_coupled_buckle_N": eig_buckle,
            "screening_limiting_onset_N": round(effective_onset, 1),
            "screening_specific_onset_N_per_g": round(effective_onset / mass_g, 2),
            "cavity_intrusion_1mm_mm": solid_res["cavity_inward_disp_at_1mm_mm"],
            "time_s": round(time.perf_counter() - t0, 1),
        }
        if topo_meta:
            row["topo_meta"] = {"iterations": topo_meta["iterations"], "opt_time_s": topo_meta["opt_time_s"]}
        rows.append(row)
        print(
            f"{aid:19s} | m={mass_g:6.2f}g | OK={str(geom['all_checks_passed']):5s} | "
            f"K3D={k_solid:7.1f} ({row['solid_3d_spec_stiffness_N_per_mm_g']:5.1f}/g) | "
            f"SCF={row['solid_scf']:4.2f} | Onset={row['screening_limiting_onset_N']:7.1f}N ({row['screening_specific_onset_N_per_g']:5.1f} N/g) | "
            f"OH={row['overhang_pct']:4.1f}% | {row['time_s']}s"
        )

    rows_sorted = sorted(rows, key=lambda r: r["screening_specific_onset_N_per_g"], reverse=True)
    out_json = PROJECT_ROOT / "simulations" / "compression" / "task3_13_architectures.json"
    out_json.write_text(json.dumps(rows_sorted, indent=2), encoding="utf-8")

    # Comparative bar chart
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6), dpi=160)
    ids = [r["design_id"].replace("ARCH-", "") for r in rows_sorted]
    spec_k = [r["solid_3d_spec_stiffness_N_per_mm_g"] for r in rows_sorted]
    spec_on = [r["screening_specific_onset_N_per_g"] for r in rows_sorted]
    y_pos = np.arange(len(ids))

    ax1.barh(y_pos, spec_k, color="#2A9D8F", edgecolor="#222")
    ax1.set_yticks(y_pos); ax1.set_yticklabels(ids, fontsize=8.5); ax1.invert_yaxis()
    ax1.set_xlabel("Specific 3D Stiffness (N/mm per g)")
    ax1.set_title("13 Architectures: Specific Axial Stiffness (3D CalculiX)")
    ax1.grid(axis="x", linestyle="--", alpha=0.4)

    ax2.barh(y_pos, spec_on, color="#E76F51", edgecolor="#222")
    ax2.set_yticks(y_pos); ax2.set_yticklabels(ids, fontsize=8.5); ax2.invert_yaxis()
    ax2.set_xlabel("Specific Limiting Onset Load (N/g)")
    ax2.set_title("13 Architectures: Specific Limiting Load (Yield/Interlayer/Buckle)")
    ax2.grid(axis="x", linestyle="--", alpha=0.4)

    plt.tight_layout()
    plt.savefig(PROJECT_ROOT / "outputs" / "plots" / "task3_13_architectures_benchmark.png")
    plt.close(fig)
    print(f"\nSaved Task 3 benchmark JSON & plot to {out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
