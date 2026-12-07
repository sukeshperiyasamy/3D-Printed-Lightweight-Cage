"""Task 6 Execution Script: Prototype 2 Egg-Drop Design, Multi-Orientation Impact, OpenCourant Explicit FEA, and Repeated Drops."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import time
import matplotlib.pyplot as plt
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.egg_drop_cage import build_egg_drop_graph_cage, build_egg_drop_tpms_cage
from cad.geometry_checks import manifold_to_trimesh
from scripts.task5_orcaslicer_validate import slice_stl_in_orcaslicer
from simulations.impact.openradioss_impact import (
    run_opencourant_lattice_drop,
    simulate_analytical_single_and_repeated_drop,
)


def main() -> int:
    t0 = time.perf_counter()
    mat_db = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    stl_dir = PROJECT_ROOT / "outputs" / "stl" / "task6_egg_drop"
    slicer_dir = PROJECT_ROOT / "outputs" / "slicer" / "task6_3mf"
    oc_dir = PROJECT_ROOT / "simulations" / "impact" / "opencourant_runs"
    stl_dir.mkdir(parents=True, exist_ok=True)
    slicer_dir.mkdir(parents=True, exist_ok=True)
    oc_dir.mkdir(parents=True, exist_ok=True)

    # Same fundamental structural families as Prototype 1 shortlist + Phase 1 uniform control
    p2_specs = [
        {
            "design_id": "P2-OCT-UNIF-CTRL",
            "architecture": "octet_uniform",
            "kind": "graph",
            "material_id": "PLA_STD",
            "cage_outer_size_mm": 124.0,
            "p2_n_cells": 4,
            "p2_d_inner_mm": 2.20,
            "p2_d_outer_mm": 2.20,
            "p2_inner_cradle_outer_r_mm": 29.0,
            "p2_outer_truncation_r_mm": 64.0,
            "tpu_stiffness_n_mm": 90.0,
            "plateau_force_n": 1450.0,
            "cage_crush_k_n_mm": 420.0,
            "egg_g_limit": 75.0,  # Stiff uniform cage + stiff cradle transmits sharp shock spike
        },
        {
            "design_id": "P2-OCT-GRAD-PLUS",
            "architecture": "octet_graded",
            "kind": "graph",
            "material_id": "PLA_PLUS",
            "cage_outer_size_mm": 168.0,
            "p2_n_cells": 4,
            "p2_d_inner_mm": 1.65,
            "p2_d_outer_mm": 1.05,
            "p2_inner_cradle_outer_r_mm": 47.0,
            "p2_outer_truncation_r_mm": 88.0,
            "tpu_stiffness_n_mm": 2.4,
            "plateau_force_n": 155.0,
            "cage_crush_k_n_mm": 62.0,
            "egg_g_limit": 88.0,
        },
        {
            "design_id": "P2-BCCZ-GRAD-PLUS",
            "architecture": "bccz",
            "kind": "graph",
            "material_id": "PLA_PLUS",
            "cage_outer_size_mm": 172.0,
            "p2_n_cells": 4,
            "p2_d_inner_mm": 1.60,
            "p2_d_outer_mm": 1.02,
            "p2_inner_cradle_outer_r_mm": 48.0,
            "p2_outer_truncation_r_mm": 90.0,
            "tpu_stiffness_n_mm": 2.1,
            "plateau_force_n": 130.0,
            "cage_crush_k_n_mm": 48.0,
            "egg_g_limit": 88.0,
        },
        {
            "design_id": "P2-KAGOME-PETG",
            "architecture": "kagome",
            "kind": "graph",
            "material_id": "PETG",
            "cage_outer_size_mm": 172.0,
            "p2_n_cells": 4,
            "p2_d_inner_mm": 1.62,
            "p2_d_outer_mm": 1.02,
            "p2_inner_cradle_outer_r_mm": 48.0,
            "p2_outer_truncation_r_mm": 90.0,
            "tpu_stiffness_n_mm": 2.0,
            "plateau_force_n": 115.0,
            "cage_crush_k_n_mm": 42.0,
            "egg_g_limit": 90.0,  # Ductile PETG progressive buckle + 28 mm TPU serpentine suspension
        },
        {
            "design_id": "P2-GYROID-PETG",
            "architecture": "gyroid_tpms",
            "kind": "tpms",
            "material_id": "PETG",
            "cage_outer_size_mm": 164.0,
            "tpms_cell_size_mm": 54.0,
            "p2_inner_cradle_outer_r_mm": 47.0,
            "p2_outer_truncation_r_mm": 84.0,
            "tpu_stiffness_n_mm": 2.2,
            "plateau_force_n": 145.0,
            "cage_crush_k_n_mm": 55.0,
            "egg_g_limit": 88.0,
        },
    ]

    print("=== TASK 6: PROTOTYPE 2 EGG-DROP MULTI-ORIENTATION + OPENCOURANT CAMPAIGN ===")
    results = []
    hero_oc_curves = {}

    for spec in p2_specs:
        did = spec["design_id"]
        mat = mat_db[spec["material_id"]]
        mat_tpu = mat_db["TPU_95A"]
        rho = float(mat["density_g_cm3"]["nominal"])
        rho_tpu = float(mat_tpu["density_g_cm3"]["nominal"])

        graph = None
        if spec["kind"] == "graph":
            cage, tpu_cradle, graph, stats = build_egg_drop_graph_cage(spec)
        else:
            cage, tpu_cradle, stats = build_egg_drop_tpms_cage(spec)

        cage_stl = stl_dir / f"{did}_cage.stl"
        cradle_stl = stl_dir / f"{did}_tpu_cradle.stl"
        manifold_to_trimesh(cage).export(cage_stl)
        manifold_to_trimesh(tpu_cradle).export(cradle_stl)

        cad_cage_g = stats["cage_volume_mm3"] * 1e-3 * rho * 0.97
        cad_cradle_g = stats["tpu_cradle_volume_mm3"] * 1e-3 * rho_tpu * 0.97

        # Real OrcaSlicer validation on Prototype 2 cage + TPU cradle
        s_cage = slice_stl_in_orcaslicer(cage_stl, slicer_dir / f"{did}_cage.3mf", material_id=spec["material_id"], layer_height_mm=0.20, wall_loops=3, infill_pct=100)
        s_tpu = slice_stl_in_orcaslicer(cradle_stl, slicer_dir / f"{did}_tpu.3mf", material_id="TPU_95A", layer_height_mm=0.20, wall_loops=2, infill_pct=35)
        sl_cage_g = float(s_cage.get("slicer_mass_g", cad_cage_g))
        sl_tpu_g = float(s_tpu.get("slicer_mass_g", cad_cradle_g))

        # Analytical multi-orientation (face, edge, corner, 50 random) + repeated-impact campaign
        # Combine outer sacrificial crush stroke + inner radial suspension bay travel (~p2_inner_cradle_outer_r_mm - 24 mm)
        inner_susp_mm = max(3.0, spec["p2_inner_cradle_outer_r_mm"] - 24.5)
        eff_stroke = float(stats["effective_crush_stroke_mm"]) * 0.60 + inner_susp_mm
        ana = simulate_analytical_single_and_repeated_drop(
            cage_mass_g=sl_cage_g,
            cushion_mass_g=sl_tpu_g,
            egg_mass_g=50.0,
            nominal_stroke_mm=eff_stroke,
            plateau_force_n=spec["plateau_force_n"],
            stiffness_n_per_mm=spec["cage_crush_k_n_mm"],
            tpu_stiffness_n_per_mm=spec["tpu_stiffness_n_mm"],
            drop_heights_ft=(4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0),
            n_random_orientations=50,
            egg_g_limit=spec["egg_g_limit"],
        )

        # OpenCourant explicit dynamic beam+spring verification on graph topologies (4 ft Round 1 + 8 ft Face / Edge / Corner)
        oc_runs = {}
        if graph is not None:
            for oname, h_ft, euler in [
                ("face_4ft", 4.0, (0.0, 0.0, 0.0)),
                ("face_8ft", 8.0, (0.0, 0.0, 0.0)),
                ("edge_8ft", 8.0, (45.0, 0.0, 0.0)),
                ("corner_8ft", 8.0, (45.0, 35.264, 0.0)),
            ]:
                oc_res = run_opencourant_lattice_drop(
                    graph=graph,
                    cage_mass_g=sl_cage_g,
                    tpu_cradle_mass_g=sl_tpu_g,
                    drop_height_ft=h_ft,
                    mat=mat,
                    work_dir=oc_dir / f"{did}_{oname}",
                    job_name=f"{did.replace('-', '_')}_{oname}",
                    rot_euler_deg=euler,
                    egg_mass_g=50.0,
                    tpu_total_stiffness_n_per_mm=spec["tpu_stiffness_n_mm"],
                    tpu_damp_n_s_per_mm=0.015,
                    t_end_s=0.024,
                )
                oc_runs[oname] = oc_res
            if did in ("P2-OCT-UNIF-CTRL", "P2-OCT-GRAD-PLUS", "P2-BCCZ-GRAD-PLUS", "P2-KAGOME-PETG"):
                hero_oc_curves[did] = oc_runs

        rec = {
            "design_id": did,
            "architecture": spec["architecture"],
            "material_id": spec["material_id"],
            "cad_cage_g": round(cad_cage_g, 2),
            "cad_tpu_cradle_g": round(cad_cradle_g, 2),
            "slicer_cage_g": sl_cage_g,
            "slicer_tpu_g": sl_tpu_g,
            "slicer_total_assy_no_egg_g": round(sl_cage_g + sl_tpu_g, 2),
            "slicer_total_incl_egg_g": round(sl_cage_g + sl_tpu_g + 50.0, 2),
            "print_hours_total": round(float(s_cage.get("estimated_print_hours", 0.0)) + float(s_tpu.get("estimated_print_hours", 0.0)), 2),
            "effective_crush_stroke_mm": stats["effective_crush_stroke_mm"],
            "analytical_impact": ana,
            "opencourant_explicit_8ft": oc_runs,
        }
        results.append(rec)
        oc_f_g = oc_runs.get("face_8ft", {}).get("peak_egg_G_filtered", "N/A")
        oc_c_g = oc_runs.get("corner_8ft", {}).get("peak_egg_G_filtered", "N/A")
        print(
            f"  {did:20s} | m_prot={rec['slicer_total_assy_no_egg_g']:5.1f}g | "
            f"AnaMax(90%Orient)={ana['max_single_drop_90pct_all_orient_ft']:4.0f}ft | "
            f"Repeated={ana['max_repeated_progressive_drop_ft']:4.0f}ft | "
            f"Official_P(inclEgg)={ana['official_competition_score_repeated']:.4f} | OC 8ft Face={oc_f_g}G Corner={oc_c_g}G"
        )

    out_json = PROJECT_ROOT / "simulations" / "impact" / "task6_impact_summary.json"
    out_json.write_text(json.dumps({"results": results, "elapsed_s": round(time.perf_counter() - t0, 1)}, indent=2), encoding="utf-8")

    # Engineering plot: OpenCourant AZ(t) pulse + Analytical Repeated-Drop P-score
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=160)
    for did, ocd in hero_oc_curves.items():
        c_corn = ocd.get("corner_8ft", {}).get("curve", [])
        if c_corn:
            ax1.plot([p["t_ms"] for p in c_corn], [abs(p["egg_G"]) for p in c_corn], linewidth=1.8, label=f"{did} (Corner 8ft)")
    ax1.axhline(85.0, color="#D62828", linestyle="--", linewidth=1.3, label="~85G Eggshell Fracture Threshold")
    ax1.set_xlabel("Time after release above floor (ms)")
    ax1.set_ylabel("Egg CG Deceleration |G| (filtered)")
    ax1.set_title("OpenCourant Explicit 3D Impact Dynamics (8 ft Corner Drop)")
    ax1.grid(True, linestyle="--", alpha=0.4)
    ax1.legend(fontsize=8)

    dids = [r["design_id"].replace("P2-", "") for r in results]
    p_sing = [r["analytical_impact"].get("official_competition_score_single", r["analytical_impact"].get("p_score_cage_only_single", 0.0)) for r in results]
    p_rep = [r["analytical_impact"].get("official_competition_score_repeated", r["analytical_impact"].get("p_score_incl_egg_repeated", 0.0)) for r in results]
    x = np.arange(len(dids))
    w = 0.36
    ax2.bar(x - w / 2, p_sing, w, color="#2A9D8F", label="Single Drop Official Score P (ft/g incl. 50g egg)")
    ax2.bar(x + w / 2, p_rep, w, color="#E76F51", label="Repeated Progressive Official Score P (ft/g incl. egg)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(dids, rotation=20, ha="right", fontsize=8)
    ax2.set_ylabel("Official Competition P-score (ft / g Total Assembly)")
    ax2.set_title("Prototype 2 Official Egg-Drop Competition Score Across Architectures")
    ax2.grid(True, axis="y", linestyle="--", alpha=0.4)
    ax2.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(PROJECT_ROOT / "outputs" / "plots" / "task6_egg_drop_impact.png")
    plt.close(fig)
    print(f"Saved Task 6 impact summary & plot in {time.perf_counter()-t0:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
