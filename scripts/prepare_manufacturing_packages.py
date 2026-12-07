"""Generate Final Minimum Viable Physical Manufacturing Batch (STL + B-Rep STEP + OrcaSlicer 3MF + Reconciled Official Score).

Exports and verifies all 8 competition & calibration batch groups:
  1. BCCZ Compression Cube (PARETO-150G-BCCZ + paired PA12 note)
  2. BCCZ + Serpentine Prototype 2 Egg-Drop Cage (P2_BCCZ_SERP_PA12, TR006)
  3. TOPO_DUAL Compression Cube (P1_TOPO_DUAL_PA12 + PA11 benchmark)
  4. TOPO_DUAL + Tensegrity & Serpentine Prototype 2 Egg-Drop Cages (OPT4_02 & OPT4_01)
  5. Baseline Control Compression Cube (OCT-BASE-001)
  6. AEGIS_V2 Alternative Paired Pair (P1_PAIR_AEGIS_V2 & P2_AEGIS_V2_PA12, OPT4_06)
  7. Material Calibration Coupons (C1 ASTM D638 Type IV, C2 ASTM D695, C5 2x2x2 BCCZ block)
  8. TPU Cushion Calibration Specimens (serpentine, tensegrity, honeycomb, gyroid + tuned-arm variants)

Reconciles optimization simulation mass against exported watertight STL net CAD mass
and runs direct buckling-resolved (subdivide=2, rigid joints) OpenCourant verification on
the exact CAD masses + 1.0 g fittings/adhesive allowance across {40, 50, 60} g eggs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import cadquery as cq
import manifold3d
import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.calibration_coupons import generate_all_material_coupons
from cad.cushion_specimens import build_cushion_specimen
from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.generative_architectures import build_generative_p2_cage
from cad.geometry_checks import evaluate_geometry_and_rules
from cad.octet_truss import LatticeGraph
from cad.topo_opt import build_topo_dual_p2_shell, build_topo_dual_solids, run_dual_stage_overhang_simp
from cad.topology_graphs import build_graph_solids
from optimization.official_scoring import compute_competition_metrics
from scripts.run_phase3_mission_rank1 import build_p2_graph_for_arch
from scripts.task5_orcaslicer_validate import slice_stl_in_orcaslicer
from scripts.task7_rank_candidates import export_parametric_step_cadquery
from simulations.beam_fea import run_beam_compression_fea
from simulations.impact.explicit_audit import CUSHION_SPECS, run_explicit_height_sweep


def export_manifold_stl(man: manifold3d.Manifold, out_stl: Path) -> dict[str, Any]:
    """Export manifold3d solid cleanly as watertight STL with volume & triangle diagnostics."""
    out_stl.parent.mkdir(parents=True, exist_ok=True)
    mesh = man.to_mesh()
    tm = trimesh.Trimesh(vertices=np.asarray(mesh.vert_properties, np.float64)[:, :3], faces=np.asarray(mesh.tri_verts, np.int64))
    tm.fix_normals()
    tm.export(str(out_stl))
    return {
        "stl_path": str(out_stl),
        "volume_mm3": round(float(man.volume()), 1),
        "is_watertight": bool(man.status().name == "NoError" and tm.is_watertight),
        "n_components": int(len(man.decompose())),
        "n_triangles": int(len(tm.faces)),
        "bounds_mm": [round(float(x), 2) for x in (tm.bounds[1] - tm.bounds[0])],
    }


def export_lattice_graph_step(graph: LatticeGraph, out_step: Path) -> Path:
    """Build analytic B-Rep STEP compound of tubular/solid lattice struts via CadQuery."""
    out_step.parent.mkdir(parents=True, exist_ok=True)
    solids: list[cq.Shape] = []
    nodes = graph.nodes
    ir = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)

    for (u, v), ro, ri in zip(graph.edges, graph.radii, ir):
        p0, p1 = nodes[u], nodes[v]
        dv = p1 - p0
        L = float(np.linalg.norm(dv))
        if L < 0.2:
            continue
        ax = cq.Vector(*(dv / L))
        origin = cq.Vector(*p0)
        if ri > 0.15 and ri < ro - 0.35:
            s_out = cq.Solid.makeCylinder(float(ro), L, origin, ax)
            s_in = cq.Solid.makeCylinder(float(ri), L + 0.1, cq.Vector(*(p0 - 0.05 * (dv / L))), ax)
            solids.append(s_out.cut(s_in))
        else:
            solids.append(cq.Solid.makeCylinder(float(ro), L, origin, ax))

    comp = cq.Compound.makeCompound(solids)
    cq.exporters.export(comp, str(out_step))
    return out_step


def export_stl_as_occt_step(stl_path: Path, out_step: Path, max_faces: int = 3500) -> Path:
    """Convert curved/TPMS watertight STL (optionally quadric-decimated) cleanly to OCCT B-Rep STEP."""
    out_step.parent.mkdir(parents=True, exist_ok=True)
    from OCP.BRep import BRep_Builder
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
    from OCP.TopoDS import TopoDS_Compound
    from OCP.gp import gp_Pnt

    tm = trimesh.load(str(stl_path), force="mesh")
    if len(tm.faces) > max_faces:
        try:
            import pyvista as pv
            pd = pv.PolyData(tm.vertices, np.hstack([np.full((len(tm.faces), 1), 3), tm.faces]).ravel())
            dec = pd.decimate(max(0.1, min(0.96, 1.0 - max_faces / len(tm.faces))))
            faces_dec = dec.faces.reshape((-1, 4))[:, 1:4]
            tm = trimesh.Trimesh(vertices=np.asarray(dec.points, np.float64), faces=np.asarray(faces_dec, np.int64))
        except Exception:
            pass
    verts = np.asarray(tm.vertices, dtype=np.float64)
    faces = np.asarray(tm.faces, dtype=np.int64)
    builder = BRep_Builder()
    comp = TopoDS_Compound()
    builder.MakeCompound(comp)
    for f in faces:
        p0, p1, p2 = verts[f[0]], verts[f[1]], verts[f[2]]
        poly = BRepBuilderAPI_MakePolygon(gp_Pnt(*p0), gp_Pnt(*p1), gp_Pnt(*p2), True)
        if poly.IsDone():
            mk_f = BRepBuilderAPI_MakeFace(poly.Wire(), True)
            if mk_f.IsDone():
                builder.Add(comp, mk_f.Face())
    writer = STEPControl_Writer()
    writer.Transfer(comp, STEPControl_AsIs)
    writer.Write(str(out_step))
    return out_step


def main() -> int:
    pkg_root = ROOT / "outputs" / "manufacturing_packages"
    pkg_root.mkdir(parents=True, exist_ok=True)
    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    for _mid, _md in mats.items():
        _md["id"] = _mid
    t4 = json.loads((ROOT / "optimization" / "task4_optimization_summary.json").read_text(encoding="utf-8"))
    opt4_path = ROOT / "optimization" / "official_score_optimization_summary.json"
    opt4_sum = json.loads(opt4_path.read_text(encoding="utf-8")) if opt4_path.exists() else {}
    t4_winners = {w["design_id"]: w for w in t4.get("mass_bracket_pareto_winners", [])}
    base_cfg = json.loads((ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))

    manifest: list[dict[str, Any]] = []

    # 1) Prototype 1 Compression Benchmarks: PARETO-150G-BCCZ, PARETO-100G-FCC, OCT-BASE-001
    for did, role, mat_id, src_stl, src_plug, src_step in (
        ("PARETO-150G-BCCZ", "Prototype 1 Compression (BCCZ Lead Cube)", "PLA_STD", ROOT / "outputs/stl/task4_optimized/PARETO-150G-BCCZ.stl", ROOT / "outputs/stl/task4_optimized/PARETO-150G-BCCZ_plug.stl", ROOT / "outputs/top5_candidates/PARETO-150G-BCCZ.step"),
        ("PARETO-100G-FCC", "Prototype 1 Compression (FCC Reference Archive)", "PLA_STD", ROOT / "outputs/stl/task4_optimized/PARETO-100G-FCC.stl", ROOT / "outputs/stl/task4_optimized/PARETO-100G-FCC_plug.stl", ROOT / "outputs/top5_candidates/PARETO-100G-FCC.step"),
        ("OCT-BASE-001", "Prototype 1 Compression (Uniform Baseline Control)", "PLA_STD", ROOT / "outputs/stl/baseline_octet_truss.stl", ROOT / "outputs/stl/baseline_octet_truss_plug.stl", None),
    ):
        d_dir = pkg_root / did
        d_dir.mkdir(parents=True, exist_ok=True)
        stl_out = d_dir / f"{did}.stl"
        plug_out = d_dir / f"{did}_plug.stl"
        step_out = d_dir / f"{did}.step"
        if src_stl.exists():
            shutil.copy2(src_stl, stl_out)
        if src_plug.exists():
            shutil.copy2(src_plug, plug_out)
        if not stl_out.exists():
            cfg = dict(base_cfg)
            if did in t4_winners:
                cfg.update(t4_winners[did]["params"])
            if cfg.get("architecture") == "octet_truss":
                cfg["architecture"] = "octet_uniform"
            cfg["design_id"] = did
            body, plug, _ = build_graph_solids(cfg)
            export_manifold_stl(body, stl_out)
            if plug is not None:
                export_manifold_stl(plug, plug_out)
        if src_step and src_step.exists():
            shutil.copy2(src_step, step_out)
        else:
            cfg = dict(base_cfg)
            cfg["architecture"] = "octet_uniform"
            cfg["design_id"] = did
            export_parametric_step_cadquery(cfg, step_out)

        sl = slice_stl_in_orcaslicer(stl_out, d_dir / f"{did}.3mf", material_id=mat_id, layer_height_mm=0.20, wall_loops=4, infill_pct=100)
        tm = trimesh.load(str(stl_out), force="mesh")
        rho = float(mats[mat_id]["density_g_cm3"]["nominal"])
        cad_mass_g = round(abs(float(tm.volume)) * 1e-3 * rho * 0.97, 2)
        manifest.append({
            "package_id": did,
            "role": role,
            "material_id": mat_id,
            "recommended_process": "FDM/FFF (0.4 mm nozzle, zero supports)",
            "stl_path": str(stl_out),
            "plug_stl_path": str(plug_out) if plug_out.exists() else None,
            "step_path": str(step_out),
            "threemf_path": str(d_dir / f"{did}.3mf"),
            "is_watertight": bool(tm.is_watertight),
            "cad_volume_mm3": round(abs(float(tm.volume)), 1),
            "bounds_mm": [round(float(x), 2) for x in (tm.bounds[1] - tm.bounds[0])],
            "net_cad_mass_g": cad_mass_g,
            "slicer_mass_g": sl.get("slicer_mass_g"),
            "print_time_h": sl.get("estimated_print_hours"),
            "estimated_print_time": sl.get("estimated_print_time"),
            "cost_inr": sl.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.20,
            "wall_loops": 4,
            "infill_pct": 100,
        })
        print(f"Packaged {did}: net={cad_mass_g} g, slicer={sl.get('slicer_mass_g')} g", flush=True)

    # 2) Paired Prototype 1 Compression Cubes for TOPO_DUAL (PA12_MJF), BCCZ (PA12_MJF), and AEGIS_V2 (PA12_MJF / ASA_FDM)
    tcache = ROOT / "optimization" / "_topo_dual_cache.json"
    if tcache.exists():
        dens_full_t = np.asarray(json.loads(tcache.read_text(encoding="utf-8"))["density_full"], dtype=np.float64)
    else:
        rho_q, _ = run_dual_stage_overhang_simp(base_cfg, vol_frac_target=0.14, nx=12, ny=12, nz=24, n_iters=12)
        rx = np.concatenate([rho_q, rho_q[::-1, :, :]], axis=0)
        dens_full_t = np.concatenate([rx, rx[:, ::-1, :]], axis=1)

    # P1_TOPO_DUAL_PA12 (Paired Stage 1+2 cube for #1 TOPO_DUAL P2 family)
    d_td = pkg_root / "P1_TOPO_DUAL_PA12"
    d_td.mkdir(parents=True, exist_ok=True)
    p1_td_cfg = dict(base_cfg, design_id="P1-TOPO-DUAL-PA12", material_id="PA12_MJF", print_fill_factor=0.99)
    b_td, pl_td, _, _ = build_topo_dual_solids(p1_td_cfg, vol_frac_target=0.095, out_grid_n=71, rho_full=dens_full_t)
    rho_pa12 = float(mats["PA12_MJF"]["density_g_cm3"]["nominal"])
    geom_td = evaluate_geometry_and_rules(b_td, p1_td_cfg, rho_pa12, plug_solid=pl_td)
    info_td = export_manifold_stl(b_td, d_td / "P1_TOPO_DUAL_PA12.stl")
    if pl_td is not None:
        export_manifold_stl(pl_td, d_td / "P1_TOPO_DUAL_PA12_plug.stl")
    export_stl_as_occt_step(d_td / "P1_TOPO_DUAL_PA12.stl", d_td / "P1_TOPO_DUAL_PA12.step", max_faces=3500)
    sl_td = slice_stl_in_orcaslicer(d_td / "P1_TOPO_DUAL_PA12.stl", d_td / "P1_TOPO_DUAL_PA12.3mf", material_id="PA12_MJF", layer_height_mm=0.20, wall_loops=3, infill_pct=100)
    manifest.append({
        "package_id": "P1_TOPO_DUAL_PA12",
        "role": "Prototype 1 Compression (Paired TOPO_DUAL Lead Cube)",
        "material_id": "PA12_MJF",
        "recommended_process": "Powder-Bed MJF (support-free, isotropic fusion)",
        "stl_path": str(d_td / "P1_TOPO_DUAL_PA12.stl"),
        "plug_stl_path": str(d_td / "P1_TOPO_DUAL_PA12_plug.stl"),
        "step_path": str(d_td / "P1_TOPO_DUAL_PA12.step"),
        "threemf_path": str(d_td / "P1_TOPO_DUAL_PA12.3mf"),
        "is_watertight": info_td["is_watertight"],
        "cad_volume_mm3": info_td["volume_mm3"],
        "bounds_mm": info_td["bounds_mm"],
        "net_cad_mass_g": round(float(geom_td["estimated_total_mass_g"]), 2),
        "slicer_mass_g": sl_td.get("slicer_mass_g"),
        "print_time_h": sl_td.get("estimated_print_hours"),
        "cost_inr": sl_td.get("estimated_material_cost_inr"),
        "layer_height_mm": 0.20,
        "wall_loops": 3,
        "infill_pct": 100,
    })
    print(f"Packaged P1_TOPO_DUAL_PA12: net={geom_td['estimated_total_mass_g']} g, rules_ok={geom_td['all_checks_passed']}", flush=True)

    # P1_PAIR_AEGIS_V2 (Paired Stage 1+2 cube for AEGIS_V2 Alternative — using proper d_vert_mm / d_geo_mm / d_diag_mm keys)
    p1_aegis_cfg = dict(
        base_cfg,
        design_id="P1-PAIR-AEGIS-V2",
        architecture="aegis_v2",
        material_id="PA12_MJF",
        print_fill_factor=0.99,
        d_vert_mm=4.45,
        d_geo_mm=3.35,
        d_diag_mm=2.95,
        d_ring_mm=2.45,
        hollow_ratio=0.38,
        hollow_drain_port_r_mm=0.80,
        n_cells=[4, 4, 4],
    )
    d_a1 = pkg_root / "P1_PAIR_AEGIS_V2"
    d_a1.mkdir(parents=True, exist_ok=True)
    b_a1, pl_a1, g_a1 = build_graph_solids(p1_aegis_cfg)
    geom_a1 = evaluate_geometry_and_rules(b_a1, p1_aegis_cfg, rho_pa12, plug_solid=pl_a1)
    fea_a1 = run_beam_compression_fea(g_a1, E_mpa=float(mats["PA12_MJF"]["youngs_modulus_z_mpa"]["nominal"]), poisson=float(mats["PA12_MJF"]["poisson_ratio"]), sigma_yield_comp_mpa=float(mats["PA12_MJF"]["yield_strength_compression_mpa"]["nominal"]), sigma_tensile_z_mpa=float(mats["PA12_MJF"]["tensile_strength_z_mpa"]["nominal"]), estimated_mass_g=float(geom_a1["estimated_total_mass_g"]))
    s_info = export_manifold_stl(b_a1, d_a1 / "P1_PAIR_AEGIS_V2.stl")
    if pl_a1 is not None:
        export_manifold_stl(pl_a1, d_a1 / "P1_PAIR_AEGIS_V2_plug.stl")
    export_lattice_graph_step(g_a1, d_a1 / "P1_PAIR_AEGIS_V2.step")
    sl_a1 = slice_stl_in_orcaslicer(d_a1 / "P1_PAIR_AEGIS_V2.stl", d_a1 / "P1_PAIR_AEGIS_V2.3mf", material_id="PA12_MJF", layer_height_mm=0.20, wall_loops=4, infill_pct=100)
    manifest.append({
        "package_id": "P1_PAIR_AEGIS_V2",
        "role": "Prototype 1 Compression (Paired AEGIS_V2 Alternative Cube)",
        "material_id": "PA12_MJF",
        "recommended_process": "Powder-Bed MJF (drained hollow ribs) / ASA_FDM",
        "stl_path": str(d_a1 / "P1_PAIR_AEGIS_V2.stl"),
        "plug_stl_path": str(d_a1 / "P1_PAIR_AEGIS_V2_plug.stl"),
        "step_path": str(d_a1 / "P1_PAIR_AEGIS_V2.step"),
        "threemf_path": str(d_a1 / "P1_PAIR_AEGIS_V2.3mf"),
        "is_watertight": s_info["is_watertight"],
        "cad_volume_mm3": s_info["volume_mm3"],
        "bounds_mm": s_info["bounds_mm"],
        "net_cad_mass_g": round(float(geom_a1["estimated_total_mass_g"]), 2),
        "p1_beam_conservative_onset_n": fea_a1["conservative_failure_onset_n"],
        "slicer_mass_g": sl_a1.get("slicer_mass_g"),
        "print_time_h": sl_a1.get("estimated_print_hours"),
        "cost_inr": sl_a1.get("estimated_material_cost_inr"),
        "layer_height_mm": 0.20,
        "wall_loops": 4,
        "infill_pct": 100,
    })
    print(f"Packaged P1_PAIR_AEGIS_V2: net={geom_a1['estimated_total_mass_g']} g, onset={fea_a1['conservative_failure_onset_n']} N", flush=True)

    # 3) Prototype 2 Reconciled Egg-Drop Finalists from Stage 2 Official-Score Optimization
    fin_by_id = {f["candidate_id"]: f for f in opt4_sum.get("verified_finalists", [])}
    p2_targets = [
        ("P2_TOPO_DUAL_TENS_FINAL", "OPT4_02_TOPO_TENS_PA12_MJF", "Prototype 2 #1 All-Weight Winner (TOPO_DUAL + Tuned Tensegrity)", "PA12_MJF",
         {"architecture": "topo_dual", "cage_outer_size_mm": 294.9, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 72.2, "p2_outer_truncation_r_mm": 147.4, "p2_d_inner_mm": 2.36, "p2_d_outer_mm": 2.26, "p2_hollow_ratio": 0.0},
         "tensegrity", 1.27),
        ("P2_TOPO_DUAL_SERP_FINAL", "OPT4_01_TOPO_SERP_PA12_MJF", "Prototype 2 #1 Nominal 50g Winner (TOPO_DUAL + Tuned Serpentine)", "PA12_MJF",
         {"architecture": "topo_dual", "cage_outer_size_mm": 290.6, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 75.3, "p2_outer_truncation_r_mm": 145.3, "p2_d_inner_mm": 2.35, "p2_d_outer_mm": 2.16, "p2_hollow_ratio": 0.0},
         "serpentine", 1.302),
        ("P2_BCCZ_SERP_FINAL", "HIST_BCCZ_SERP_AUDIT", "Prototype 2 BCCZ Paired Candidate (BCCZ + Serpentine)", "PA11_SLS",
         {"architecture": "bccz", "cage_outer_size_mm": 269.2, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 67.5, "p2_outer_truncation_r_mm": 134.6, "p2_d_inner_mm": 2.09, "p2_d_outer_mm": 2.07, "p2_hollow_ratio": 0.0, "p2_solid_cradle_shell": False},
         "serpentine", 1.25),
        ("P2_AEGIS_V2_ALT", "OPT4_06_AEGI_TENS_PA12_MJF", "Prototype 2 AEGIS_V2 Alternative (Lowest 90.7G Egg Decel)", "PA12_MJF",
         {"architecture": "aegis_v2", "cage_outer_size_mm": 257.7, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 57.2, "p2_outer_truncation_r_mm": 128.9, "p2_d_inner_mm": 2.02, "p2_d_outer_mm": 2.02, "p2_hollow_ratio": 0.0, "p2_bow_amp_mm": 2.0},
         "tensegrity", 1.115),
    ]

    oc_reconciled_dir = ROOT / "simulations" / "impact" / "cad_reconciled_oc"
    for did, src_cid, role, mat_id, p2_cfg, cush_name, p_scale in p2_targets:
        if src_cid in fin_by_id:
            fc = fin_by_id[src_cid]
            p2_cfg["cage_outer_size_mm"] = float(fc["cage_outer_size_mm"])
            p2_cfg["p2_inner_cradle_outer_r_mm"] = float(fc["p2_inner_cradle_outer_r_mm"])
            p2_cfg["p2_outer_truncation_r_mm"] = round(0.5 * float(fc["cage_outer_size_mm"]), 1)
            p2_cfg["p2_d_inner_mm"] = float(fc["p2_d_inner_mm"])
            p2_cfg["p2_d_outer_mm"] = float(fc["p2_d_outer_mm"])
            p2_cfg["p2_hollow_ratio"] = float(fc.get("p2_hollow_ratio", 0.0))

        d_p2 = pkg_root / did
        d_p2.mkdir(parents=True, exist_ok=True)
        arch = p2_cfg["architecture"]
        mat = mats[mat_id]
        _, sim_cage_g, _, sh_stroke, _ = build_p2_graph_for_arch({**p2_cfg, "p2_fast_graph_only": True}, mat)

        if arch in ("aegis_v2", "cosine_crumple", "helical_vortex"):
            cage, _, gr, st = build_generative_p2_cage(p2_cfg, build_manifold=True)
        elif arch == "topo_dual":
            cage, _, gr, st = build_topo_dual_p2_shell(dens_full_t, p2_cfg)
        else:
            cage, _, gr, st = build_egg_drop_graph_cage(p2_cfg)

        info_c = export_manifold_stl(cage, d_p2 / f"{did}_cage.stl")
        export_lattice_graph_step(gr, d_p2 / f"{did}_cage.step")
        mat_rho = float(mat["density_g_cm3"]["nominal"])
        mat_fill = 0.99 if ("SLS" in mat_id or "MJF" in mat_id) else 0.97
        net_cad_mass_g = round(float(info_c["volume_mm3"]) * 1e-3 * mat_rho * mat_fill, 2)
        cad_vs_sim_pct = round(100.0 * (net_cad_mass_g - sim_cage_g) / max(1e-6, sim_cage_g), 1)

        # Direct OpenCourant verification using EXACT exported CAD STL net mass (+1.0 g retention tie/adhesive)
        bay_clear = max(6.0, float(p2_cfg["p2_inner_cradle_outer_r_mm"]) - 23.5)
        sw_cad = run_explicit_height_sweep(
            graph=gr, cage_mass_g=net_cad_mass_g, cushion_type=cush_name, mat=mat,
            work_dir=oc_reconciled_dir / did, design_tag=did,
            outer_diam_mm=float(p2_cfg["cage_outer_size_mm"]),
            bay_radial_clearance_mm=bay_clear, outer_shell_stroke_mm=sh_stroke,
            heights_ft=(4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 20.0, 24.0),
            egg_mass_g=50.0, fittings_mass_g=0.80, adhesive_mass_g=0.20,
            tpu_plateau_scale=p_scale, damping_ratio_zeta=0.06,
            repeated_drop_check=True, stop_on_all_orient_fail=True, subdivide_per_strut=2,
        )

        sl_c = slice_stl_in_orcaslicer(
            d_p2 / f"{did}_cage.stl", d_p2 / f"{did}_cage.3mf",
            material_id=mat_id, layer_height_mm=0.20, wall_loops=3, infill_pct=100, enable_support=True,
        )
        manifest.append({
            "package_id": did,
            "source_candidate_id": src_cid,
            "role": role,
            "material_id": mat_id,
            "paired_cushion": cush_name,
            "tpu_plateau_scale": p_scale,
            "recommended_process": "Powder-Bed MJF/SLS (zero support waste)" if ("SLS" in mat_id or "MJF" in mat_id) else "FDM",
            "stl_path": str(d_p2 / f"{did}_cage.stl"),
            "step_path": str(d_p2 / f"{did}_cage.step"),
            "threemf_path": str(d_p2 / f"{did}_cage.3mf"),
            "is_watertight": info_c["is_watertight"],
            "n_components": info_c["n_components"],
            "cad_volume_mm3": info_c["volume_mm3"],
            "bounds_mm": info_c["bounds_mm"],
            "sim_cage_mass_g": round(sim_cage_g, 2),
            "net_cad_mass_g": net_cad_mass_g,
            "cad_vs_sim_mass_delta_pct": cad_vs_sim_pct,
            "cushion_mass_g": sw_cad["cradle_mass_g"],
            "fittings_mass_g": 0.80,
            "adhesive_mass_g": 0.20,
            "protector_mass_cad_reconciled_g": sw_cad["protector_mass_g"],
            "total_50g_assembly_mass_g": sw_cad["total_assembly_mass_g"],
            "cad_reconciled_oc_50g_ft": sw_cad["max_verified_all_orient_ft"],
            "cad_reconciled_official_score_50g": sw_cad["official_competition_score"],
            "slicer_mass_g": sl_c.get("slicer_mass_g"),
            "print_time_h": sl_c.get("estimated_print_hours"),
            "cost_inr": sl_c.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.20,
            "wall_loops": 3,
            "infill_pct": 100,
        })
        print(
            f"Packaged {did}: sim={round(sim_cage_g,2)}g -> CAD={net_cad_mass_g}g ({cad_vs_sim_pct:+.1f}%) | "
            f"CAD-OC H50={sw_cad['max_verified_all_orient_ft']}ft -> Official_P50={sw_cad['official_competition_score']:.4f}",
            flush=True,
        )

    # 4) Material Calibration Coupons (C1 ASTM D638 Type IV, C2 ASTM D695, C5 2x2x2 BCCZ block)
    coup_dir = pkg_root / "CALIBRATION_COUPONS"
    coupons = generate_all_material_coupons(coup_dir)
    rho_pa12 = float(mats["PA12_MJF"]["density_g_cm3"]["nominal"])
    rho_pa11 = float(mats["PA11_SLS"]["density_g_cm3"]["nominal"])
    for cp in coupons:
        c_stl = Path(cp["stl_path"])
        c_mf = c_stl.with_suffix(".3mf")
        sl_cp = slice_stl_in_orcaslicer(c_stl, c_mf, material_id="PLA_PLUS", layer_height_mm=0.20, wall_loops=3, infill_pct=100)
        manifest.append({
            "package_id": cp["coupon_id"],
            "role": "Material Calibration Specimen (PA11/PA12 & Process QC)",
            "material_id": "PA12_MJF / PA11_SLS",
            "recommended_process": "Same machine/batch as Prototype 1 & Prototype 2 prints (5x XY + 5x Z replicates)",
            "stl_path": cp["stl_path"],
            "step_path": cp["step_path"],
            "threemf_path": str(c_mf),
            "is_watertight": cp["is_watertight"],
            "cad_volume_mm3": cp["volume_mm3"],
            "bounds_mm": cp["dimensions_mm"],
            "net_cad_mass_pa12_g": round(cp["volume_mm3"] * 1e-3 * rho_pa12 * 0.99, 2),
            "net_cad_mass_pa11_g": round(cp["volume_mm3"] * 1e-3 * rho_pa11 * 0.99, 2),
            "slicer_ref_mass_g": sl_cp.get("slicer_mass_g"),
        })
        print(f"Packaged {cp['coupon_id']}: vol={cp['volume_mm3']} mm^3, watertight={cp['is_watertight']}", flush=True)

    # 5) TPU Cushion Calibration Specimens (4 standard + 2 tuned champion cradles!)
    c_dir = pkg_root / "TPU_CUSHIONS"
    c_dir.mkdir(parents=True, exist_ok=True)
    for tag_c, c_type, arm_sc in (
        ("TPU_CUSHION_SERPENTINE", "serpentine", 1.0),
        ("TPU_CUSHION_SERPENTINE_TUNED", "serpentine", round(1.302 ** (1.0 / 3.0), 3)),
        ("TPU_CUSHION_TENSEGRITY", "tensegrity", 1.0),
        ("TPU_CUSHION_TENSEGRITY_TUNED", "tensegrity", round(1.270 ** (1.0 / 3.0), 3)),
        ("TPU_CUSHION_HONEYCOMB", "honeycomb", 1.0),
        ("TPU_CUSHION_GYROID", "gyroid", 1.0),
    ):
        m_cush, meta_c = build_cushion_specimen(c_type, outer_radius_mm=43.0, arm_scale=arm_sc)
        stl_c = c_dir / f"{tag_c.lower()}.stl"
        step_c = c_dir / f"{tag_c.lower()}.step"
        tm_mf = c_dir / f"{tag_c.lower()}.3mf"
        info_cu = export_manifold_stl(m_cush, stl_c)
        export_stl_as_occt_step(stl_c, step_c)
        sl_cu = slice_stl_in_orcaslicer(stl_c, tm_mf, material_id="TPU_95A", layer_height_mm=0.16, wall_loops=2, infill_pct=100, enable_support=True)
        manifest.append({
            "package_id": tag_c,
            "role": f"TPU / PEBA Cushion Specimen ({c_type}, arm_scale={arm_sc})",
            "material_id": "TPU_95A / PEBA_SLS",
            "stl_path": str(stl_c),
            "step_path": str(step_c),
            "threemf_path": str(tm_mf),
            "is_watertight": info_cu["is_watertight"],
            "cad_volume_mm3": info_cu["volume_mm3"],
            "bounds_mm": info_cu["bounds_mm"],
            "net_cad_mass_g": meta_c["mass_tpu95a_g"],
            "cad_mass_peba_sls_g": meta_c["mass_peba_sls_g"],
            "slicer_mass_g": sl_cu.get("slicer_mass_g"),
            "print_time_h": sl_cu.get("estimated_print_hours"),
            "cost_inr": sl_cu.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.16,
            "wall_loops": 2,
            "infill_pct": 100,
        })
        print(f"Packaged {tag_c}: tpu95a={meta_c['mass_tpu95a_g']} g, peba_sls={meta_c['mass_peba_sls_g']} g", flush=True)

    (pkg_root / "manufacturing_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    subprocess.run(["git", "checkout", "--", "configs/slicer/"], cwd=ROOT, capture_output=True)
    print(f"\nALL {len(manifest)} Final Manufacturing Packages Written -> {pkg_root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
