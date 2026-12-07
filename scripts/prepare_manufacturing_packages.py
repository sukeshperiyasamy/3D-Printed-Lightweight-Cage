"""Generate complete competition manufacturing packages (STL + B-Rep STEP + OrcaSlicer 3MF + metadata manifest)."""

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

from cad.cushion_specimens import build_cushion_specimen
from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.generative_architectures import build_generative_p2_cage
from cad.octet_truss import LatticeGraph
from cad.topology_graphs import build_graph_solids
from scripts.task5_orcaslicer_validate import slice_stl_in_orcaslicer
from scripts.task7_rank_candidates import export_parametric_step_cadquery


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
        "n_triangles": int(len(tm.faces)),
        "bounds_mm": [round(float(x), 2) for x in (tm.bounds[1] - tm.bounds[0])],
    }


def export_lattice_graph_step(
    graph: LatticeGraph,
    out_step: Path,
    cage_outer_r_mm: float | None = None,
    egg_clear_r_mm: float | None = None,
) -> Path:
    """Build analytic B-Rep STEP compound of tubular/solid lattice struts via CadQuery."""
    out_step.parent.mkdir(parents=True, exist_ok=True)
    solids: list[cq.Shape] = []
    nodes = graph.nodes
    ir = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)

    # Cap max struts in B-Rep union to avoid >5 min OCCT booleans; assemble cleanly as OCCT compound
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
    """Convert curved/TPMS watertight STL (optionally quadric-decimated) cleanly to OCCT B-Rep STEP for FreeCAD/CAD import."""
    out_step.parent.mkdir(parents=True, exist_ok=True)
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_Sewing
    from OCP.gp import gp_Pnt
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    from OCP.TopoDS import TopoDS_Compound
    from OCP.BRep import BRep_Builder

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
    t4 = json.loads((ROOT / "optimization" / "task4_optimization_summary.json").read_text(encoding="utf-8"))
    t5 = json.loads((ROOT / "outputs" / "slicer" / "task5_manufacturing_summary.json").read_text(encoding="utf-8"))
    p3_sum_p = ROOT / "optimization" / "phase3_mission_rank1_summary.json"
    p3_sum = json.loads(p3_sum_p.read_text(encoding="utf-8")) if p3_sum_p.exists() else {}

    t4_winners = {w["design_id"]: w for w in t4.get("mass_bracket_pareto_winners", [])}
    t5_by_id = {r["design_id"]: r for r in t5} if isinstance(t5, list) else {r["design_id"]: r for r in t5.get("results", [])}
    base_cfg = json.loads((ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))

    manifest: list[dict[str, Any]] = []

    # 1) PARETO-100G-FCC, PARETO-150G-BCCZ & OCT-BASE-001 (Phase 1/2 benchmark specimens)
    for did, mat_id, src_stl, src_plug, src_step in (
        ("PARETO-100G-FCC", "PLA_STD", ROOT / "outputs/stl/task4_optimized/PARETO-100G-FCC.stl", ROOT / "outputs/stl/task4_optimized/PARETO-100G-FCC_plug.stl", ROOT / "outputs/top5_candidates/PARETO-100G-FCC.step"),
        ("PARETO-150G-BCCZ", "PLA_STD", ROOT / "outputs/stl/task4_optimized/PARETO-150G-BCCZ.stl", ROOT / "outputs/stl/task4_optimized/PARETO-150G-BCCZ_plug.stl", ROOT / "outputs/top5_candidates/PARETO-150G-BCCZ.step"),
        ("OCT-BASE-001", "PLA_STD", ROOT / "outputs/stl/baseline_octet_truss.stl", ROOT / "outputs/stl/baseline_octet_truss_plug.stl", None),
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
            if did in t4_winners:
                cfg.update(t4_winners[did]["params"])
            if cfg.get("architecture") == "octet_truss":
                cfg["architecture"] = "octet_uniform"
            cfg["design_id"] = did
            export_parametric_step_cadquery(cfg, step_out)

        sl = slice_stl_in_orcaslicer(stl_out, d_dir / f"{did}.3mf", material_id=mat_id, layer_height_mm=0.20, wall_loops=4, infill_pct=100)
        tm = trimesh.load(str(stl_out), force="mesh")
        manifest.append({
            "package_id": did,
            "role": "Prototype 1 Compression",
            "material_id": mat_id,
            "stl_path": str(stl_out),
            "plug_stl_path": str(plug_out) if plug_out.exists() else None,
            "step_path": str(step_out),
            "threemf_path": str(d_dir / f"{did}.3mf"),
            "is_watertight": bool(tm.is_watertight),
            "slicer_mass_g": sl.get("slicer_mass_g"),
            "print_time_h": sl.get("estimated_print_hours"),
            "estimated_print_time": sl.get("estimated_print_time"),
            "cost_inr": sl.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.20,
            "wall_loops": 4,
            "infill_pct": 100,
        })
        print(f"Packaged {did}: slicer={sl.get('slicer_mass_g')} g, time={sl.get('estimated_print_hours')} h", flush=True)

    # 2) Paired Prototype 1 Competition Leader (AEGIS_V2 ASA_FDM from Phase 3/4)
    p1_aegis_cfg = dict(base_cfg)
    p1_aegis_cfg.update({
        "design_id": "P1-PAIR-AEGIS-V2",
        "architecture": "aegis_v2",
        "material": "ASA_FDM",
        "strut_diameter_mm": 2.25,
        "column_diameter_mm": 2.85,
        "hollow_ratio": 0.36,
        "n_cells": [4, 4, 4],
    })
    d_a1 = pkg_root / "P1_PAIR_AEGIS_V2"
    d_a1.mkdir(parents=True, exist_ok=True)
    b_a1, pl_a1, g_a1 = build_graph_solids(p1_aegis_cfg)
    s_info = export_manifold_stl(b_a1, d_a1 / "P1_PAIR_AEGIS_V2.stl")
    if pl_a1 is not None:
        export_manifold_stl(pl_a1, d_a1 / "P1_PAIR_AEGIS_V2_plug.stl")
    export_lattice_graph_step(g_a1, d_a1 / "P1_PAIR_AEGIS_V2.step")
    sl_a1 = slice_stl_in_orcaslicer(d_a1 / "P1_PAIR_AEGIS_V2.stl", d_a1 / "P1_PAIR_AEGIS_V2.3mf", material_id="ASA_FDM", layer_height_mm=0.20, wall_loops=4, infill_pct=100)
    manifest.append({
        "package_id": "P1_PAIR_AEGIS_V2",
        "role": "Prototype 1 Compression (Paired Architecture Winner)",
        "material_id": "ASA_FDM",
        "stl_path": str(d_a1 / "P1_PAIR_AEGIS_V2.stl"),
        "plug_stl_path": str(d_a1 / "P1_PAIR_AEGIS_V2_plug.stl"),
        "step_path": str(d_a1 / "P1_PAIR_AEGIS_V2.step"),
        "threemf_path": str(d_a1 / "P1_PAIR_AEGIS_V2.3mf"),
        "is_watertight": s_info["is_watertight"],
        "slicer_mass_g": sl_a1.get("slicer_mass_g"),
        "print_time_h": sl_a1.get("estimated_print_hours"),
        "estimated_print_time": sl_a1.get("estimated_print_time"),
        "cost_inr": sl_a1.get("estimated_material_cost_inr"),
        "layer_height_mm": 0.20,
        "wall_loops": 4,
        "infill_pct": 100,
    })
    print(f"Packaged P1_PAIR_AEGIS_V2: slicer={sl_a1.get('slicer_mass_g')} g", flush=True)

    # 2b) Paired Prototype 1 Topology-Optimized Dual Leader (P1_TOPO_DUAL_PA11 matching TOPO_DUAL P2)
    from cad.topo_opt import build_topo_dual_solids
    tcache = ROOT / "optimization" / "_topo_dual_cache.json"
    if tcache.exists():
        dens_full_t = np.asarray(json.loads(tcache.read_text(encoding="utf-8"))["density_full"], dtype=np.float64)
        d_td = pkg_root / "P1_TOPO_DUAL_PA11"
        d_td.mkdir(parents=True, exist_ok=True)
        b_td, pl_td, _, td_stats = build_topo_dual_solids(base_cfg, vol_frac_target=0.095, out_grid_n=71, rho_full=dens_full_t)
        info_td = export_manifold_stl(b_td, d_td / "P1_TOPO_DUAL_PA11.stl")
        if pl_td is not None:
            export_manifold_stl(pl_td, d_td / "P1_TOPO_DUAL_PA11_plug.stl")
        export_stl_as_occt_step(d_td / "P1_TOPO_DUAL_PA11.stl", d_td / "P1_TOPO_DUAL_PA11.step", max_faces=3500)
        sl_td = slice_stl_in_orcaslicer(d_td / "P1_TOPO_DUAL_PA11.stl", d_td / "P1_TOPO_DUAL_PA11.3mf", material_id="PA11_SLS", layer_height_mm=0.20, wall_loops=3, infill_pct=100)
        manifest.append({
            "package_id": "P1_TOPO_DUAL_PA11",
            "role": "Prototype 1 Compression (Paired TOPO_DUAL Leader)",
            "material_id": "PA11_SLS",
            "stl_path": str(d_td / "P1_TOPO_DUAL_PA11.stl"),
            "plug_stl_path": str(d_td / "P1_TOPO_DUAL_PA11_plug.stl"),
            "step_path": str(d_td / "P1_TOPO_DUAL_PA11.step"),
            "threemf_path": str(d_td / "P1_TOPO_DUAL_PA11.3mf"),
            "is_watertight": info_td["is_watertight"],
            "slicer_mass_g": sl_td.get("slicer_mass_g"),
            "print_time_h": sl_td.get("estimated_print_hours"),
            "estimated_print_time": sl_td.get("estimated_print_time"),
            "cost_inr": sl_td.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.20,
            "wall_loops": 3,
            "infill_pct": 100,
        })
        print(f"Packaged P1_TOPO_DUAL_PA11: slicer={sl_td.get('slicer_mass_g')} g", flush=True)

    # 3) Corresponding Prototype 2 Egg-Drop Cages: P2_FCC, P2_BCCZ, P2_RANK1_EFFICIENCY, P2_RANK1_HEIGHT
    champs = p3_sum.get("explicit_champions", []) if p3_sum else []
    best_eff = champs[0] if champs else {}
    best_ht = max(champs, key=lambda x: (x.get("oc_verified_all_orient_ft", 0.0), x.get("eff_ft_per_g_with_egg", 0.0))) if champs else best_eff
    p2_targets = [
        ("P2_FCC", "PLA_STD", {"architecture": "fcc", "cage_outer_size_mm": 208.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 104.0, "p2_d_inner_mm": 2.15, "p2_d_outer_mm": 1.78}, "serpentine"),
        ("P2_BCCZ", "PLA_STD", {"architecture": "bccz", "cage_outer_size_mm": 214.0, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 54.0, "p2_outer_truncation_r_mm": 107.0, "p2_d_inner_mm": 2.05, "p2_d_outer_mm": 1.50}, "serpentine"),
        (
            "P2_RANK1_EFFICIENCY",
            str(best_eff.get("material", "PA11_SLS")),
            {
                "architecture": str(best_eff.get("architecture", "topo_dual")),
                "cage_outer_size_mm": float(best_eff.get("outer_diam_mm", 236.0)),
                "p2_n_cells": 4,
                "p2_inner_cradle_outer_r_mm": float(best_eff.get("bay_radius_mm", 60.0)),
                "p2_outer_truncation_r_mm": round(0.5 * float(best_eff.get("outer_diam_mm", 236.0)), 1),
                "p2_d_inner_mm": float(best_eff.get("d_inner_mm", 1.85)),
                "p2_d_outer_mm": float(best_eff.get("d_outer_mm", 1.45)),
                "p2_hollow_ratio": float(best_eff.get("hollow_ratio", 0.0)),
                "p2_bow_amp_mm": 2.4,
            },
            str(best_eff.get("cushion_type", "tensegrity")),
        ),
        (
            "P2_RANK1_HEIGHT",
            str(best_ht.get("material", "PA11_SLS")),
            {
                "architecture": str(best_ht.get("architecture", "bccz")),
                "cage_outer_size_mm": float(best_ht.get("outer_diam_mm", 269.2)),
                "p2_n_cells": 4,
                "p2_inner_cradle_outer_r_mm": float(best_ht.get("bay_radius_mm", 67.5)),
                "p2_outer_truncation_r_mm": round(0.5 * float(best_ht.get("outer_diam_mm", 269.2)), 1),
                "p2_d_inner_mm": float(best_ht.get("d_inner_mm", 2.09)),
                "p2_d_outer_mm": float(best_ht.get("d_outer_mm", 2.07)),
                "p2_hollow_ratio": float(best_ht.get("hollow_ratio", 0.0)),
                "p2_bow_amp_mm": 2.4,
            },
            str(best_ht.get("cushion_type", "serpentine")),
        ),
    ]

    for did, mat_id, p2_cfg, cush_name in p2_targets:
        d_p2 = pkg_root / did
        d_p2.mkdir(parents=True, exist_ok=True)
        arch = p2_cfg["architecture"]
        if arch in ("aegis_v2", "cosine_crumple", "helical_vortex"):
            cage, _, gr, st = build_generative_p2_cage(p2_cfg, build_manifold=True)
        elif arch == "topo_dual":
            from cad.topo_opt import build_topo_dual_p2_shell
            tcache = ROOT / "optimization" / "_topo_dual_cache.json"
            if tcache.exists():
                dens_full = np.asarray(json.loads(tcache.read_text(encoding="utf-8"))["density_full"], dtype=np.float64)
            else:
                from cad.topo_opt import run_dual_stage_overhang_simp
                rho_q, _ = run_dual_stage_overhang_simp(base_cfg, vol_frac_target=0.14, nx=12, ny=12, nz=24, n_iters=12)
                rx = np.concatenate([rho_q, rho_q[::-1, :, :]], axis=0)
                dens_full = np.concatenate([rx, rx[:, ::-1, :]], axis=1)
            cage, _, gr, st = build_topo_dual_p2_shell(dens_full, p2_cfg)
        else:
            cage, _, gr, st = build_egg_drop_graph_cage(p2_cfg)

        info_c = export_manifold_stl(cage, d_p2 / f"{did}_cage.stl")
        export_lattice_graph_step(gr, d_p2 / f"{did}_cage.step")
        mat_rho = float(mats[mat_id]["density_g_cm3"]["nominal"])
        mat_fill = 0.99 if ("SLS" in mat_id or "MJF" in mat_id) else 0.97
        net_cad_mass_g = round(float(info_c["volume_mm3"]) * 1e-3 * mat_rho * mat_fill, 2)
        sl_c = slice_stl_in_orcaslicer(
            d_p2 / f"{did}_cage.stl", d_p2 / f"{did}_cage.3mf",
            material_id=mat_id, layer_height_mm=0.20, wall_loops=3, infill_pct=100, enable_support=True,
        )
        manifest.append({
            "package_id": did,
            "role": f"Prototype 2 Egg-Drop Exoskeleton ({arch}, paired cushion={cush_name})",
            "material_id": mat_id,
            "recommended_process": "Powder-Bed SLS (zero support waste)" if "SLS" in mat_id else "FDM w/ breakaway/tree supports (or 2-half split)",
            "stl_path": str(d_p2 / f"{did}_cage.stl"),
            "step_path": str(d_p2 / f"{did}_cage.step"),
            "threemf_path": str(d_p2 / f"{did}_cage.3mf"),
            "is_watertight": info_c["is_watertight"],
            "net_cad_mass_g": net_cad_mass_g,
            "slicer_mass_g": sl_c.get("slicer_mass_g"),
            "print_time_h": sl_c.get("estimated_print_hours"),
            "estimated_print_time": sl_c.get("estimated_print_time"),
            "cost_inr": sl_c.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.20,
            "wall_loops": 3,
            "infill_pct": 100,
        })
        print(f"Packaged {did}: net={net_cad_mass_g} g, slicer(w/sup)={sl_c.get('slicer_mass_g')} g ({mat_id})", flush=True)

    # 4) Alternative TPU Cushioning Specimens (Serpentine, Gyroid, Honeycomb, Tensegrity)
    c_dir = pkg_root / "TPU_CUSHIONS"
    c_dir.mkdir(parents=True, exist_ok=True)
    for c_type in ("serpentine", "gyroid", "honeycomb", "tensegrity"):
        m_cush, meta_c = build_cushion_specimen(c_type, outer_radius_mm=43.0)
        stl_c = c_dir / f"tpu_cushion_{c_type}.stl"
        step_c = c_dir / f"tpu_cushion_{c_type}.step"
        tm_mf = c_dir / f"tpu_cushion_{c_type}.3mf"
        info_cu = export_manifold_stl(m_cush, stl_c)
        export_stl_as_occt_step(stl_c, step_c)
        sl_cu = slice_stl_in_orcaslicer(stl_c, tm_mf, material_id="TPU_95A", layer_height_mm=0.16, wall_loops=2, infill_pct=100, enable_support=True)
        manifest.append({
            "package_id": f"TPU_CUSHION_{c_type.upper()}",
            "role": f"Alternative TPU Cushion ({c_type})",
            "material_id": "TPU_95A",
            "stl_path": str(stl_c),
            "step_path": str(step_c),
            "threemf_path": str(tm_mf),
            "is_watertight": info_cu["is_watertight"],
            "net_cad_mass_g": meta_c["mass_tpu95a_g"],
            "cad_mass_peba_sls_g": meta_c["mass_peba_sls_g"],
            "slicer_mass_g": sl_cu.get("slicer_mass_g"),
            "print_time_h": sl_cu.get("estimated_print_hours"),
            "estimated_print_time": sl_cu.get("estimated_print_time"),
            "cost_inr": sl_cu.get("estimated_material_cost_inr"),
            "layer_height_mm": 0.16,
            "wall_loops": 2,
            "infill_pct": 100,
        })
        print(f"Packaged TPU_{c_type}: net_cad={meta_c['mass_tpu95a_g']} g, slicer(w/sup)={sl_cu.get('slicer_mass_g')} g", flush=True)

    (pkg_root / "manufacturing_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    subprocess.run(["git", "checkout", "--", "configs/slicer/"], cwd=ROOT, capture_output=True)
    print(f"\nALL {len(manifest)} Manufacturing Packages Written -> {pkg_root}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
