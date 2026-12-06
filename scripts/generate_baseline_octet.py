"""Generate baseline parametric octet-truss compression cube (OCT-BASE-001)."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.octet_truss import build_octet_graph, build_octet_solids
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh


def main() -> int:
    t0 = time.perf_counter()
    cfg_path = PROJECT_ROOT / "configs" / "baseline_octet.json"
    mat_path = PROJECT_ROOT / "materials" / "materials_db.json"

    cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
    mat_db = json.loads(mat_path.read_text(encoding="utf-8"))["materials"]
    mat_info = mat_db[cfg["material_id"]]
    density = float(mat_info["density_g_cm3"]["nominal"])

    print(f"Generating {cfg['design_id']} ({cfg['architecture']}) using {cfg['material_id']}...")
    graph = build_octet_graph(cfg)
    print(f"  Graph: {len(graph.nodes)} nodes, {len(graph.edges)} struts")

    body, plug, graph = build_octet_solids(cfg, graph=graph)
    summary = evaluate_geometry_and_rules(body, cfg, density, plug_solid=plug)
    summary["graph_stats"] = {
        "n_nodes": int(len(graph.nodes)),
        "n_struts": int(len(graph.edges)),
        "total_strut_length_mm": round(
            float(np.sum(np.linalg.norm(graph.nodes[graph.edges[:, 1]] - graph.nodes[graph.edges[:, 0]], axis=1))),
            2,
        ),
        "strut_diameter_mm": float(cfg["strut_diameter_mm"]),
    }

    stl_dir = PROJECT_ROOT / "outputs" / "stl"
    geom_dir = PROJECT_ROOT / "geometry"
    stl_dir.mkdir(parents=True, exist_ok=True)
    geom_dir.mkdir(parents=True, exist_ok=True)

    body_stl = stl_dir / "baseline_octet_truss.stl"
    tm_body = manifold_to_trimesh(body)
    tm_body.export(body_stl)
    summary["stl_body_path"] = str(body_stl.relative_to(PROJECT_ROOT))

    if plug is not None and not plug.is_empty():
        plug_stl = stl_dir / "baseline_octet_truss_plug.stl"
        tm_plug = manifold_to_trimesh(plug)
        tm_plug.export(plug_stl)
        summary["stl_plug_path"] = str(plug_stl.relative_to(PROJECT_ROOT))

    graph_npz = geom_dir / f"{cfg['design_id']}_graph.npz"
    np.savez(
        graph_npz,
        nodes=graph.nodes,
        edges=graph.edges,
        radii=graph.radii,
        node_tags=np.array(graph.node_tags),
    )

    summary["generation_time_s"] = round(time.perf_counter() - t0, 2)
    summary_json = geom_dir / f"{cfg['design_id']}_summary.json"
    summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(json.dumps(summary, indent=2))
    if not summary["all_checks_passed"]:
        print("WARNING: One or more geometry/rule checks failed!")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
