"""Export CAD (STL) and compact design data for the Stage 1 pair: P1-TD-012 cube and P2-LT-02 egg cage.

CAD data only. Masses use nominal density x 0.99 print fill. Output: docs/design_data/
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cad.cushion_specimens import build_cushion_specimen  # noqa: E402
from cad.topo_opt import build_topo_dual_p2_shell, build_topo_dual_solids  # noqa: E402
from scripts.p2_verify_light_candidates import CANDIDATES  # noqa: E402

OUT = ROOT / "docs" / "design_data"


def to_trimesh(m) -> trimesh.Trimesh:
    q = m.to_mesh()
    return trimesh.Trimesh(np.asarray(q.vert_properties)[:, :3], np.asarray(q.tri_verts), process=False)


def part(name: str, m, rho: float) -> dict:
    t = to_trimesh(m)
    t.export(OUT / f"{name}.stl")
    back = trimesh.load(OUT / f"{name}.stl")
    return {"file": f"{name}.stl", "size_mm": [round(float(v), 2) for v in back.extents], "volume_mm3": round(float(m.volume()), 1),
            "mass_g": round(float(m.volume()) * rho * 0.99e-3, 2), "watertight": bool(back.is_watertight), "bodies": len(m.decompose())}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    mats = json.loads((ROOT / "materials/materials_db.json").read_text(encoding="utf-8"))["materials"]
    rho = {k: float(v["density_g_cm3"]["nominal"]) for k, v in mats.items()}
    dens = np.asarray(json.loads((ROOT / "optimization/_topo_dual_cache.json").read_text(encoding="utf-8"))["density_full"], float)
    base = json.loads((ROOT / "configs/baseline_octet.json").read_text(encoding="utf-8"))

    cfg = {**base, "design_id": "P1-TD-012", "architecture": "topo_dual", "material_id": "PA12_MJF", "print_fill_factor": 0.99}
    body, plug, _, _ = build_topo_dual_solids(cfg, vol_frac_target=0.17, out_grid_n=71, rho_full=dens, min_layer_fill_ratio=1.25)
    data = {"P1-TD-012": {"body": part("P1-TD-012_body", body, rho["PA12_MJF"]), "lid": part("P1-TD-012_lid", plug, rho["PA12_MJF"])}}

    c = next(c for c in CANDIDATES if c[0] == "P2-LT-02")
    cage, _, g, _ = build_topo_dual_p2_shell(dens, {**base, **c[5]})
    od = c[5]["cage_outer_size_mm"]
    r = np.linalg.norm(np.asarray(g.nodes) - od / 2, axis=1)
    rows, kinds = [], {}
    for i, ((u, v), rad) in enumerate(zip(g.edges, g.radii)):
        outer = [r[u] > 100, r[v] > 100]
        kind = "outer shell" if all(outer) else "brace" if any(outer) else "inner ring"
        L, d = float(np.linalg.norm(np.asarray(g.nodes[u]) - np.asarray(g.nodes[v]))), 2 * float(rad)
        rows.append([i, kind, int(u), int(v), round(d, 3), round(L, 2)])
        kinds.setdefault(kind, []).append((d, L))
    with (OUT / "P2-LT-02_struts.csv").open("w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerows([["strut", "group", "node_a", "node_b", "diameter_mm", "length_mm"], *rows])
    with (OUT / "P2-LT-02_nodes.csv").open("w", newline="", encoding="utf-8") as f:
        csv.writer(f).writerows([["node", "x_mm", "y_mm", "z_mm", "radius_from_centre_mm"],
                                 *[[i, *np.round(np.asarray(p) - od / 2, 3), round(float(r[i]), 2)] for i, p in enumerate(g.nodes)]])
    cush, _ = build_cushion_specimen("tensegrity", outer_radius_mm=43.0, arm_scale=round(c[4] ** (1 / 3), 3))
    tc = to_trimesh(cush)
    pts = tc.vertices - (tc.bounds.mean(axis=0))
    A = np.array([np.asarray(g.nodes[u]) - od / 2 for u, _ in g.edges])
    B = np.array([np.asarray(g.nodes[v]) - od / 2 for _, v in g.edges])
    AB = B - A
    t = np.clip(((pts[:, None] - A) * AB).sum(-1) / (AB**2).sum(-1), 0, 1)
    gap = np.linalg.norm(pts[:, None] - A - t[..., None] * AB, axis=-1) - np.asarray(g.radii)
    data["P2-LT-02"] = {
        "cage": part("P2-LT-02_cage", cage, rho["PA11_SLS"]),
        "cushion": part("P2-LT-02_cushion_UNATTACHED", cush, rho["PEBA_SLS"]),
        "strut_groups": {k: {"count": len(v), "diameter_mm": [round(min(x[0] for x in v), 2), round(max(x[0] for x in v), 2)],
                             "length_mm": [round(min(x[1] for x in v), 1), round(max(x[1] for x in v), 1)]} for k, v in kinds.items()},
        "nodes": len(g.nodes), "cushion_max_radius_mm": round(float(np.linalg.norm(pts, axis=1).max()), 1),
        "min_gap_cushion_to_cage_mm": round(float(gap.min()), 1),
    }
    (OUT / "design_data.json").write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps(data, indent=1))


if __name__ == "__main__":
    main()
