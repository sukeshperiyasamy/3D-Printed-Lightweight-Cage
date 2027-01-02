"""Evolutionary size search for the PETG strap cage (50 g egg, six landing directions).

Layout: the cube's lattice (body-centred diagonals plus straight columns), 4 cells across, hollow centre: 120 struts, 50 nodes.
Variables: overall size, one strut diameter per symmetry group, strap section. Straps go to all 20 inner-ring and corner nodes.
Earlier rounds used only diagonal/column diameters and tried other strap layouts; 20 straps won. Their best sizes seed this one.
Pass rule in the search: all checks in strap_cage.drop plus strut strain < 12% (typical PETG breaks at 15%) and 2 mm egg clearance.
Mass is estimated here; the chosen design is re-run on CAD mass by scripts/p2_petg_strap_cage_final.py.
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cad.egg_drop_cage import build_egg_drop_graph_cage  # noqa: E402
from simulations.impact import strap_cage as sc  # noqa: E402

OUT = ROOT / "optimization/p2_petg_strap_search.jsonl"
WORK = ROOT / "simulations/impact/p2_petg_strap"
MATS = json.loads((ROOT / "materials/materials_db.json").read_text(encoding="utf-8"))["materials"]
HEIGHTS = (6, 8, 10, 12, 14, 16)
D_MIN, D_MAX = 1.6, 4.0


def layout(size: float):
    k = size / 240.0
    g = build_egg_drop_graph_cage({"architecture": "bccz", "cage_outer_size_mm": size, "p2_n_cells": 4, "p2_hollow_ratio": 0.0, "p2_inner_cradle_outer_r_mm": 75 * k,
                                   "p2_outer_truncation_r_mm": 120.0 * k, "p2_d_inner_mm": 2.0, "p2_d_outer_mm": 2.0})[2]
    return g.nodes - 0.5 * (g.nodes.max(0) + g.nodes.min(0)), np.asarray(g.edges)


def groups(N, E, size: float):
    """Symmetry group of each strut, so the cage stays identical in all six face directions."""
    sig = [tuple(sorted(tuple(int(v) for v in np.sort(np.abs(np.round(N[i] / size * 8)))) for i in e)) + (bool((np.abs(N[e[0]] - N[e[1]]) < 1e-3).sum() == 2),) for e in E]
    names = sorted(set(sig))
    return np.array([names.index(g) for g in sig]), names


def design(x: dict):
    N, E = layout(x["size"])
    g, _ = groups(N, E, x["size"])
    r = np.linalg.norm(N, axis=1) / x["size"]
    return N, E, np.array(x["d"])[g], [int(i) for i in np.where((r < 0.37) | (np.abs(r - 0.433) < 0.005))[0]]


def masses(x: dict, rho: float = 1.27):
    N, E, diam, st = design(x)
    L = np.linalg.norm(N[E[:, 0]] - N[E[:, 1]], axis=1)
    return float((L * diam**2).sum() * np.pi / 4 * rho * 0.97e-3) + 1.5, 5.0 + float((np.linalg.norm(N[st], axis=1) - sc.POCKET_R).sum()) * x["area"] * 1.21e-3


def evaluate(x: dict, tag: str) -> dict:
    N, E, diam, st = design(x)
    cage, cush = masses(x)
    total = cage + cush + 50
    best, why, worst, part = 0, None, None, 0.0
    for h in HEIGHTS:
        rows = {}
        for o, rot in sc.ORIENTATIONS:
            r = rows[o] = sc.drop(N, E, diam, st, x["area"], cage, cush, h, rot, MATS["PETG"], WORK / f"{tag}_{h}_{o}", sub=3)
            if not r.get("ok") or r["strut_strain_pct"] >= 12 or r["gap_mm"] < 2:
                why = {"h": h, "o": o, **r}
                break
        if why:
            part = (len(rows) - 1) / 6
            break
        best = h
        worst = {k: (min if k in ("gap_mm", "floor_mm", "egg_ok_pct") else max)(r[k] for r in rows.values()) for k in ("G", "egg_ok_pct", "gap_mm", "floor_mm", "strap_strain", "strut_strain_pct", "over_weak")}
    base = best or 4
    return {"x": x, "cage_g": round(cage, 1), "cushion_g": round(cush, 1), "total_g": round(total, 1), "h_ok_ft": best, "score": round(best / total, 4),
            "fit": round((base + 1.0 * part) / total, 5), "at_best": worst, "fail": why}


def main(seconds: float) -> None:
    rng = np.random.default_rng(int(time.time()))
    pop = [json.loads(s) for s in OUT.read_text().splitlines()] if OUT.exists() else []
    N, E = layout(216.0)
    names = groups(N, E, 216.0)[1]
    base = [dict(size=s, d=[c if n[-1] else d for n in names], area=a) for s, d, c, a in ((214, 2.9, 2.0, 2.0), (216, 2.7, 2.0, 2.4), (218, 2.8, 2.1, 1.6), (211, 3.0, 2.0, 1.2), (225, 2.9, 2.0, 2.0))]

    def new():
        if len(pop) < 40:
            a = base[int(rng.integers(len(base)))]
            b, sd = a, 0.35
        else:
            top = sorted(pop, key=lambda r: -r["fit"])[:10]
            a, b = (top[k]["x"] for k in rng.integers(0, len(top), 2))
            sd = 0.2
        pick = rng.random(len(names)) < 0.6
        d = np.where(pick, a["d"], b["d"]) + rng.normal(0, sd, len(names)) * (rng.random(len(names)) < 0.5)
        return dict(size=round(float(np.clip(a["size"] + rng.normal(0, 4), 190, 244)), 1), d=[round(float(v), 1) for v in np.clip(d, D_MIN, D_MAX)],
                    area=round(float(np.clip(a["area"] * np.exp(rng.normal(0, 0.15)), 1.0, 7.0)), 2))

    t0, n, live = time.time(), len(pop), {}
    with ThreadPoolExecutor(9) as ex:
        while live or time.time() - t0 < seconds:
            while len(live) < 9 and time.time() - t0 < seconds:
                n += 1
                live[ex.submit(evaluate, new(), f"t{n}")] = n
            done, _ = wait(live, return_when=FIRST_COMPLETED)
            for f in done:
                live.pop(f)
                rec = f.result()
                pop.append(rec)
                with OUT.open("a", encoding="utf-8") as fh:
                    fh.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 540.0)
