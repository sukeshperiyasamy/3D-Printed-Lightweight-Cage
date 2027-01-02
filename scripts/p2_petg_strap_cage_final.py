"""Draw the chosen PETG strap cage, then re-run its drops on the drawn (CAD) mass, including off-nominal cases.

Writes STLs to docs/petg_cage/ with --export and results to optimization/p2_petg_strap_final.jsonl.
Data class: CAD mass; explicit beam FEA, uncalibrated.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cad import petg_strap_cage as cad  # noqa: E402
from scripts.p2_petg_strap_cage_search import MATS, WORK, design  # noqa: E402
from simulations.impact import strap_cage as sc  # noqa: E402

DESIGN = {"size": 178.0, "d": [5.2, 3.8, 5.0, 5.0], "area": 1.4}
MAX_STRETCH = 6.9  # %, highest published elongation found for printed PETG (doi:10.46519/ij3dptdi.1779348)
# The first design (209 mm, 2.2-3.0 mm struts) only passed because its 15 mm beam elements averaged out bending at the joints.
TIES_G = 4.5  # 16 trimmed 3.6 mm cable ties (two per pad) and filament pins, allowance
EXTRA = tuple((f"rnd{i}", tuple(np.round(np.random.default_rng(7 + i).uniform(0, 90, 3), 1))) for i in range(6))
CASES = {"egg50": {}, "egg40": {"egg_g": 40.0}, "egg60": {"egg_g": 60.0}, "tpu_soft": {"tpu_scale": 0.75}, "tpu_stiff": {"tpu_scale": 1.25}, "petg_soft": {"gE": 0.85}}


def parts(x: dict) -> dict:
    N, E, diam, st = design(x)
    r = np.linalg.norm(N[st], axis=1)
    short, long_ = float(r.min()), float(r.max())
    return {"cage_half": (cad.cage_half(N, E, diam), 2, 1.27), "egg_net": (cad.egg_net(N[st]), 1, 1.21), "keeper": (cad.keeper(20.0), 1, 1.21),
            "strap_short": (cad.strap(short - sc.POCKET_R, x["area"]), int((r < (short + long_) / 2).sum()), 1.21),
            "strap_long": (cad.strap(long_ - sc.POCKET_R, x["area"]), int((r > (short + long_) / 2).sum()), 1.21)}


def cad_mass(p: dict) -> tuple[float, float]:
    g = {k: m.volume() * n * rho * 0.97e-3 for k, (m, n, rho) in p.items()}
    return g["cage_half"] + TIES_G, sum(v for k, v in g.items() if k != "cage_half")


def check(x: dict, heights, cases, orients, tag="f", keep=(), per_d=2.0, mat="PETG", limit=MAX_STRETCH) -> list[dict]:
    """per_d: beam elements per strut diameter of length."""
    N, E, diam, st = design(x)
    cage, cush = cad_mass(parts(x))
    L = np.linalg.norm(N[E[:, 0]] - N[E[:, 1]], axis=1)
    sub = int(np.ceil(per_d * np.median(L / diam)))

    def one(j):
        c, h, (o, rot) = j
        r = sc.drop(N, E, diam, st, x["area"], cage, cush, h, rot, MATS[mat], WORK / f"{tag}_{c}_{h}_{o}", sub=sub, t_end=0.035, keep=(c, h, o) in keep, **CASES[c])
        r["ok"] = bool(r.get("ok") and r["strut_strain_pct"] <= limit)
        return {"case": c, "h": h, "o": o, "mat": mat, "per_d": per_d, **r}

    with ThreadPoolExecutor(9) as ex:
        return list(ex.map(one, [(c, h, o) for c in cases for h in heights for o in orients]))


def summary(rows) -> None:
    for c, h in sorted({(r["case"], r["h"]) for r in rows}, key=str):
        q = [r for r in rows if (r["case"], r["h"]) == (c, h)]
        g = [r for r in q if "G" in r]
        bad = [(r["o"], r.get("gap_mm"), r.get("floor_mm"), r.get("egg_ok_pct"), r.get("strut_strain_pct")) for r in q if not r.get("ok")]
        f = lambda k, m: m(r[k] for r in g)  # noqa: E731
        print(f"{c:10s} {h:2d} ft {'PASS' if not bad else 'FAIL'} {len(q) - len(bad)}/{len(q)}  G<={f('G', max)} egg>={f('egg_ok_pct', min)}% gap>={f('gap_mm', min)} floor>={f('floor_mm', min)} "
              f"strut<={f('strut_strain_pct', max)}% over_weak<={f('over_weak', max)} strap<={f('strap_strain', max)} pull<={f('joint_pull_N', max)}N", bad[:4], flush=True)


if __name__ == "__main__":
    if "--export" in sys.argv:
        out = ROOT / "docs/petg_cage"
        out.mkdir(parents=True, exist_ok=True)
        for k, (m, n, rho) in parts(DESIGN).items():
            q = m.to_mesh()
            t = trimesh.Trimesh(q.vert_properties[:, :3], q.tri_verts)
            t.apply_translation([-t.bounds.mean(0)[0], -t.bounds.mean(0)[1], -t.bounds[0, 2]])
            f = out / f"{k}_x{n}.stl"
            t.export(f)
            b = trimesh.load(f)
            print(f.name, b.extents.round(1), "watertight", b.is_watertight, "bodies", len(m.decompose()), "g each", round(m.volume() * rho * 0.97e-3, 2))
    print("CAD mass: cage+ties %.1f g, cushion %.1f g" % cad_mass(parts(DESIGN)))
    ALL = sc.ORIENTATIONS + EXTRA
    rows = check(DESIGN, (4,), ("egg50",), ALL, per_d=3, keep={("egg50", 4, "corner")}) + check(DESIGN, (6,), ("egg50",), ALL, per_d=2, keep={("egg50", 6, "corner")})
    rows += check(DESIGN, (4,), [c for c in CASES if c != "egg50"], sc.ORIENTATIONS)
    summary(rows)
    other = check(DESIGN, (4,), ("egg50",), ALL, tag="pla", mat="PLA_STD", limit=4.0) + check(DESIGN, (4,), ("egg50",), sc.ORIENTATIONS, tag="m1", per_d=1)
    print("PLA, then 1 element per diameter:")
    summary(other[:12])
    summary(other[12:])
    (ROOT / "optimization/p2_petg_strap_final.jsonl").write_text("\n".join(json.dumps(r) for r in rows + other) + "\n", encoding="utf-8")
