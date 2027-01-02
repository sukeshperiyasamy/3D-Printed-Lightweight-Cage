"""Size search for a PETG strap cage whose struts stay under 6.9% stretch, using beam elements about one strut diameter long.

Why: the first search used 15 mm elements. Strut stretch rises steeply as elements shrink (plastic hinges localise near joints),
so its strut-breakage passes were not reliable. One diameter is about the length of a real hinge in a round bar.
Variables: size, one diameter per symmetry group, strap section. One population per drop height. 50 g egg, six directions.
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
from scripts.p2_petg_strap_cage_search import MATS, WORK, design, masses  # noqa: E402
from simulations.impact import strap_cage as sc  # noqa: E402

OUT = ROOT / "optimization/p2_petg_strap_safe_search.jsonl"
LIMIT, TARGET = 6.9, 6.2  # %, published maximum stretch and the search target
ORDER = ("corner", "obl_37_73", "face", "obl_22_17", "obl_68_31", "edge")


def subdivisions(N, E, d, per_d: float = 1.0) -> int:
    L = np.linalg.norm(N[E[:, 0]] - N[E[:, 1]], axis=1)
    return int(np.clip(np.ceil(per_d * np.median(L / d)), 4, 40))


def evaluate(x: dict, h: int, tag: str) -> dict:
    N, E, d, st = design(x)
    cage, cush = masses(x)
    total, sub, rows, rot = cage + cush + 50, subdivisions(N, E, d), {}, dict(sc.ORIENTATIONS)
    for o in ORDER:
        r = rows[o] = sc.drop(N, E, d, st, x["area"], cage, cush, h, rot[o], MATS["PETG"], WORK / f"{tag}_{o}", sub=sub, t_end=0.035, frames=1.2e-3)
        if "error" in r or r["strut_strain_pct"] > 1.8 * TARGET:
            break
    g = [r for r in rows.values() if "error" not in r]
    if not g:
        return {"x": x, "h": h, "fit": 0.0, "pass": False}
    w = {k: float((min if k in ("gap_mm", "floor_mm", "egg_ok_pct") else max)(r[k] for r in g)) for k in ("G", "egg_ok_pct", "gap_mm", "floor_mm", "strap_strain", "strut_strain_pct")}
    egg = w["egg_ok_pct"] >= 85 and w["gap_mm"] >= 2 and w["floor_mm"] > 0 and w["strap_strain"] < 2.3
    ok = len(g) == 6 and egg and w["strut_strain_pct"] <= TARGET
    fit = h / total * min(1.0, TARGET / w["strut_strain_pct"]) ** 1.5 * (1 if egg else 0.6) * (1 if len(g) == 6 else 0.8)
    return {"x": x, "h": h, "total_g": round(total, 1), "sub": sub, "pass": bool(ok), "score": round(h / total, 4) if ok else 0, "fit": round(fit, 5), "n": len(g), "worst": w}


def main(seconds: float) -> None:
    rng = np.random.default_rng(int(time.time()))
    pop = [json.loads(s) for s in OUT.read_text().splitlines()] if OUT.exists() else []

    def new(h):
        mine = [r for r in pop if r["h"] == h]
        if len(mine) < 14:
            k = 1 + 0.12 * (h - 4) / 2
            return dict(size=round(float(rng.uniform(145, 190)), 1), d=[round(float(v), 1) for v in np.clip(rng.uniform(3.4, 5.0) * k + rng.normal(0, 0.5, 4), 2, 8)],
                        area=round(float(rng.uniform(1.0, 3.0)), 2))
        top = sorted(mine, key=lambda r: -r["fit"])[:7]
        a, b = (top[k]["x"] for k in rng.integers(0, len(top), 2))
        d = np.where(rng.random(4) < 0.6, a["d"], b["d"]) + rng.normal(0, 0.3, 4) * (rng.random(4) < 0.6)
        return dict(size=round(float(np.clip(a["size"] + rng.normal(0, 5), 135, 240)), 1), d=[round(float(v), 1) for v in np.clip(d, 1.8, 8)],
                    area=round(float(np.clip(a["area"] * np.exp(rng.normal(0, 0.18)), 0.8, 8)), 2))

    t0, n, live = time.time(), len(pop), {}
    with ThreadPoolExecutor(9) as ex:
        while live or time.time() - t0 < seconds:
            while len(live) < 9 and time.time() - t0 < seconds:
                n += 1
                h = (4, 6, 8)[n % 3]
                live[ex.submit(evaluate, new(h), h, f"s{n}")] = n
            done, _ = wait(live, return_when=FIRST_COMPLETED)
            for f in done:
                live.pop(f)
                pop.append(f.result())
                with OUT.open("a", encoding="utf-8") as fh:
                    fh.write(json.dumps(pop[-1]) + "\n")


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 1500.0)
