"""WS-C: exact-CAD verification of the light TOPO_DUAL cages found by the height-capped searches.

Runs the same `evaluate_full_candidate_verification` pipeline that produced
VERIFIED_FINAL_LEADERBOARD.csv (exact watertight CAD mass, 40..60 g eggs, canonical + oblique
orientations, sequential 2nd drop, mesh/imperfection/+-15 % audits), so results are directly
comparable to the frozen finalists. P2_AEGIS_V2_ALT is re-run as a reproducibility control.

Output: optimization/p2_light_verified.jsonl (one record per candidate, appended; resumable)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from scripts.run_final_design_freeze_verification import evaluate_full_candidate_verification  # noqa: E402

OUT = ROOT / "optimization" / "p2_light_verified.jsonl"
WORK = ROOT / "simulations" / "impact" / "p2_light_verify_oc"
GRID = (8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0)


def td(od, bay, di, do, hr=0.0):
    return {"architecture": "topo_dual", "cage_outer_size_mm": od, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": bay,
            "p2_outer_truncation_r_mm": round(0.5 * od, 1), "p2_d_inner_mm": di, "p2_d_outer_mm": do,
            "p2_hollow_ratio": hr, "p2_strut_segments": 20}


CANDIDATES = [
    # id, source trial, material, cushion, plateau scale, cfg
    ("P2-LT-01", "cap18ft TR019", "PA12_MJF", "tensegrity", 1.105, td(233.5, 59.4, 2.04, 1.81)),
    ("P2-LT-02", "cap18ft TR029", "PA11_SLS", "tensegrity", 1.152, td(267.6, 69.4, 2.44, 2.01)),
    ("P2-LT-03", "cap16ft TR021", "PA11_SLS", "tensegrity", 1.349, td(220.6, 63.9, 2.49, 1.99, 0.31)),
    ("P2-LT-04", "cap18ft TR026", "PA12_MJF", "tensegrity", 1.092, td(233.5, 61.0, 1.94, 1.80)),
    ("CTRL-AEGIS_V2_ALT", "freeze control", "PA12_MJF", "tensegrity", 1.115,
     {"architecture": "aegis_v2", "cage_outer_size_mm": 257.7, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 57.2,
      "p2_outer_truncation_r_mm": 128.9, "p2_d_inner_mm": 2.02, "p2_d_outer_mm": 2.02, "p2_hollow_ratio": 0.0,
      "p2_bow_amp_mm": 2.0, "p2_strut_segments": 24}),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ids", nargs="*", default=None)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    for k, v in mats.items():
        v["id"] = k
    dens_full = np.asarray(json.loads((ROOT / "optimization" / "_topo_dual_cache.json").read_text(encoding="utf-8"))["density_full"], dtype=np.float64)
    done = set()
    if OUT.exists():
        done = {json.loads(l)["candidate_id"] for l in OUT.read_text(encoding="utf-8").splitlines() if l.strip()}
    WORK.mkdir(parents=True, exist_ok=True)

    specs = []
    for cid, src, mat, cush, ps, cfg in CANDIDATES:
        if (args.ids and cid not in args.ids) or cid in done:
            continue
        specs.append({"candidate_id": cid, "role": f"WS-C light cage ({src})", "material_id": mat, "cushion_type": cush,
                      "tpu_plateau_scale": ps, "cfg": cfg, "heights_grid": GRID})

    def run(spec):
        try:
            return evaluate_full_candidate_verification(spec, mats, dens_full, WORK)
        except Exception as exc:  # preserve failed runs
            return {"candidate_id": spec["candidate_id"], "status": "ERROR", "error": repr(exc)}

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(run, s): s["candidate_id"] for s in specs}
        for f in as_completed(futs):
            rec = f.result()
            rec.setdefault("status", "OK")
            with OUT.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec, default=float) + "\n")
            if rec["status"] == "OK":
                hs = {int(r["egg_mass_g"]): (r["verified_single_drop_ft"], r["verified_repeated_drop_ft"]) for r in rec["egg_records"]}
                print(f"{rec['candidate_id']}: prot={rec['protector_mass_g']} g  H(single/rep) by egg={hs}  "
                      f"P50={rec['official_score_50g']}  mean40-60={rec['mean_official_score_40_60']}", flush=True)
            else:
                print(f"{rec['candidate_id']}: ERROR {rec['error']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
