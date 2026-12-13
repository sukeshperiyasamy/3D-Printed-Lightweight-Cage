"""WS-C: Re-rank Prototype 2 egg-drop candidates under a venue drop-height cap.

The official score is P = H_survived / total_assembly_mass. If the venue cannot
drop higher than H_cap, every cage that survives H_cap scores the same numerator,
so the lightest cage that reaches the cap wins. This script quantifies that.

Inputs (all simulation, uncalibrated against real eggs):
  * optimization/VERIFIED_FINAL_LEADERBOARD.csv  -> high-fidelity verified finalists
    (tier "VERIFIED": multi-egg 40..60 g, repeated-drop, mesh/imperfection audits)
  * optimization/p2_light_verified.jsonl          -> WS-C light cages, same exact-CAD verifier
    (tier "VERIFIED"; CTRL-AEGIS_V2_ALT is the reproducibility control)
  * optimization/official_score_trials_cap*ft.jsonl -> WS-C light-cage capped Optuna searches
    (tier "SCREENING": fast graph-only sweep, 50 g + 60 g egg only, swept up to the cap)
  The Phase 4 log optimization/official_score_trials.jsonl is NOT used: re-running its trial-0
  anchor on the current code gives 48.7 g / 14 ft instead of the logged 46.6 g / 16 ft, so those
  screening records predate later model changes.

Two scores per cap:
  * deterministic: min(H_sim, H_cap) / mass
  * round-by-round expected: rounds at 4, 6, 8 ... ft up to the cap; each drop survives with
    probability p_drop (taken from the Monte-Carlo intact % at the candidate's verified height,
    or a discounted value for sensitivity); a drop above the simulated limit fails. The score is
    the last height passed. This penalises long round sequences with a fragile margin.

Outputs: optimization/p2_height_cap_rerank.csv, optimization/p2_height_cap_rerank.json
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from optimization.official_scoring import compute_competition_metrics  # noqa: E402

LEADERBOARD = ROOT / "optimization" / "VERIFIED_FINAL_LEADERBOARD.csv"
TRIALS = [*sorted((ROOT / "optimization").glob("official_score_trials_cap*ft.jsonl"))]
LIGHT_VERIFIED = ROOT / "optimization" / "p2_light_verified.jsonl"
OUT_CSV = ROOT / "optimization" / "p2_height_cap_rerank.csv"
OUT_JSON = ROOT / "optimization" / "p2_height_cap_rerank.json"

CAPS_FT = (12.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0)
START_FT, STEP_FT = 4.0, 2.0
EGGS = (40.0, 45.0, 50.0, 55.0, 60.0)
# Per-drop survival sensitivity: "sim" = MC value from the model; others are flat discounts that
# stand in for the uncalibrated real-egg scatter until WS-D calibration data exists.
P_DROP_CASES = {"sim": None, "p97": 0.97, "p93": 0.93}


def rounds_up_to(cap: float) -> list[float]:
    h, out = START_FT, []
    while h <= cap + 1e-9:
        out.append(h)
        h += STEP_FT
    return out


def expected_round_score(h_limit: float, cap: float, p_drop: float, mass_g: float) -> tuple[float, float]:
    """Expected last-passed height and expected score over sequential rounds."""
    e_h, p_alive, last = 0.0, 1.0, 0.0
    for h in rounds_up_to(cap):
        p = p_drop if h <= h_limit + 1e-9 else 0.0
        e_h += p_alive * (1.0 - p) * last
        p_alive *= p
        last = h
    e_h += p_alive * last
    return e_h, e_h / mass_g


MC_KEYS = ("face_mc_pct", "edge_mc_pct", "corner_mc_pct", "oblique_min_mc_pct", "drop2_min_mc_pct")


def _add_egg_row(cands: dict, r: dict, cid: str, arch: str, mat: str, cush: str) -> None:
    c = cands.setdefault(cid, {
        "candidate_id": cid, "tier": "VERIFIED", "architecture": arch, "material": mat, "cushion": cush,
        "cage_g": float(r["outer_cage_mass_g"]), "cushion_g": float(r["cushion_mass_g"]),
        "fittings_g": float(r["fittings_mass_g"]), "adhesive_g": float(r["adhesive_mass_g"]),
        "protector_g": float(r["protector_mass_g"]), "h_by_egg": {}, "mc_by_egg": {},
    })
    e = float(r["egg_mass_g"])
    # repeated-drop height is the conservative limit for a multi-round campaign
    c["h_by_egg"][e] = min(float(r["verified_single_drop_ft"]), float(r["verified_repeated_drop_ft"]))
    mcs = [float(r[k]) for k in MC_KEYS if r.get(k) not in (None, "")]
    c["mc_by_egg"][e] = min(mcs) if mcs else 0.0


def load_verified() -> list[dict]:
    cands: dict[str, dict] = {}
    for r in csv.DictReader(LEADERBOARD.open(encoding="utf-8")):
        _add_egg_row(cands, r, r["candidate_id"], r["architecture"], r["material_id"], r["cushion_type"])
    # WS-C exact-CAD verified light cages (same pipeline as the leaderboard)
    if LIGHT_VERIFIED.exists():
        for line in LIGHT_VERIFIED.read_text(encoding="utf-8").splitlines():
            rec = json.loads(line) if line.strip() else {}
            if rec.get("status", "OK") != "OK":
                continue
            for r in rec["egg_records"]:
                _add_egg_row(cands, r, rec["candidate_id"], rec["architecture"], rec["material_id"], rec["cushion_type"])
    return list(cands.values())


def load_screening() -> list[dict]:
    out = []
    for path in TRIALS:
        if not path.exists():
            continue
        src = path.stem
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("status") != "OK":
                continue
            h50, h60 = float(r["h_50g_ft"]), float(r["h_60g_ft"])
            mc = float(r.get("min_mc_pct", 0.0))
            out.append({
                "candidate_id": f"{src.replace('official_score_trials', 'TR')}_{int(r['trial_id']):03d}",
                "tier": "SCREENING", "architecture": r["architecture"], "material": r["material"], "cushion": r["cushion_type"],
                "cage_g": float(r["outer_cage_mass_g"]), "cushion_g": float(r["cushion_mass_g"]),
                "fittings_g": float(r["fittings_mass_g"]), "adhesive_g": float(r["adhesive_mass_g"]),
                "protector_g": float(r["protector_mass_g"]),
                # only 50 g and 60 g were simulated: use 50 g height for 40-55 g (optimistic for 55 g),
                # 60 g height for 60 g
                "h_by_egg": {40.0: h50, 45.0: h50, 50.0: h50, 55.0: min(h50, max(h60, h50 - 2.0)), 60.0: h60},
                "mc_by_egg": {e: mc for e in EGGS},
            })
    return out


def score_candidate(c: dict, cap: float) -> dict:
    row = {k: c[k] for k in ("candidate_id", "tier", "architecture", "material", "cushion", "protector_g")}
    row["cap_ft"] = cap
    det, exp = {}, {k: {} for k in P_DROP_CASES}
    for e in EGGS:
        m = compute_competition_metrics(c["cage_g"], c["cushion_g"], c["fittings_g"], c["adhesive_g"], e,
                                        c["h_by_egg"][e], height_cap_ft=cap)
        det[e] = m["official_competition_score"]
        for case, pval in P_DROP_CASES.items():
            p = (c["mc_by_egg"][e] / 100.0) if pval is None else pval
            exp[case][e] = expected_round_score(c["h_by_egg"][e], cap, p, m["total_assembly_mass_g"])[1]
    row["h50_sim_ft"] = c["h_by_egg"][50.0]
    row["h60_sim_ft"] = c["h_by_egg"][60.0]
    row["reaches_cap_50g"] = c["h_by_egg"][50.0] >= cap
    row["reaches_cap_60g"] = c["h_by_egg"][60.0] >= cap
    row["det_score_50g"] = round(det[50.0], 4)
    row["det_score_mean_40_60"] = round(sum(det.values()) / len(det), 4)
    row["det_score_worst_40_60"] = round(min(det.values()), 4)
    for case in P_DROP_CASES:
        row[f"exp_score_50g_{case}"] = round(exp[case][50.0], 4)
        row[f"exp_score_mean_{case}"] = round(sum(exp[case].values()) / len(EGGS), 4)
    return row


def main() -> int:
    cands = load_verified() + load_screening()
    rows = [score_candidate(c, cap) for cap in CAPS_FT for c in cands]
    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    summary: dict = {"caps_ft": CAPS_FT, "n_verified": sum(c["tier"] == "VERIFIED" for c in cands),
                     "n_screening": sum(c["tier"] == "SCREENING" for c in cands), "by_cap": {}}
    for cap in CAPS_FT:
        at = [r for r in rows if r["cap_ft"] == cap]
        entry = {}
        for tier in ("VERIFIED", "ANY"):
            pool = [r for r in at if tier == "ANY" or r["tier"] == tier]
            for key in ("det_score_mean_40_60", "exp_score_mean_sim", "exp_score_mean_p93"):
                best = max(pool, key=lambda r: r[key])
                entry[f"best_{tier.lower()}_{key}"] = {"id": best["candidate_id"], "score": best[key],
                                                       "protector_g": best["protector_g"], "h50": best["h50_sim_ft"], "h60": best["h60_sim_ft"]}
        entry["verified_table"] = sorted(
            [{k: r[k] for k in ("candidate_id", "protector_g", "h50_sim_ft", "h60_sim_ft", "det_score_50g", "det_score_mean_40_60",
                                "exp_score_mean_sim", "exp_score_mean_p97", "exp_score_mean_p93")} for r in at if r["tier"] == "VERIFIED"],
            key=lambda r: -r["det_score_mean_40_60"])
        summary["by_cap"][str(int(cap))] = entry
    OUT_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"{'cap':>4} | {'best VERIFIED (det mean 40-60)':40s} | {'best VERIFIED (exp, p=0.93)':40s} | best ANY (det mean)")
    for cap in CAPS_FT:
        e = summary["by_cap"][str(int(cap))]
        a, b, c = e["best_verified_det_score_mean_40_60"], e["best_verified_exp_score_mean_p93"], e["best_any_det_score_mean_40_60"]
        print(f"{int(cap):>4} | {a['id']:28s} {a['score']:.4f} ({a['protector_g']:.1f} g) | {b['id']:28s} {b['score']:.4f} | {c['id']} {c['score']:.4f} ({c['protector_g']:.1f} g, H50={c['h50']:.0f})")
    print("\nVerified finalists, det mean 40-60 g score by cap:")
    ids = [c["candidate_id"] for c in cands if c["tier"] == "VERIFIED"]
    print(f"{'cap':>4} " + " ".join(f"{i[:24]:>24s}" for i in ids))
    for cap in CAPS_FT:
        vals = {r["candidate_id"]: r for r in rows if r["cap_ft"] == cap and r["tier"] == "VERIFIED"}
        print(f"{int(cap):>4} " + " ".join(f"{vals[i]['det_score_mean_40_60']:>11.4f}/{vals[i]['exp_score_mean_p93']:<12.4f}" for i in ids))
    print(f"\nWrote {OUT_CSV.name}, {OUT_JSON.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
