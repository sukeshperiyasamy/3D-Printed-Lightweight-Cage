"""Recalculate all historical Phase 1–4 candidates under the official ICAMC 2027 competition score.

Writes:
  - optimization/CORRECTED_CANDIDATE_LEADERBOARD.csv
  - optimization/corrected_leaderboard_summary.json
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from optimization.official_scoring import evaluate_egg_mass_grid, rank_candidates_by_official_score


def main() -> int:
    rows: list[dict[str, Any]] = []

    # 1. Phase 3 Track B / Explicit Champions (IMPACT_OPTIMIZATION_RESULTS.csv)
    imp_path = ROOT / "optimization" / "IMPACT_OPTIMIZATION_RESULTS.csv"
    if imp_path.exists():
        with imp_path.open(encoding="utf-8") as fh:
            for prior_idx, r in enumerate(csv.DictReader(fh), start=1):
                cage_g = float(r["cage_mass_g"])
                cush_g = float(r["cradle_mass_g"])
                h_ft = float(r["oc_verified_all_orient_ft"])
                grid = evaluate_egg_mass_grid(cage_g, cush_g, 0.0, 0.0, h_ft)
                nom = grid["nominal_50g"]
                rows.append({
                    "source_table": "IMPACT_OPTIMIZATION_RESULTS",
                    "prior_rank": prior_idx,
                    "candidate_id": r["rank_id"],
                    "architecture": r["architecture"],
                    "material_id": r["material"],
                    "cushion_type": r["cushion_type"],
                    "outer_cage_mass_g": nom["outer_cage_mass_g"],
                    "cushion_mass_g": nom["cushion_mass_g"],
                    "fittings_mass_g": nom["fittings_mass_g"],
                    "adhesive_mass_g": nom["adhesive_mass_g"],
                    "protector_mass_g": nom["protector_mass_g"],
                    "egg_mass_g": 50.0,
                    "total_assembly_mass_g": nom["total_assembly_mass_g"],
                    "survived_drop_height_ft": h_ft,
                    "prior_reported_score": round(float(r["eff_ft_per_g_cage"]), 4),
                    "prior_score_basis": "cage_plus_cushion_only (BUG)",
                    "cage_only_efficiency": nom["cage_only_efficiency"],
                    "official_competition_score": nom["official_competition_score"],
                    "official_score_40g": grid["official_score_40g"],
                    "official_score_45g": grid["official_score_45g"],
                    "official_score_50g": grid["official_score_50g"],
                    "official_score_55g": grid["official_score_55g"],
                    "official_score_60g": grid["official_score_60g"],
                    "p1_paired_ok": True,
                    "audit_flag": f"Peak G={r.get('worst_peak_G_at_max', '?')} (pre-lockup audit)" if float(r.get("worst_peak_G_at_max") or 0.0) > 150.0 else "Pre-lockup OC verified",
                })

    # 2. Phase 3 Common Architecture Ranking (COMMON_ARCHITECTURE_RANKING.csv)
    com_path = ROOT / "optimization" / "COMMON_ARCHITECTURE_RANKING.csv"
    if com_path.exists():
        with com_path.open(encoding="utf-8") as fh:
            for prior_idx, r in enumerate(csv.DictReader(fh), start=1):
                cage_g = float(r["p2_cage_mass_g"])
                cush_g = float(r["p2_cradle_mass_g"])
                h_ft = float(r["p2_oc_verified_all_orient_ft"])
                grid = evaluate_egg_mass_grid(cage_g, cush_g, 0.0, 0.0, h_ft)
                nom = grid["nominal_50g"]
                rows.append({
                    "source_table": "COMMON_ARCHITECTURE_RANKING",
                    "prior_rank": prior_idx,
                    "candidate_id": f"COMMON_{r['arch_family']}",
                    "architecture": r["arch_family"].lower(),
                    "material_id": r["p1_material"],
                    "cushion_type": r["p2_cushion"],
                    "outer_cage_mass_g": nom["outer_cage_mass_g"],
                    "cushion_mass_g": nom["cushion_mass_g"],
                    "fittings_mass_g": 0.0,
                    "adhesive_mass_g": 0.0,
                    "protector_mass_g": nom["protector_mass_g"],
                    "egg_mass_g": 50.0,
                    "total_assembly_mass_g": nom["total_assembly_mass_g"],
                    "survived_drop_height_ft": h_ft,
                    "prior_reported_score": round(float(r["p2_ft_per_g_cage"]), 4),
                    "prior_score_basis": "cage_plus_cushion_only (BUG)",
                    "cage_only_efficiency": nom["cage_only_efficiency"],
                    "official_competition_score": nom["official_competition_score"],
                    "official_score_40g": grid["official_score_40g"],
                    "official_score_45g": grid["official_score_45g"],
                    "official_score_50g": grid["official_score_50g"],
                    "official_score_55g": grid["official_score_55g"],
                    "official_score_60g": grid["official_score_60g"],
                    "p1_paired_ok": float(r["p1_audited_15s_N"]) >= 2500.0,
                    "audit_flag": f"Paired P1={r['p1_audited_kgf_per_g']} kgf/g",
                })

    # 3. Phase 3 AEGIS & Process Study (aegis_study_summary.json)
    aeg_path = ROOT / "optimization" / "aegis_study_summary.json"
    if aeg_path.exists():
        aeg_res = json.loads(aeg_path.read_text(encoding="utf-8")).get("results", [])
        aeg_sorted = sorted(aeg_res, key=lambda x: x.get("stage3_score_ft_per_g_single", 0.0), reverse=True)
        for prior_idx, r in enumerate(aeg_sorted, start=1):
            cage_g = float(r["p2_cage_g"])
            cush_g = float(r["p2_tpu_g"])
            h_ft = float(r["p2_max_single_drop_90pct_ft"])
            grid = evaluate_egg_mass_grid(cage_g, cush_g, 0.0, 0.0, h_ft)
            nom = grid["nominal_50g"]
            rows.append({
                "source_table": "AEGIS_PROCESS_STUDY",
                "prior_rank": prior_idx,
                "candidate_id": f"AEGIS_STUDY_{r['design_id']}",
                "architecture": r["architecture"],
                "material_id": r["material_id"],
                "cushion_type": "serpentine" if cush_g > 2.0 else "none",
                "outer_cage_mass_g": nom["outer_cage_mass_g"],
                "cushion_mass_g": nom["cushion_mass_g"],
                "fittings_mass_g": 0.0,
                "adhesive_mass_g": 0.0,
                "protector_mass_g": nom["protector_mass_g"],
                "egg_mass_g": 50.0,
                "total_assembly_mass_g": nom["total_assembly_mass_g"],
                "survived_drop_height_ft": h_ft,
                "prior_reported_score": round(float(r["stage3_score_ft_per_g_single"]), 4),
                "prior_score_basis": "cage_plus_cushion_only (BUG)",
                "cage_only_efficiency": nom["cage_only_efficiency"],
                "official_competition_score": nom["official_competition_score"],
                "official_score_40g": grid["official_score_40g"],
                "official_score_45g": grid["official_score_45g"],
                "official_score_50g": grid["official_score_50g"],
                "official_score_55g": grid["official_score_55g"],
                "official_score_60g": grid["official_score_60g"],
                "p1_paired_ok": bool(r.get("stage2_top10_qualified", False)),
                "audit_flag": f"2DOF analytical ({r['process']})",
            })

    # 4. Phase 4 Win-First Finalists (phase4_win_first_summary.json)
    p4_path = ROOT / "optimization" / "phase4_win_first_summary.json"
    if p4_path.exists():
        p4_res = json.loads(p4_path.read_text(encoding="utf-8")).get("verified_phase4_finalists", [])
        p4_sorted = sorted(p4_res, key=lambda x: x.get("score_assy_90pct_ft_g", 0.0), reverse=True)
        for prior_idx, r in enumerate(p4_sorted, start=1):
            cage_g = float(r["p2_cage_g"])
            cush_g = float(r["p2_cradle_g"])
            h_ft = float(r["p2_90pct_ft"])
            grid = evaluate_egg_mass_grid(cage_g, cush_g, 0.0, 0.0, h_ft)
            nom = grid["nominal_50g"]
            rows.append({
                "source_table": "PHASE4_WIN_FIRST",
                "prior_rank": prior_idx,
                "candidate_id": r["design_id"],
                "architecture": r["architecture"],
                "material_id": r["material_id"],
                "cushion_type": "integrated_cradle",
                "outer_cage_mass_g": nom["outer_cage_mass_g"],
                "cushion_mass_g": nom["cushion_mass_g"],
                "fittings_mass_g": 0.0,
                "adhesive_mass_g": 0.0,
                "protector_mass_g": nom["protector_mass_g"],
                "egg_mass_g": 50.0,
                "total_assembly_mass_g": nom["total_assembly_mass_g"],
                "survived_drop_height_ft": h_ft,
                "prior_reported_score": round(float(r["score_assy_90pct_ft_g"]), 4),
                "prior_score_basis": "cage_plus_cushion_only (BUG)",
                "cage_only_efficiency": nom["cage_only_efficiency"],
                "official_competition_score": nom["official_competition_score"],
                "official_score_40g": grid["official_score_40g"],
                "official_score_45g": grid["official_score_45g"],
                "official_score_50g": grid["official_score_50g"],
                "official_score_55g": grid["official_score_55g"],
                "official_score_60g": grid["official_score_60g"],
                "p1_paired_ok": float(r.get("p1_cap_kgf", 0.0)) >= 350.0,
                "audit_flag": "2DOF analytical; OC linear spring G>390",
            })

    # 5. Task 6 Historical Campaign (task6_impact_summary.json)
    t6_path = ROOT / "simulations" / "impact" / "task6_impact_summary.json"
    if t6_path.exists():
        t6_res = json.loads(t6_path.read_text(encoding="utf-8")).get("results", [])
        for prior_idx, r in enumerate(t6_res, start=1):
            cage_g = float(r["slicer_cage_g"])
            cush_g = float(r["slicer_tpu_g"])
            ana = r["analytical_impact"]
            h_ft = float(ana["max_single_drop_90pct_all_orient_ft"])
            grid = evaluate_egg_mass_grid(cage_g, cush_g, 0.0, 0.0, h_ft)
            nom = grid["nominal_50g"]
            rows.append({
                "source_table": "TASK6_CAMPAIGN",
                "prior_rank": prior_idx,
                "candidate_id": f"TASK6_{r['design_id']}",
                "architecture": r["architecture"],
                "material_id": r["material_id"],
                "cushion_type": "tpu_cradle",
                "outer_cage_mass_g": nom["outer_cage_mass_g"],
                "cushion_mass_g": nom["cushion_mass_g"],
                "fittings_mass_g": 0.0,
                "adhesive_mass_g": 0.0,
                "protector_mass_g": nom["protector_mass_g"],
                "egg_mass_g": 50.0,
                "total_assembly_mass_g": nom["total_assembly_mass_g"],
                "survived_drop_height_ft": h_ft,
                "prior_reported_score": round(float(ana.get("p_score_cage_only_single", 0.0)), 4),
                "prior_score_basis": "cage_plus_cushion_only (BUG)",
                "cage_only_efficiency": nom["cage_only_efficiency"],
                "official_competition_score": nom["official_competition_score"],
                "official_score_40g": grid["official_score_40g"],
                "official_score_45g": grid["official_score_45g"],
                "official_score_50g": grid["official_score_50g"],
                "official_score_55g": grid["official_score_55g"],
                "official_score_60g": grid["official_score_60g"],
                "p1_paired_ok": "CTRL" not in r["design_id"],
                "audit_flag": "Phase 2 OrcaSlicer mass + 2DOF",
            })

    ranked = rank_candidates_by_official_score(rows)
    # Also compute within-table official rank shift
    by_src: dict[str, list[dict[str, Any]]] = {}
    for row in ranked:
        by_src.setdefault(row["source_table"], []).append(row)
    for src_rows in by_src.values():
        for src_rank, row in enumerate(src_rows, start=1):
            row["within_table_official_rank"] = src_rank
            row["within_table_rank_shift"] = int(row["prior_rank"]) - src_rank

    cols = [
        "official_rank", "within_table_official_rank", "prior_rank", "within_table_rank_shift",
        "source_table", "candidate_id", "architecture", "material_id", "cushion_type",
        "outer_cage_mass_g", "cushion_mass_g", "fittings_mass_g", "adhesive_mass_g",
        "protector_mass_g", "egg_mass_g", "total_assembly_mass_g", "survived_drop_height_ft",
        "official_competition_score", "cage_only_efficiency", "prior_reported_score", "prior_score_basis",
        "official_score_40g", "official_score_45g", "official_score_50g", "official_score_55g", "official_score_60g",
        "p1_paired_ok", "audit_flag",
    ]
    out_csv = ROOT / "optimization" / "CORRECTED_CANDIDATE_LEADERBOARD.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in ranked:
            w.writerow({k: r[k] for k in cols})

    out_json = ROOT / "optimization" / "corrected_leaderboard_summary.json"
    out_json.write_text(json.dumps({"total_historical_entries": len(ranked), "top15": ranked[:15], "all_ranked": ranked}, indent=2), encoding="utf-8")

    print(f"Recalculated {len(ranked)} historical candidates -> {out_csv}")
    print("\nTop 10 Global Historical Candidates by Official Competition Score (50g egg):")
    for r in ranked[:10]:
        print(
            f"  #{r['official_rank']:2d} [{r['source_table'][:10]:10s} prior#{r['prior_rank']:2d}->#{r['within_table_official_rank']:2d}] "
            f"{r['candidate_id']:24s} | H={r['survived_drop_height_ft']:4.1f}ft | Prot={r['protector_mass_g']:5.2f}g | "
            f"Tot={r['total_assembly_mass_g']:6.2f}g | Official_P={r['official_competition_score']:.4f} | "
            f"(CageDiag={r['cage_only_efficiency']:.4f})"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
