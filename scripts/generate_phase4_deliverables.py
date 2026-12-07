"""Generate Phase 4 Final Plots, Master Leaderboard Sync, and Summary Telemetry."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))


def main() -> int:
    opt4 = json.loads((ROOT / "optimization" / "official_score_optimization_summary.json").read_text(encoding="utf-8"))
    corr = json.loads((ROOT / "optimization" / "corrected_leaderboard_summary.json").read_text(encoding="utf-8"))
    man_p = ROOT / "outputs" / "manufacturing_packages" / "manufacturing_manifest.json"
    manifest = json.loads(man_p.read_text(encoding="utf-8")) if man_p.exists() else []

    fin = opt4["verified_finalists"]
    plot_dir = ROOT / "outputs" / "plots"
    plot_dir.mkdir(parents=True, exist_ok=True)

    # 1) Official Score Comparison + Egg Mass [40..60 g] Sensitivity + Credibility Audit
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4), dpi=180)

    # Panel 1: Official Score (50g egg) vs Cage-Only Diagnostic (shows denominator rank-reversal clearly!)
    top6 = fin[:6]
    names = [r["candidate_id"].replace("OPT4_", "").replace("_", "\n", 1) for r in top6]
    y = np.arange(len(top6))
    h_bar = 0.36
    axes[0].barh(y - h_bar / 2, [r["official_score_50g"] for r in top6], height=h_bar, color="#0f766e", label="Official Score P (Incl. 50g Egg + 1g Hw)")
    axes[0].barh(y + h_bar / 2, [r["cage_only_efficiency"] for r in top6], height=h_bar, color="#94a3b8", alpha=0.8, label="Cage-Only Diagnostic (Omitted Egg)")
    for idx_r, r in enumerate(top6):
        axes[0].text(r["official_score_50g"] + 0.006, idx_r - h_bar / 2, f"{r['official_score_50g']:.4f} ({r['heights_by_egg_ft']['50g']:.0f}ft)", va="center", fontsize=7.5, fontweight="bold")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(names, fontsize=7.5)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Drop Height / Mass Ratio (ft / g)")
    axes[0].set_title("Buckling-Resolved Official Score vs Diagnostic")
    axes[0].legend(fontsize=7.5, loc="lower right")
    axes[0].grid(True, axis="x", alpha=0.25)

    # Panel 2: Multi-Egg Sensitivity {40, 45, 50, 55, 60} g
    eggs = [40, 45, 50, 55, 60]
    colors = ["#2563eb", "#059669", "#7c3aed", "#d97706", "#dc2626", "#475569"]
    for idx_r, r in enumerate(fin[:6]):
        scores = [r[f"official_score_{e}g"] for e in eggs]
        axes[1].plot(eggs, scores, marker="o", lw=1.9, color=colors[idx_r % len(colors)], label=f"{r['candidate_id'].replace('OPT4_', '')[:14]} (mean {r['official_score_mean_40_60']:.3f})")
    axes[1].set_xlabel("Raw Chicken Egg Mass (g)")
    axes[1].set_ylabel("Official Competition Score (ft / g)")
    axes[1].set_title("Official Score Across Permitted Egg Masses [40..60 g]")
    axes[1].set_xticks(eggs)
    axes[1].legend(fontsize=7)
    axes[1].grid(True, alpha=0.25)

    # Panel 3: Credibility & Convergence Verification (MC Survival % across 2x, 3x, low-zeta, oblique)
    labels_c = [r["candidate_id"].replace("OPT4_", "")[:14] for r in top6]
    mc_2x = [float(r["mc_pct_at_h50"] or 0.0) for r in top6]
    mc_3x = [float((r["credibility_audit"].get("mesh_3x_vs_2x_beam_subdivision") or {}).get("mc_pct", 0.0)) for r in top6]
    mc_ob = [min([v["mc_pct"] for v in (r["credibility_audit"].get("oblique_3orient") or {}).values()] or [0.0]) for r in top6]
    x = np.arange(len(top6))
    w = 0.25
    axes[2].bar(x - w, mc_2x, width=w, color="#2563eb", label="Baseline 2x Corner")
    axes[2].bar(x, mc_3x, width=w, color="#059669", label="Refined 3x Mesh")
    axes[2].bar(x + w, mc_ob, width=w, color="#f59e0b", label="Worst 3-Oblique Angle")
    axes[2].axhline(85.0, color="#dc2626", ls="--", lw=1.2, label="85% MC Gate")
    axes[2].set_xticks(x)
    axes[2].set_xticklabels(labels_c, rotation=22, ha="right", fontsize=7.5)
    axes[2].set_ylim(0, 108)
    axes[2].set_ylabel("Simulated Weibull MC Survival (%)")
    axes[2].set_title("Mesh Convergence (2x vs 3x) & Oblique Robustness")
    axes[2].legend(fontsize=7, loc="lower right")
    axes[2].grid(True, axis="y", alpha=0.25)

    plt.tight_layout()
    plt.savefig(plot_dir / "official_score_pareto_and_egg_sensitivity.png")
    plt.close(fig)

    # 2) Task 5 First-Principles Feasibility Frontier (>0.25, 0.30, 0.40 ft/g)
    hs = opt4["high_score_exploratory_study"]
    brows = hs["parametric_stroke_bounds"]
    ocp = hs["opencourant_wide_envelope_probes"]

    fig2, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.0), dpi=180)
    ods = [r["outer_diam_mm"] for r in brows]
    ax1.plot(ods, [r["50g"] for r in brows], marker="o", lw=2.0, color="#2563eb", label="Parametric Kin. Bound (50g Egg)")
    ax1.plot(ods, [r["60g"] for r in brows], marker="s", lw=1.8, ls="--", color="#059669", label="Parametric Kin. Bound (60g Egg)")
    ax1.scatter([r["cage_outer_size_mm"] for r in fin[:6]], [r["official_score_50g"] for r in fin[:6]], s=95, marker="*", c="#dc2626", zorder=5, label="Verified Buckling-Resolved Finalists (50g)")
    ax1.scatter([r["outer_diam_mm"] for r in ocp], [r["official_competition_score_50g"] for r in ocp], s=70, marker="X", c="#7c3aed", label="Wide BCCZ Untuned Probes (320-360mm)")
    for thr, col, lbl in ((0.25, "#f59e0b", "0.25 ft/g Target"), (0.30, "#ea580c", "0.30 ft/g Target"), (0.40, "#991b1b", "0.40 ft/g Unreachable (No Drag)")):
        ax1.axhline(thr, color=col, ls=":", lw=1.4, label=lbl)
    ax1.set_xlabel("Outer Exoskeleton Diameter (mm)")
    ax1.set_ylabel("Official Competition Score (ft / g Incl. Egg)")
    ax1.set_title("Task 5 First-Principles Score Ceiling vs Outer Diameter")
    ax1.set_ylim(0.04, 0.44)
    ax1.legend(fontsize=7.2, loc="upper left")
    ax1.grid(True, alpha=0.25)

    # Panel B: Required Pure Deceleration Stroke vs Drop Height (Impulse-Momentum)
    h_grid = np.linspace(4.0, 32.0, 50)
    for g_cap, col in ((80.0, "#dc2626"), (100.0, "#2563eb"), (120.0, "#059669")):
        s_min_mm = ((h_grid * 0.3048) / (0.72 * g_cap)) * 1000.0
        ax2.plot(h_grid, s_min_mm, lw=1.8, color=col, label=f"eta=0.72, Peak={g_cap:.0f}G")
    ax2.axvline(20.0, color="#475569", ls="--", lw=1.1, label="Lead Designs (20 ft @ ~107G)")
    ax2.set_xlabel("Drop Height (ft)")
    ax2.set_ylabel("Minimum Required Crush + Cushion Stroke (mm)")
    ax2.set_title("Impulse-Momentum Minimum Physical Stroke vs Drop Height")
    ax2.legend(fontsize=8)
    ax2.grid(True, alpha=0.25)

    plt.tight_layout()
    plt.savefig(plot_dir / "task5_high_score_feasibility_frontier.png")
    plt.close(fig2)

    # 3) Update unified master_leaderboard.csv & json cleanly with Official Score ranking (incl. egg mass!)
    m_rows = []
    for r in fin:
        m_rows.append({
            "rank": r["official_rank"],
            "phase": "Phase 4 Buckling-Resolved",
            "candidate_id": r["candidate_id"],
            "architecture": r["architecture"],
            "material_id": r["material_id"],
            "cushion_type": r["cushion_type"],
            "outer_diam_mm": r["cage_outer_size_mm"],
            "outer_cage_mass_g": r["outer_cage_mass_g"],
            "cushion_mass_g": r["cushion_mass_g"],
            "fittings_mass_g": r["fittings_mass_g"],
            "adhesive_mass_g": r["adhesive_mass_g"],
            "protector_mass_g": r["protector_mass_g"],
            "total_50g_assembly_mass_g": r["total_assembly_mass_g"],
            "h_40g_ft": r["heights_by_egg_ft"]["40g"],
            "h_50g_ft": r["heights_by_egg_ft"]["50g"],
            "h_60g_ft": r["heights_by_egg_ft"]["60g"],
            "official_score_50g": r["official_score_50g"],
            "official_score_mean_40_60": r["official_score_mean_40_60"],
            "official_score_60g": r["official_score_60g"],
            "cage_only_efficiency_diagnostic": r["cage_only_efficiency"],
            "mc_survival_50g_pct": r["mc_pct_at_h50"],
            "mesh_3x_mc_pct": (r["credibility_audit"].get("mesh_3x_vs_2x_beam_subdivision") or {}).get("mc_pct"),
            "measured_physical": "Pending physical 3D print & drop test",
        })
    with (ROOT / "optimization" / "master_leaderboard.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(m_rows[0].keys()))
        w.writeheader()
        w.writerows(m_rows)
    (ROOT / "optimization" / "master_leaderboard.json").write_text(json.dumps({"leaderboard": m_rows}, indent=2), encoding="utf-8")

    # 4) Refresh phase4_win_first_summary.json top-level summary note so no contradictory rank #1 remains
    p4s_path = ROOT / "optimization" / "phase4_win_first_summary.json"
    if p4s_path.exists():
        p4s = json.loads(p4s_path.read_text(encoding="utf-8"))
        for v in p4s.get("verified_phase4_finalists", []):
            v["official_competition_score"] = round(v["p2_90pct_ft"] / (v["p2_assy_g"] + 50.0), 4)
            v["superseded_note"] = "Pre-score-fix 2DOF analytical archive; see official_score_optimization_summary.json for buckling-resolved official score winners."
        p4s_path.write_text(json.dumps(p4s, indent=2), encoding="utf-8")

    print("Generated Phase 4 plots & updated master_leaderboard cleanly.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
