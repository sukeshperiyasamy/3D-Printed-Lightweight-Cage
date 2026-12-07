# ICAMC 2027 — Official Competition Score Audit & Leaderboard Recalculation

**Audit Date:** 2026-12-07  
**Canonical Scoring Module:** [official_scoring.py](../optimization/official_scoring.py)  
**Recalculated Leaderboard:** [CORRECTED_CANDIDATE_LEADERBOARD.csv](../optimization/CORRECTED_CANDIDATE_LEADERBOARD.csv)  
**Regression Suite:** [test_official_scoring.py](../tests/test_official_scoring.py)

---

## 1. Root Cause of the Scoring Defect

Under the official ICAMC 2027 Stage 3 (Prototype 2 Egg-Drop) rules, the competition score is:

$$P = \frac{\text{survived\_drop\_height\_ft}}{\text{total\_assembly\_mass\_g}}$$

where the denominator **complete assembly mass** includes every object dropped onto the concrete target:

$$m_{\text{total\_assembly}} = m_{\text{outer\_cage}} + m_{\text{cushion}} + m_{\text{fittings}} + m_{\text{adhesive}} + m_{\text{egg}}$$

with raw chicken egg mass $m_{\text{egg}} \in [40,\,60]\text{ g}$ (`50 g` nominal).

Across prior Phase 2–4 scripts and CSV leaderboards, **nine codebase locations** computed, plotted, or optimized on:

$$\text{cage\_only\_efficiency} = \frac{\text{survived\_drop\_height\_ft}}{m_{\text{outer\_cage}} + m_{\text{cushion}}}$$

omitting the `40–60 g` raw egg (and any retention fittings/adhesive). Because the egg accounts for `~54–70%` of total assembly mass, maximizing `cage_only_efficiency` severely distorted candidate rankings in favor of fragile ultralight shells (`~22–26 g`) that failed earlier in drop height rather than stronger energy-absorbing cages (`~40–45 g`) that survive higher drops.

---

## 2. Repository-Wide Code Audit & Remediation Inventory

Every scoring/objective/ranking module across the repository was refactored onto [compute_competition_metrics](../optimization/official_scoring.py) with explicit independent mass fields (`outer_cage_mass_g`, `cushion_mass_g`, `fittings_mass_g`, `adhesive_mass_g`, `egg_mass_g`, `protector_mass_g`, `total_assembly_mass_g`, `cage_only_efficiency`, and `official_competition_score`):

| File | Previous Defect | Remediation Applied |
| :--- | :--- | :--- |
| [official_scoring.py](../optimization/official_scoring.py) | Missing single source of truth | Canonical `compute_competition_metrics()`, `evaluate_egg_mass_grid()` over `{40,45,50,55,60} g`, `rank_candidates_by_official_score()` |
| [egg_drop_analytical.py](../simulations/impact/egg_drop_analytical.py) | Exposed `score_P_ft_per_g_cage_only` alongside incl-egg | Uses `compute_competition_metrics()`, exposes `official_competition_score` (`score_P_official_ft_per_g`) & `cage_only_efficiency_diagnostic_ft_per_g` |
| [openradioss_impact.py](../simulations/impact/openradioss_impact.py) | Returned `p_score_cage_only_single` / `_repeated` | Computes full mass components + `official_competition_score_single`, `_repeated`; keeps `cage_only_efficiency` diagnostic only |
| [explicit_audit.py](../simulations/impact/explicit_audit.py) | Computed `eff_cage_only` without `fittings`/`adhesive` pass-through | Accepts `fittings_mass_g`, `adhesive_mass_g`, `tpu_plateau_scale`, uses `compute_competition_metrics()`, returns `official_competition_score` |
| [inverse_impact.py](../simulations/impact/inverse_impact.py) | Hardcoded `egg_mass_g=50.0`, prioritized `score_cage_cushion_*` | Exposes explicit `fittings`/`adhesive`/`egg_mass_g` + `official_competition_score_worst100` / `_90pct` |
| [evolutionary_codesign.py](../optimization/evolutionary_codesign.py) | NSGA-II `F[:,1]`, Optuna `_optuna_obj`, and RF surrogate targeted `score_assy_*` (cage-only) | Refactored NSGA-II, Optuna, and RF surrogate strictly onto `official_competition_score_worst100` / `_90pct` |
| [run_phase3_mission_rank1.py](../scripts/run_phase3_mission_rank1.py) | Track A `combined_rank_score`, Track B Optuna `objective`, `explicit_champions.sort`, and cushion bar chart used `eff_ft_per_g_cage` | Switched all 4 ranking/optimization/plot paths to `official_competition_score` |
| [run_phase4_win_first_optimization.py](../scripts/run_phase4_win_first_optimization.py) | `_rank_key`, `_build_master_leaderboard`, and plots ranked by `score_assy_90pct_ft_g` | Ranks strictly by `official_competition_score` & updates plot axes/thresholds to total assembly |
| [run_aegis_architecture_and_process_study.py](../scripts/run_aegis_architecture_and_process_study.py) & [task6_egg_drop_campaign.py](../scripts/task6_egg_drop_campaign.py) | Plotted and stored `p_score_cage_only_*` as `stage3_score` / competition score | Switched `stage3_score` and charts to `official_competition_score` (with egg mass included) |

---

## 3. Historical Benchmark Verification & Rank Reversals (`51` Entries)

Recalculated across all 51 historical entries from [IMPACT_OPTIMIZATION_RESULTS.csv](../optimization/IMPACT_OPTIMIZATION_RESULTS.csv), [COMMON_ARCHITECTURE_RANKING.csv](../optimization/COMMON_ARCHITECTURE_RANKING.csv), [aegis_study_summary.json](../optimization/aegis_study_summary.json), [phase4_win_first_summary.json](../optimization/phase4_win_first_summary.json), and [task6_impact_summary.json](../simulations/impact/task6_impact_summary.json) in [CORRECTED_CANDIDATE_LEADERBOARD.csv](../optimization/CORRECTED_CANDIDATE_LEADERBOARD.csv):

| Global Rank | Source Table (Prior Rank -> Official) | Candidate ID | Arch / Material / Cushion | Protector Mass (g) | Total w/ 50g Egg (g) | Survived Height (ft) | Buggy Reported (`cage_only`) | Official Score $P_{50}$ (`ft/g`) | Range `[40g .. 60g]` (Fixed-H Sens.) |
| :---: | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **#1** | `IMPACT_OPT` (`#6 -> #1`, **+5**) | **`OPT_11_bccz_serp`** | `bccz` / `PA11_SLS` / `serpentine` | `42.53` | `92.53` | `16.0`* | `0.3762` | **`0.1729`** | `0.1939 .. 0.1561` |
| **#2** | `IMPACT_OPT` (`#7 -> #2`, **+5**) | `OPT_07_bccz_serp` | `bccz` / `PA11_SLS` / `serpentine` | `44.18` | `94.18` | `16.0`* | `0.3621` | `0.1699` | `0.1901 .. 0.1536` |
| **#3** | `IMPACT_OPT` (`#1 -> #3`, **-2**) | `OPT_01_topo__tens` | `topo_dual` / `PA11_SLS` / `tensegrity` | `25.82` | `75.82` | `12.0`* | `0.4647` | `0.1583` | `0.1823 .. 0.1398` |
| **#4** | `IMPACT_OPT` (`#2 -> #4`, **-2**) | `OPT_02_topo__tens` | `topo_dual` / `PA11_SLS` / `tensegrity` | `26.62` | `76.62` | `12.0`* | `0.4508` | `0.1566` | `0.1801 .. 0.1385` |
| **#8** | `IMPACT_OPT` (`#9 -> #8`, **+1**) | `OPT_10_bccz_hone` | `bccz` / `PETG` / `honeycomb` | `48.72` | `98.72` | `12.0`* | `0.2463` | `0.1216` | `0.1353 .. 0.1104` |
| **#9** | `IMPACT_OPT` (`#8 -> #9`, **-1**) | `OPT_06_topo__serp` | `topo_dual` / `ASA_FDM` / `serpentine` | `33.68` | `83.68` | `10.0`* | `0.2969` | `0.1195` | `0.1357 .. 0.1067` |
| **#10** | `PHASE4_WIN_FIRST` (`#1 -> #1` internal, `#10` global) | `P4-01-AEGIS-ASA_FDM` | `aegis_v2` / `ASA_FDM` / `integrated` | `22.77` | `72.77` | `8.0` (2DOF) | `0.3514` | `0.1099` | `0.1274 .. 0.0967` |
| **#12** | `COMMON_ARCH` (`#2 -> #1`, **+1**) | `COMMON_TOPO_DUAL` | `topo_dual` / `PA11_SLS` / `serpentine` | `26.87` | `76.87` | `8.0` | `0.2978` | `0.1041` | `0.1196 .. 0.0921` |
| **#20** | `COMMON_ARCH` (`#1 -> #2`, **-1**) | `COMMON_BCCZ` | `bccz` / `PLA_STD` / `serpentine` | `33.92` | `83.92` | `6.0` | `0.1769` | `0.0715` | `0.0812 .. 0.0639` |

\* *Note on Pre-Calibration OpenCourant Heights (`OPT_11_bccz_serp`, `OPT_01_topo__tens`, etc.):* While recalculating denominators immediately reverses rankings (`0.1729` > `0.1583`), **both** entries carry `audit_flag: Peak G=223.5 / 173.1 (pre-lockup audit)` because Phase 3 used over-damped spring viscosity ($\zeta = 0.16$) and aggressive Reissner patch attenuation. See the Phase 4 Credibility Audit & calibrated explicit re-optimization for conservative post-audit drop heights across `{40, 45, 50, 55, 60} g` eggs.

### Key Architectural Consequence
1. **Why Phase 4 `AEGIS_V2` Ranked Falsely #1 in `master_leaderboard.csv`:** Optimizing without egg mass rewarded an ultra-light `22.77 g` cage surviving `8 ft` (`0.3514` cage-only), whose true competition score is only **`0.1099 ft/g`** — **36% lower** than `OPT_11_bccz_serp` (`0.1729 ft/g`) and **31% lower** than `OPT_01_topo__tens` (`0.1583 ft/g`).
2. **Why Higher-Energy Cages Win With Real Egg Mass:** At $m_{\text{egg}} = 50\text{ g}$, increasing protector mass by `+16.71 g` (from `25.82 g` to `42.53 g`) only increases total assembly mass by `+22.0%`, so any architecture turning that mass into a `+33%` gain in safe drop height (`12 ft -> 16 ft`) **wins unconditionally** on the official competition metric.
