# CLAUDE.md — ICAMC 2027 Lightweight Cage Engineering Project

## 1. Project Identity
- **Competition:** ICAMC 2027 Design Challenge 01 — *A 3D Printed Lightweight Cage* (IIT Guwahati & ISAMC)
- **Official URL:** <https://icamc.in/icamc-2027-challenge/>
- **Deadlines:**
  - Team registration: **2027-01-01** (₹590) — full competition brief sent within 2 working days after verification
  - Stage 1 (3-page concept report, 25 marks): **2027-01-15**
  - Stage 2 (compression test video, 50 marks): **2027-01-25**
  - Top 10 finalists announced: **2027-01-27**
  - Stage 3 (live egg drop final at IIT Guwahati): **2027-02-24 or 2027-02-25**

## 2. Verified Hardware & Environment
- **OS:** Windows 11 Pro 64-bit (`10.0.26200`)
- **CPU:** 12th Gen Intel Core i7-12700F (12 cores / 20 threads)
- **RAM:** ~64 GB (`66,882,564 KB`)
- **GPU:** NVIDIA GeForce RTX 5060 Ti (16 GB VRAM, Driver 610.88 / CUDA 13.3)
- **Disk:** ~465 GB free on `C:\`
- **WSL2:** `Ubuntu-24.04` (`Ubuntu 24.04.5 LTS`), `gcc`, `g++`, `cmake`, `python3` installed; `gmsh` (`4.12.1`) and `calculix-ccx` (`2.21`) available via `apt`
- **Python:** Native Python `3.12.10` + Miniconda3 (`conda 26.9.4`)
- **Other Tools:** Git, VS Code

## 3. Token & Compute Discipline
1. **Never load large `.stl`, `.step`, `.msh`, `.inp`, `.frd`, `.dat`, or `.vtu` files into LLM context.** Always write/run Python scripts in `scripts/` or `simulations/` to parse outputs and print compact JSON/CSV summaries.
2. **Run parameter sweeps and optimization loops locally** via Python scripts, persisting all candidate metadata, geometry checks, and solver summaries to structured JSON/SQLite/CSV in `datasets/` and `simulations/`.
3. **Preserve failed runs:** Every candidate gets a unique ID (e.g. `OCT-BASE-001`) and failure reason recorded rather than discarded.
4. **Update `PROJECT_STATUS.md` after each milestone.**
5. **Engineering integrity:** Clearly distinguish analytical estimates, beam FEA, solid FEA, and physical measurements. Never claim load capacity from linear stress alone; check buckling, cavity intrusion, manufacturability, and egg survival.

## 4. Architecture & Design Rules Summary
- **Prototype 1 (Compression Cube):** `100 × 100 × 100 mm` outer envelope; mass `< 200 g` (including fittings/auxiliaries); central cavity fits a sphere `> 50 mm` diameter; **raw egg (40–60 g) kept inside during step-wise compression (15 s hold per weight step)**; scored by highest valid load per gram.
- **Prototype 2 (Egg Protector Cage):** Same fundamental load-bearing architecture as Prototype 1; outer shape/size open; at least 2 identical cages required; raw chicken egg (`40–60 g`) held snugly (internal cushioning allowed); drop onto concrete from `4 ft` (+`2 ft`/round), no parachutes/slowing devices; scored by $P = \text{drop height (ft)} / \text{complete assembly mass (g)}$.
- See `rules/ICAMC_2027_RULE_MATRIX.md` for confirmed rules vs. unverified assumptions and organizer questions.

## 5. Key Commands (Phase 2 Updated)
```powershell
# Smoke & Phase 1+2 regression tests
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/smoke_test.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe -m unittest tests/test_baseline_pipeline.py tests/test_phase2_pipeline.py -v

# Task 1-7 reproducible Phase 2 workflow
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/audit_phase1.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/task2_octet_sensitivity.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/task3_compare_architectures.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe optimization/multi_objective_opt.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/run_task5_manufacturing.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/task6_egg_drop_campaign.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/task7_rank_candidates.py
```

## Phase 3 Additions (Research DB, Validation & AEGIS Pipeline)
- `research/` - Prior-art matrix (`9` entries), `50`-paper literature corpus (`44` full texts in `research/papers/`), `references.bib`, benchmark tables, and `research/SIMULATION_VALIDATION_PLAN.md`
- `scripts/validate_published_benchmarks.py` -> `simulations/validation/published_benchmark_validation.json` & `outputs/plots/published_benchmark_validation.png`
- `scripts/run_aegis_architecture_and_process_study.py` -> evaluates `CTRL-OCTET-UNIF` control, 8 architectures (`hollow_strut`, `geodesic`, `hybrid_truss_shell`, etc.), and `AEGIS` across `PA12_MJF`, `PA12_SLS`, `PLA_PLUS`, `PETG`, `CF_PA`, `TPU_95A` (`optimization/aegis_study_summary.json`)
- `docs/AEGIS_RESEARCH_AND_DESIGN_REPORT.md` - Prior-art, benchmark & AEGIS synthesis report
- `docs/SIMULATION_AUDIT.md` - 17-point forensic CalculiX & analytical audit of `PARETO-100G-FCC`
- `docs/MATERIAL_CALIBRATION_PLAN.md` - Coupons C1-C6 calibration protocol prior to final prints
- `docs/PHYSICAL_TEST_PLAN.md` - Stage 1 UTM/15s-hold & Stage 2 concrete drop tower SOPs
- `docs/PROTOTYPE_MANUFACTURING_GUIDE.md` - Complete STL/STEP/3MF build parameters for all 13 parts (`outputs/manufacturing_packages/`)
- `docs/PHASE3_REPORT.md` - Master Phase 3 Mission Rank #1 report (`COMMON_ARCHITECTURE_RANKING.csv`, `IMPACT_OPTIMIZATION_RESULTS.csv`)
- `simulations/eggshell_model.py`, `cad/cushion_specimens.py`, `simulations/impact/explicit_audit.py` - Mechanistic Weibull egg model (calibrated Reissner patch attenuation + elastomer $\zeta=0.06$), 4 TPU cushions (`serpentine`, `gyroid`, `honeycomb`, `tensegrity`), and OpenCourant `/FUNCT/1` multi-height explicit sweep engine
- `tests/test_aegis_architectures.py` & `tests/test_phase3_rank1.py` - Automated unit and deliverable verification tests

## 6. Official Competition Scoring & Autonomous Resume Workflow (Phase 4)
- **Canonical Official Score (`optimization/official_scoring.py`):** Always evaluate and optimize strictly on:
  `official_competition_score = survived_drop_height_ft / (outer_cage_mass_g + cushion_mass_g + fittings_mass_g + adhesive_mass_g + egg_mass_g)` across egg masses `{40, 45, 50, 55, 60} g`. Never use `cage_only_efficiency` as an optimizer objective or primary rank key.
- **Persistent Optimization & Recovery Commands:**
```powershell
# Recalculate historical leaderboards cleanly
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/recalculate_official_leaderboard.py

# Start or resume persistent Optuna SQLite official-score optimization + checkpoints (max 2 workers)
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/run_official_score_optimization.py --resume --n-trials 45 --verify-top 5 --n-jobs 2

# Skip Optuna search and resume directly at Stage 2 multi-egg + credibility verification
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/run_official_score_optimization.py --resume --skip-opt --verify-top 5

# Full regression, CAD-to-FEA parity & official-score unit suite
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/smoke_test.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe -m unittest tests/test_baseline_pipeline.py tests/test_phase2_pipeline.py tests/test_aegis_architectures.py tests/test_phase3_rank1.py tests/test_official_scoring.py tests/test_phase4_official_verification.py -v
```

## 7. Final Design Freeze & Physical Test Package
- `docs/FINAL_DESIGN_FREEZE.md`, `docs/CAD_FEA_RECONCILIATION_REPORT.md`, `optimization/VERIFIED_FINAL_LEADERBOARD.csv`
- `PRINTING_QUOTATION_PACKAGE/` (`QUOTE_BOM_SUMMARY.csv`, `README_VENDOR_RFQ.md`, primary/backup/cushion/coupon watertight STLs)
- `docs/EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv`, `docs/FINAL_PHYSICAL_TEST_CHECKLIST.md`
- **Checkpoint Artifacts:** `optimization/optuna_official_score.db` (SQLite Optuna study), `optimization/official_score_trials.jsonl` (append-only deduplicated trial cache by `config_hash`), `optimization/official_score_checkpoint.json`, and `simulations/impact/official_opt_logs/`.
