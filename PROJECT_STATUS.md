# ICAMC 2027 Project Status — Phase 4 Official Score Recovery & Final Optimization Complete

**Repository:** `c:\Users\LOKIKENDE\Downloads\3d design` (Base commit `40f05b0` -> Phase 4 Final Optimization)  
**Primary Mission:** Win First Position in the **ICAMC 2027 Lightweight Cage Design Challenge** at IIT Guwahati (`₹1,00,000` First Prize) — *DESIGN TO WIN. SIMULATE TO VERIFY. TEST TO PROVE.*

---

## 1. Current Stage & Key Outcomes

- **Phase 1–3 Foundations Preserved:** Baseline audit (`OCT-BASE-001`), prior-art systematic review (`P01–P60`), `13`-architecture paired screening, CalculiX `C3D8I` forensic audit (`PARETO-100G-FCC` / `PARETO-150G-BCCZ`), and `PA12_MJF` / `PA11_SLS` material database.
- **Phase 4 Official Score Audit & Remediation (`Done`):**
  - Enforced the official Stage 3 competition metric $P = H_{\text{ft}} / m_{\text{total\_assembly, g}}$ (including outer cage + cushion + `0.80 g` fittings + `0.20 g` adhesive + `40–60 g` egg) across the canonical scoring module ([official_scoring.py](optimization/official_scoring.py)) and all `9` optimization, simulation, and plotting scripts.
  - Recalculated all `51` historical candidates across `{40, 45, 50, 55, 60} g` eggs ([CORRECTED_CANDIDATE_LEADERBOARD.csv](optimization/CORRECTED_CANDIDATE_LEADERBOARD.csv), [OFFICIAL_SCORE_AUDIT.md](docs/OFFICIAL_SCORE_AUDIT.md)).
- **Simulation Credibility Audit & Fixes (`Done`):**
  - Calibrated `EggshellFractureModel` Reissner patch attenuation floor (`0.24`), lowered spring viscosity to realistic elastomer damping ($\zeta = 0.06$), fixed `/PROP/TYPE3` beam end-release flags (`"000 000"` rigid fused joints), enabled `subdivide_per_strut = 2` midspan Euler buckling resolution, and added lower-bay pinch & force-lockup checks ([explicit_audit.py](simulations/impact/explicit_audit.py)).
- **Resumable SQLite Optuna Optimization & Task 5 Study (`Done`):**
  - Completed `32`-trial buckling-resolved Optuna search across `{40..60} g` eggs ([run_official_score_optimization.py](scripts/run_official_score_optimization.py), `optuna_official_score.db`), `3×` mesh convergence checks, oblique drops, `±15%` sensitivity, and Task 5 extreme-score (`0.25–0.40 ft/g`) feasibility proof ([PHASE4_FINAL_REPORT.md](docs/PHASE4_FINAL_REPORT.md)).
  - **#1 Paired Competition Track (`TOPO_DUAL` / `PA12_MJF` — Intact Reconciled Baseline):**
    - P1 Compression Cube: `P1_TOPO_DUAL_PA12` (`71.36 g` CAD, exact-STL `C3D8I K = 3,138.08 N/mm`, `NL Peak = 3,738.8 N` / `381.3 kgf`)
    - P2 #1 Track (`TOPO_DUAL + Tuned Serpentine`): `P2_TOPO_DUAL_SERP_FINAL` (`56.40 g` intact CAD + `8.19 g` PEBA/TPU + `1.00 g` + `50 g` egg = `115.59 g`, **`24.0 ft` all canonical+oblique+Drop-2 -> `0.2076 ft/g`**; `24/24/24/22/20 ft` over `{40..60} g`)
    - P2 #2 Alt Cradle (`TOPO_DUAL + Tuned Tensegrity`): `P2_TOPO_DUAL_TENS_FINAL` (`61.53 g` intact CAD + `4.84 g` PEBA/TPU + `1.00 g` + `50 g` egg = `117.37 g`, **`22.0 ft` -> `0.1874 ft/g`**; `24/22/22/20/18 ft` over `{40..60} g`)
  - **Backup Paired Tracks:** `AEGIS_V2` (`P1_PAIR_AEGIS_V2` `92.70 g` + `P2_AEGIS_V2_ALT` `41.66 g` CAD, `18.0 ft` single / `16.0 ft` rep @ `50 g` -> `0.1851 ft/g`) and `BCCZ` (`PARETO-150G-BCCZ` `132.75 g` `PLA_STD` + `P2_BCCZ_SERP_FINAL` `34.28 g` `PA11_SLS`, `12.0 ft` -> `0.1286 ft/g`).
- **Final Design Freeze & Quotation Package (`Done`):**
  - Resolved inner cradle bay slicing (`r_inner_clear`), OpenCourant mass double-count, and exact N-gon section parity ([CAD_FEA_RECONCILIATION_REPORT.md](docs/CAD_FEA_RECONCILIATION_REPORT.md)), produced [VERIFIED_FINAL_LEADERBOARD.csv](optimization/VERIFIED_FINAL_LEADERBOARD.csv) and [FINAL_DESIGN_FREEZE.md](docs/FINAL_DESIGN_FREEZE.md), and froze vendor-ready [PRINTING_QUOTATION_PACKAGE/](PRINTING_QUOTATION_PACKAGE/README_VENDOR_RFQ.md) + test sheets ([EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv](docs/EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv), [FINAL_PHYSICAL_TEST_CHECKLIST.md](docs/FINAL_PHYSICAL_TEST_CHECKLIST.md)).

---

## 2. Reproducibility & Resume Commands

```powershell
# Resume or extend persistent Optuna official-score optimization:
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/run_official_score_optimization.py --resume --n-trials 48

# Regenerate Phase 4 Pareto charts, Task 5 frontier & master_leaderboard.csv:
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/generate_phase4_deliverables.py

# Regenerate watertight STL / STEP / OrcaSlicer 3MF batch + CAD-reconciled scores:
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/prepare_manufacturing_packages.py

# Full automated verification suite:
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe scripts/smoke_test.py
C:\Users\LOKIKENDE\miniconda3\envs\icamc\python.exe -m unittest tests/test_baseline_pipeline.py tests/test_phase2_pipeline.py tests/test_aegis_architectures.py tests/test_phase3_rank1.py tests/test_official_scoring.py tests/test_phase4_official_verification.py -v
```

---

## 2b. Phase 5 (Started 2026-12-13) — Post-Freeze Competition Readiness

- **Plan:** [PHASE5_NEXT_DESIGN_PLAN.md](docs/PHASE5_NEXT_DESIGN_PLAN.md). The review found that the frozen P1 cube was the weakest compression design (52 N/g), that the P2 ranking depends on the venue drop height, and that the experimental plan was stale.
- **WS-B P1 redesign (simulation done, G1 pending):** [PHASE5_P1_SWEEP_RESULTS.md](docs/PHASE5_P1_SWEEP_RESULTS.md).
  - The diagnosis was bending of the lower corner columns.
  - The z-graded threshold on the frozen density field (same architecture) gives **`P1-TD-012`** at 147.4 g: NL peak 27.6–29.3 kN (mesh-converged), with conservative Z-interlayer onset at about 18 kN, i.e. **123–193 N/g (solid FEA, uncalibrated)**.
  - Needs a ≥ 50 kN UTM.
- **WS-C P2 height-cap re-rank (simulation done):** [PHASE5_P2_HEIGHT_CAP_RESULTS.md](docs/PHASE5_P2_HEIGHT_CAP_RESULTS.md).
  - Two new exact-CAD-verified TOPO_DUAL cages: **`P2-LT-03`** (41.6 g, PA11 SLS), best for a venue cap of 16 ft or less, and **`P2-LT-02`** (53.5 g, PA11 SLS), best for 18–20 ft (0.180 ft/g at 20 ft). `P2_TOPO_DUAL_SERP_FINAL` stays best at 22 ft or more.
  - AEGIS_V2 is dropped as the backup pair: it would force P1 off TOPO_DUAL and it fails the −15 % audit at 18 ft. The AEGIS reproducibility control matched the frozen leaderboard.
  - If there's no venue answer by G2, order LT-02 + SERP_FINAL.
- **Docs corrected:** [FINAL_EXPERIMENTAL_PLAN.md](docs/FINAL_EXPERIMENTAL_PLAN.md) Stage B/C now use the reconciled loads and masses.
- **Organizer questions:** drafted in [ORGANIZER_QUESTIONS_DRAFT.md](docs/ORGANIZER_QUESTIONS_DRAFT.md), not yet sent.
- **Open:**
  - user actions: registration, organizer answers (Stage 2 load cap, venue height, egg supply), UTM booking, vendor quotes
  - PA11 (P2) vs PA12 (P1) material question (organizer Q8)
  - WS-D egg calibration
  - regenerating the manufacturing package for P1-TD-012

## 2c. Stage 1 Report Draft & P1 FEA Correction (2027-01-01)

- **P1 FEA bug:** `scripts/p1_topo_dual_sweep.py` and `scripts/audit_cad_fea_reconciliation.py` passed a quarter grid that the solver sampled as a full cube, so the solved shape was not the candidate (voxel IoU 0.35 for P1-TD-012). **All earlier TOPO_DUAL P1 FEA loads are superseded**, including 3,739 N for the frozen cube and 18–28 kN / 123–193 N/g for P1-TD-012 in section 2b.
- **Corrected solid FEA (uncalibrated):** `scripts/p1_topo_dual_sweep_corrected.py` -> `optimization/p1_topo_dual_sweep_corrected.jsonl`.
  - P1-TD-012: NL collapse 17.0–17.8 kN (115–121 N/g, three meshes); lowest Z-interlayer onset 12.7 kN (86 N/g, not mesh-converged).
  - Frozen cube: about 2.6 kN (37 N/g). P1-TD-013: 20.2 kN (130 N/g, one mesh only) and is now the sweep leader.
- **Stage 1 draft:** `docs/stage1_report/` (3 pages, built on P1-TD-012 and P2-LT-02).
- **Open risk, REQ-A01:** P1 is a column frame between plates; the P2 cage is a geodesic strut sphere that only takes its strut diameters from the P1 density field. Confirm with the organizers or redesign P2.
- **Open gap, P2 cushion:** the tensegrity cushion CAD (outer radius 43 mm) does not reach the P2-LT-02 inner ring (69.4 mm); minimum gap 21.5 mm. The drop simulation assumes a connection. Design the mount and re-verify before ordering.
- **P2 drop heights overstated:** the explicit drop model has no strut-to-egg contact. `scripts/p2_egg_strut_clearance.py` shows that for P2-LT-02 with a 50 g egg, struts stay clear in all six directions only up to **14 ft (0.135 ft/g)**, not 18 ft. Other egg masses and the other P2 cages are unchecked and may have the same problem.
- **Design data for both prototypes:** `docs/design_data/DESIGN_DATA.md` (export: `scripts/export_stage1_design_data.py`).
- **FDM cube (user request: print on the institute FDM printer):** `PARETO-150G-BCCZ` in PLA, print files and guide in `docs/fdm_cube/`. Exact-STL PLA FEA (`scripts/p1_fdm_cube_fea.py`): collapse 20.0–23.5 kN, lowest layer-crack onset 10.7 kN; not mesh-converged, uncalibrated. Stage 1 draft rewritten around this cube and the PETG strap cage; the cage is now sized to a 6.9% stretch limit from one published study; spool test bars still come before the cage print.
- **FDM egg cage filament (superseded, coarse strut mesh; PLA also passes 4 ft in the redesigned cage):** PETG chosen over PLA from simulation (`docs/fdm_cube/EGG_CAGE_PLA_VS_PETG.md`). On the same 242 mm cube-lattice cage, PLA struts pass their typical breaking strain at 4 ft; PETG struts do not up to 8 ft. Best is only 0.061 ft/g, under half of P2-LT-02, so the lattice needs redesign before CAD release.
- **Filament test bars:** flat and upright plates, guide and results sheet in `docs/test_bars/` (`cad/test_bars.py`). Cage gate: lowest flat and upright bar at least 6.9% stretch (PETG) or 3.5% (PLA). Cube planning load scales down if upright PLA is below 30 MPa. Not printed yet.
- **PETG strap cage (A1-printable P2), redesigned 2027-01-02:** the first version's 8 ft pass was a mesh artefact (15 mm beam elements; refined stretch reaches 32% at 4 ft and 44% at 8 ft). Replacement in `docs/petg_cage/`: 178 mm, 120 struts of 3.8-5.2 mm, 103.9 g + egg = 153.9 g, passes 4 ft in 12/12 directions with at most 4.9% stretch (limit 6.9%, mesh-steady), 0.026 ft/g. Fails 6 ft (1/12). Open: layer splitting (peak stress above 32 MPa), TPU +25% gives 84.6% egg survival, no physical test. Earlier P2 cages, including P2-LT-02, have not had this strut mesh check.

## 3. Next Physical Action

Proceed to physical fabrication and Gate 1–3 testing per [FINAL_EXPERIMENTAL_PLAN.md](docs/FINAL_EXPERIMENTAL_PLAN.md). All computational values await empirical coupon calibration, `15 s` UTM holds, and drop-tower confirmation.
