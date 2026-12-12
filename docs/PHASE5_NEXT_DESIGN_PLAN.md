# ICAMC 2027 — Phase 5 Next Design Plan (Post-Freeze → Competition-Ready)

**Written:** 2026-12-13 · **Inputs:** [PROJECT_STATUS.md](../PROJECT_STATUS.md), [FINAL_DESIGN_FREEZE.md](FINAL_DESIGN_FREEZE.md), [CAD_FEA_RECONCILIATION_REPORT.md](CAD_FEA_RECONCILIATION_REPORT.md), [FINAL_EXPERIMENTAL_PLAN.md](FINAL_EXPERIMENTAL_PLAN.md), [VERIFIED_FINAL_LEADERBOARD.csv](../optimization/VERIFIED_FINAL_LEADERBOARD.csv), [ICAMC_2027_RULE_MATRIX.md](../rules/ICAMC_2027_RULE_MATRIX.md), [QUOTE_BOM_SUMMARY.csv](../PRINTING_QUOTATION_PACKAGE/QUOTE_BOM_SUMMARY.csv)

> **Data class:** All numbers below come from existing **uncalibrated simulation**, or from arithmetic on those numbers. No physical measurement exists yet: `EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv` is still empty.

---

## 0. Where We Stand (One Paragraph)

The P2 egg-drop cage is optimized and frozen (`P2_TOPO_DUAL_SERP_FINAL`, predicted 24 ft at 115.59 g → 0.2076 ft/g with a 50 g egg). Manufacturing files are vendor-ready. **But three things in the freeze weaken the competition plan**, and they must be dealt with before the MJF order is placed. There are **33 days to Stage 1** and **43 days to the Stage 2 video**.

## 1. Critical Findings From the Review

### F1 — The primary P1 cube is our *weakest* compression design (Stage 2 = 50 marks, 35 for load/mass)

| P1 candidate | Mass (g) | Load figure (N) | Load type | N/g |
| :--- | ---: | ---: | :--- | ---: |
| `P1_TOPO_DUAL_PA12` (frozen primary) | 71.36 | 3,738.8 | NL `C3D8I` peak | **52.4** |
| `PARETO-150G-BCCZ` (PLA) | 132.75 | 14,219 | audited 15 s | **107.1** |
| `P1_PAIR_AEGIS_V2` | 92.70 | 13,023 (P99 lin) / **779 beam onset** | linear only | 8.4–140 (unresolved) |

The pairing was ranked on P2 score alone. Stage 2 load/mass decides whether we reach the **top-10 finals** at all. Getting to the final comes first. P2 score only counts after that.

### F2 — The P2 ranking assumes the venue can drop from ≥ 22 ft

The SERP cage beats the lighter `AEGIS_V2` only if rounds actually go past ~20 ft. At a 50 g egg:

| Venue max height | SERP (115.59 g) | AEGIS_V2 (97.26 g, survives 18 ft) | Winner |
| :--- | ---: | ---: | :--- |
| 16 ft | 0.138 | **0.165** | AEGIS_V2 |
| 18 ft | 0.156 | **0.185** | AEGIS_V2 |
| 20 ft | 0.173 | 0.185 | AEGIS_V2 |
| 22 ft | **0.190** | 0.185 | SERP |
| 24 ft | **0.208** | 0.185 | SERP |

Starting at 4 ft and climbing 2 ft per round, 24 ft is **11 rounds**. Every round risks the egg, and we have only 2 cages. A two-storey drop point is usually ~20 ft. **Venue height is the most important unknown in the P2 objective.** With a height cap, the objective changes from *maximize H/m* to *minimize mass subject to surviving H_cap*.

### F3 — The experimental plan is stale and would destroy the primary cube

[FINAL_EXPERIMENTAL_PLAN.md](FINAL_EXPERIMENTAL_PLAN.md) Stage B still lists the pre-reconciliation values for `P1_TOPO_DUAL_PA12`: hold steps of 4,000 → 10,000 N, `K = 6,035.8 N/mm` and `P99 = 10,395.9 N`. The reconciled NL peak is **3,738.8 N**, so the **first** step already exceeds failure. Stage C also still lists pre-fix cage masses (45.65 g, 50.96 g, 35.24 g) instead of 56.40 g, 61.53 g and 41.66 g.

### F4 — Smaller issues
- The egg fracture model (Weibull/Reissner) has never been calibrated against real eggs. All the "97–99 % MC" survival figures depend on it. Real eggs are cheap and testable **this week**.
- "HIGH" confidence labels in the leaderboard mean *numerically converged*, not *validated*. Relabel them as `NUMERICAL-HIGH / UNVALIDATED` in the Stage 1 report so judges don't read them as test results.
- The P2 cage is ~293 mm across. Check that an industrial MJF bed (HP 5200: 380 × 284 × 380 mm) fits it in the chosen orientation, and get a price for it before assuming it.
- Housekeeping: `CLAUDE.md` / `PROJECT_STATUS.md` point to `C:\Users\LOKIKENDE\...`, which doesn't exist on this machine (micromamba is installed here). The `OC_ROOT` portability fix in `simulations/impact/openradioss_impact.py` is still uncommitted.

---

## 2. Phase 5 Workstreams

### WS-A · Rules & Organizer Lock-Down (Days 0–3, blocks WS-C/WS-D objectives)
1. **User action:** confirm eligibility, then **register now** rather than on Jan 1. The full brief and Stage 1 template only arrive *after* verification.
2. Send the 9 Category-D questions from the rule matrix. Add three new ones, and put these three first:
   - **Q10:** What is the maximum drop height available at the venue? Is there a round limit?
   - **Q11:** Who supplies the egg, the team or the organizers? Is it weighed? (A 40 g egg scores ~19 % higher than a 60 g egg.)
   - **Q2 (existing):** What load apparatus and maximum load apply to Stage 2? If the realistic maximum is ~100–300 kg dead weight, the P1 objective becomes *lightest cube that survives the maximum available load*, not peak N/g.
3. Re-read the full brief against [ICAMC_2027_RULE_MATRIX.md](../rules/ICAMC_2027_RULE_MATRIX.md) and update every "assumption" row.

### WS-B · P1 Compression Redesign Inside the Same Architecture (Days 1–8) — **highest design priority**
Goal: raise P1 from 52 N/g to ≥ 100 N/g **without changing the `TOPO_DUAL` load-bearing topology** (REQ-A01).
1. **Diagnose:** write `scripts/p1_topo_dual_failure_map.py`, which reads the existing `C3D8I` result and prints compact JSON naming the first-buckling struts and the peak plastic-strain regions. Is the failure mode strut Euler buckling, node yield, or Z-interlayer tension?
2. **Sweep the P1-only knobs that keep the architecture:** outer strut diameter, node fillet radius, a graded diameter (thicker in the load path, thinner at the cavity), and plate-contact face density. Record each run as `P1-TD-xxx` in `optimization/p1_topo_dual_sweep.jsonl`, including failures.
3. **Make the objective rules-aware:**
   - If the maximum Stage 2 load is unknown or high, maximize the `NL_peak / mass` ratio.
   - If the maximum load is capped at `L_max`, minimize mass subject to `NL_peak ≥ 1.3 × L_max`, egg-cavity intrusion `≤ 1.0 mm`, and a 15 s creep allowance.
4. **Run the AEGIS_V2 P1 NL `C3D8I`** to settle the 779 N vs 13 kN ambiguity. If it beats the redesigned TOPO_DUAL on N/g, the pairing decision has to be reopened (see Gate G1).
5. **Gate G1 (Day 8):** freeze the P1 geometry using `max(N/g)` across the architectures where P2 stays competitive (F2 table).

### WS-C · P2 Venue-Aware Re-Ranking (Days 1–6, parallel with WS-B)
1. Add `--height-cap` to `optimization/official_scoring.py` and the leaderboard script, so each candidate is scored as `min(H_survive, H_cap) / m`.
2. Re-rank `VERIFIED_FINAL_LEADERBOARD.csv` for `H_cap ∈ {12, 14, 16, 18, 20, 22, 24}` ft. Publish a crossover table like the one in F2.
3. Run a **light-cage Optuna branch** with objective `min mass s.t. survive H_cap` at 16 and 18 ft. Use the same Optuna DB, a new study name and `--n-jobs 2`. This produces a ready answer for whichever height the organizers confirm.
4. **Strategy-score each round:** compute the expected score from round-by-round survival probability. One cage must survive many cumulative drops if Q6 says no swapping. Drop-2 MC data already exists for this.

### WS-D · Fast Physical Calibration Before the MJF Order (Days 0–10, cheap and local)
None of this needs the vendor:
1. **Egg calibration (C7, new):** test ~30 store eggs, binned by mass. Measure quasi-static crush between flat plates and with a 43 × 57 mm cradle indenter, plus a small-drop ladder onto TPU. Fit the Weibull scale and modulus in `simulations/eggshell_model.py`, then re-run the top-5 verification.
2. **TPU cushions:** desktop-print the serpentine and tensegrity cushions now and run C6 tests (lock-up stroke, plateau force, hysteresis).
3. **FDM proxy cages:** print a PLA/PETG copy of the P2 cage (scaled if the bed is too small) to commission the drop rig, release mechanism, high-speed camera and dummy-egg accelerometer. This tests the rig before risking ₹-expensive MJF parts.
4. **Stage 2 rig build:** build a guided dead-weight frame (or book UTM time) that can hold ≥ 1.3× the target load for 15 s on camera. Do a practice video run with the PLA `OCT-BASE-001`.

### WS-E · Manufacturing Order (Gate G2, ~Day 9 → parts by ~Day 20)
1. Correct [FINAL_EXPERIMENTAL_PLAN.md](FINAL_EXPERIMENTAL_PLAN.md) Stage B/C to the reconciled loads and masses. The P1 hold ladder becomes ≈ 1,000 → 2,000 → 2,800 → 3,300 N, or whatever the redesigned peak supports.
2. Regenerate the P1 STL from the G1 design. Keep the P2 STL as frozen unless WS-C changes the pick. Update `QUOTE_BOM_SUMMARY.csv` and send the RFQ to **2 vendors**. Confirm the build-volume fit for the 293 mm cage and the lead time.
3. Order quantities: **P1 × 3** (1 calibration, 1 video, 1 spare), **P2 × 3** (2 competition, 1 drop-calibration), and witness coupons C1/C2/C5 in the same build.

### WS-F · Stage 1 Report (Draft by Day 25, submit by Jan 15)
3 pages, scored on rigour (10), DfAM (10) and presentation (5):
- **Page 1:** the shared architecture, why it suits both load cases, and the rule-compliance table.
- **Page 2:** P1 analytics + FEA (stiffness, buckling, cavity intrusion), any coupon or egg data available, and validation against published benchmarks.
- **Page 3:** DfAM (MJF orientation, powder drainage, strut minimums, mass parity CAD → part) and the P2 egg-drop strategy.
- Label every number as **analytical / FEA / measured**, per CLAUDE.md integrity rule 5.

### WS-G · Stage 2 Video & Post-Finalist Drop Campaign
- **Jan 15–24:** real-egg compression on the MJF P1 with the corrected hold ladder: one rehearsal, then a single-take record video, then crack the egg into a beaker.
- **Jan 27 → Feb 20 (if finalist):** run the Gate 2/3 drop campaign with MJF P2s. Lock the final egg-height strategy to the venue cap, and swap only the TPU insert if G-levels come in high.

---

## 3. Timeline & Gates

| Date | Milestone | Gate / Decision |
| :--- | :--- | :--- |
| Dec 13–16 | Register; organizer Q10/Q11/Q2 sent; stale plan corrected; housekeeping commit | — |
| Dec 14–21 | WS-B P1 diagnosis + sweep; WS-C height-cap re-rank; WS-D egg + TPU tests | — |
| **Dec 21** | **G1: P1 geometry + pairing freeze** | N/g target ≥ 100 met? Is the pairing still TOPO_DUAL? |
| **Dec 22** | **G2: RFQ sent / MJF order placed** | Vendor fits the 293 mm cage; lead time ≤ 12 days |
| Jan 1 | Registration hard deadline (target: already done) | — |
| ~Jan 3–6 | Parts arrive; coupons + P1 calibration specimen tested | **G3:** measured K and peak within ±20 % of FEA, else recalibrate |
| Jan 7–12 | Stage 1 report finalized with first measured data | — |
| **Jan 15** | **Stage 1 submitted** | — |
| Jan 16–24 | Stage 2 rehearsal + record | **G4:** clean 15 s hold at the claimed load with the egg intact |
| **Jan 25** | **Stage 2 submitted** | — |
| Jan 27 → Feb 24 | Drop campaign → competition lock-in | **G5:** 3/3 real-egg drops at the strategy height |

**Schedule risk:** the MJF lead time is the critical path. If no vendor can deliver by ~Jan 8, the fallback is an FDM P1 in PA-CF or PETG for the Stage 2 video. The same-architecture rule still holds, but this must be confirmed with Q7.

---

## 4. Definition of Done for Phase 5
- [ ] Organizer answers logged in the rule matrix (Q2, Q6, Q7, Q10, Q11 at minimum)
- [ ] P1 redesign recorded in a sweep log with ≥ 100 N/g NL (or a documented reason why not)
- [ ] Height-capped leaderboard and final P2 pick justified against the venue cap
- [ ] Egg model recalibrated from ≥ 30 real-egg tests
- [ ] Corrected experimental plan; MJF parts ordered and received
- [ ] Stage 1 report and Stage 2 video submitted on time
- [ ] `PROJECT_STATUS.md` updated after each gate
