# Phase 5 WS-B — P1 TOPO_DUAL Compression Redesign: Diagnosis & Sweep Results

**Date:** 2026-12-13 · **Scripts:** [p1_topo_dual_failure_map.py](../scripts/p1_topo_dual_failure_map.py), [p1_topo_dual_sweep.py](../scripts/p1_topo_dual_sweep.py) · **Raw log:** [p1_topo_dual_sweep.jsonl](../optimization/p1_topo_dual_sweep.jsonl) · **Plan:** [PHASE5_NEXT_DESIGN_PLAN.md](PHASE5_NEXT_DESIGN_PLAN.md)

> **Data class: SOLID FEA ONLY.** These are quarter-symmetry voxel `C3D8I` linear + `NLGEOM`/`*PLASTIC` CalculiX results with an elastic-perfectly-plastic model using **uncalibrated PA12_MJF datasheet values** (`E_z = 1,700 MPa`, `σ_y,c = 50 MPa`, `σ_t,Z = 46 MPa`). The model has no fracture, no creep during the 15 s hold, no egg contact, and no measured print dimensions. Nothing here is a physical load claim.

## 1. Why the frozen cube was weak (diagnosis)

Post-processing of the existing `P1_TOPO_DUAL_PA12` NL run ([p1_failure_map.json](../simulations/p1_redesign/p1_failure_map.json)):
- **99 %** of the yielded material sits in the **lower corner columns** (z ≈ 10–30 mm), and they drift up to **6.2 mm** sideways at 4 mm stroke. The failure is bending/buckling. The cavity ring and the webs are barely loaded.
- The peak load is only **0.60 ×** the yield load of the weakest horizontal slice. The cross-sectional area varies strongly with height (CoV 0.47), so material is mis-distributed rather than insufficient.
- The old 1.25 mm mesh put only about 1.6 elements across a 2 mm feature. Refining to 1.0 mm raised the baseline peak by **17 %** (3,739 → 4,358 N), so the frozen number is under-resolved.

## 2. Design levers (architecture preserved)

Every candidate reuses the **frozen SIMP density field** (`optimization/_topo_dual_cache.json`), the same field the P2 `TOPO_DUAL` cage is projected from. Only the iso-surface threshold changes, which thickens or thins the same members. REQ-A01 (same architecture) and the P2 pairing are untouched.
- **Uniform density (`vf`):** this saturates at 128.9 g, because `build_topo_dual_solids` clips the threshold at 0.25.
- **Z-graded threshold (`min_layer_fill_ratio`, new opt-in argument):** any layer whose fill is below `ratio × median` gets a locally lower threshold. This thickens the necked low-z corner columns. The default `None` keeps the frozen behaviour.

## 3. Results

| ID | vf | graded ratio | Mass (g) | K (N/mm) | NL peak (N) | Z-interlayer onset (N, linear) | N/g (NL peak) | Notes |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| P1-TD-000 | 0.095 | — | 71.36 | 3,138 | 3,739 | 3,179 | 52.4 | frozen repro, 1.25 mm |
| P1-TD-001 | 0.095 | — | 71.36 | 3,418 | 4,358 | 6,203 | 61.1 | frozen, 1.0 mm |
| P1-TD-020 | 0.095 | 1.0 | 72.88 | 3,690 | 4,767 | 6,810 | 65.4 | |
| P1-TD-010 | 0.13 | — | 102.71 | 6,503 | 9,068 | 10,827 | 88.3 | |
| P1-TD-021 | 0.13 | 1.0 | 106.78 | 7,304 | 10,923 | 14,316 | 102.3 | |
| P1-TD-023 | 0.13 | 1.25 | 117.47 | 9,179 | 15,926 | 21,113 | 135.6 | |
| P1-TD-011 | 0.17 | — | 128.88 | 9,431 | 14,829 | 15,810 | 115.1 | |
| P1-TD-022 | 0.17 | 1.0 | 137.11 | 11,310 | 21,340 | 24,101 | 155.6 | |
| **P1-TD-012** | 0.17 | 1.25 | **147.41** | 13,378 | **28,437** | 29,923 | **192.9** | **leader** |
| P1-TD-013 | 0.17 | 1.5 | 154.84 | 14,500 | 29,678* | 22,989 | 191.7 | *peak at end of stroke; Z-onset below peak → not preferred |

All candidates pass the rule checks: watertight, single body, ≤ 100 mm, < 200 g, > 50 mm sphere, egg fits, and minimum feature size. Predicted cavity intrusion is 0.0 mm. Specific strength rises with density, as expected for a bending-dominated structure moving toward stretch/yield governance.

### Mesh convergence of P1-TD-012

| Run | Pitch | Element | Hex (¼) | K (N/mm) | NL peak (N) | Z-interlayer onset (N) |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: |
| P1-TD-012A | 1.25 | C3D8I | 20,481 | 13,381 | 27,585 | 18,985 |
| P1-TD-012 | 1.00 | C3D8I | 41,405 | 13,378 | 28,437 | 29,923 |
| P1-TD-012B | 0.85 | C3D8 | 68,285 | 13,639 | 29,272 | 18,100 |

- **Stiffness and NL plastic peak are converged** (±2 % and ±3 %).
- **The Z-interlayer tension onset is not converged.** It comes from a local maximum-principal-stress hot spot, and 2 of 3 meshes give **18–19 kN**. Treat **~18 kN as the conservative governing limit** until coupon C1 Z-tension data and a physical test exist.

## 4. Recommendation for Gate G1

- **Primary P1 candidate: `P1-TD-012`** (147.4 g CAD).
  - Conservative predicted capacity is **~18 kN (≈ 123 N/g)**, governed by Z-interlayer tension.
  - The plastic-collapse ceiling is **~28 kN (≈ 193 N/g)**.
  - Either figure is **2.3–3.7 ×** the frozen cube's 52 N/g.
- **If the organizers cap the Stage 2 load** (dead weights, limited rig), choose the lightest candidate whose conservative capacity is ≥ 1.3 × the cap. For example, P1-TD-021 at 107 g for a cap of about 8 kN.
- **Test-rig consequence:** P1-TD-012 needs a **≥ 50 kN (5 t) UTM**. The proposed claim ladder is `4 → 8 → 12 → 15 kN` with 15 s holds (see the corrected [FINAL_EXPERIMENTAL_PLAN.md](FINAL_EXPERIMENTAL_PLAN.md)).
- **Before the MJF order:**
  - regenerate the STL, STEP and 3MF for P1-TD-012
  - re-run the DfAM checks: powder drainage of the thickened low-z columns, and the plug fit
  - add Z-oriented C1 tensile coupons to the same build. The Z-interlayer strength is now the governing unknown.
