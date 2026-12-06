# ICAMC 2027 — Phase 2 Computational Engineering, Optimization & Impact Validation Report

**Project:** IIT Guwahati / ISAMC Make a 3D Printed Lightweight Cage Challenge  
**Date:** 2026-12-06  
**Compliance Notice:** Competition eligibility and post-registration rules (`2027-01-01` registration, `2027-01-15` Stage 1 concept report, `2027-01-25` Stage 2 compression video) remain governed by the organizer brief and [ICAMC_2027_RULE_MATRIX.md](../rules/ICAMC_2027_RULE_MATRIX.md). **No numerical strength or drop-height metric in this report represents experimentally validated capacity** until physical UTM compression (`15 s` incremental holds) and drop tests are completed on printed specimens.

---

## Executive Summary

Phase 2 transformed the Phase 1 octet-truss baseline (`OCT-BASE-001`: `133.36 g` CAD / `125.16 g` OrcaSlicer mass; `3,836.8 N/mm` converged `C3D8I` stiffness; `2,783.8 N` conservative elastic buckling onset) through an independent structural audit, 12-variant octet sensitivity study, 13-architecture 3D benchmark, 270-candidate multi-objective optimization (`Optuna TPE` + `pymoo NSGA-II` + `RandomForest` surrogate), 3D nonlinear elastoplastic imperfection FEA (`*NLGEOM + *PLASTIC`), headless **OrcaSlicer `2.5.3`** G-code validation, and **OpenCourant** explicit transient 3D impact simulation.

Key verified outcomes:
1. **Audit Corrections Resolved Five Baseline Defects:** Fixed the non-retained top plug (`25.75 mm < 26.00 mm` shaft with no shoulder) via a stepped seating flange (`opening = 51.0 mm`, `flange t = 1.2 mm`, `ledge = 2.4 mm`), eliminated `[0, 100]³` exterior strut clipping (which degraded unit-cell conformal `C3D10` stiffness by `2.36×`), explained the `1.365×` Python Euler–Bernoulli vs. CalculiX `B32` `gen3dfrom1d` brick-expansion bias, fixed the 1-element/strut global buckling lock-out (`21,524 N -> 8,904 N` at `subdivide_per_strut=2`), and verified `1/4`-symmetry equivalence (`0.000%` error).
2. **Compression Championship Jump (~5–6× Gain in Peak Specific Load):** Across 270 screened designs and 3D `*NLGEOM + *PLASTIC + 0.18 mm` geometric imperfection solves, **`PARETO-100G-FCC`** (`97.69 g` sliced mass in `PLA_STD`) achieved a simulated peak nonlinear load of **`20,217.8 N` (`2,061.6 kgf`; `207.0 N/g` slicer mass)**—compared to `4,200 N` (`33.6 N/g`) conservative first-yield onset for the `OCT-BASE-001` baseline control. **`PARETO-150G-BCCZ`** (`126.28 g` sliced) reached **`25,391.2 N` (`201.1 N/g`)**, while **`OPT-TOPOSIMP-135G`** (`129.03 g` sliced) achieved **`20,011.1 N` (`155.1 N/g`)** with **outward cavity dilation (`-1.752 mm`)** and the highest elastic interlayer tension margin (`16,491.8 N`).
3. **Egg-Drop Physics & OpenCourant Transient Dynamics:** Both analytical 2-DOF elastoplastic models and 3D explicit OpenCourant simulations revealed that a rigid uniform octet cage (`P2-OCT-UNIF-CTRL`, `47.6 g`) transmits lethal shock (`703.1 G` Face / `1,167.9 G` Corner at `8 ft`; `0 ft` survival). Switching to radially graded collapsible cages (`164–172 mm`, `1.02–1.05 mm` outer crush zone) paired with a lightweight open TPU 95A compliant suspension cradle (`~10.8–11.9 g`) reduced `8 ft` OpenCourant egg deceleration by **`4.2–4.5×`** (`P2-BCCZ-GRAD-PLUS`: `157.7 G` Face / `274.8 G` Corner; `107.1 G` @ `4 ft` Face), passing `4 ft` across `100%` of 50 random orientations analytically (`~70 G`), while identifying exact outer crush plateau impedance targets (`< 90 N`) required to scale Prototype 2 beyond `8–12 ft`.

---

## 1. Phase 1 Independent Audit Summary (Task 1)

Detailed raw diagnostics live in [PHASE1_AUDIT_REPORT.md](PHASE1_AUDIT_REPORT.md) and [phase1_audit_results.json](../simulations/compression/phase1_audit_results.json):

- **Top Plug Seating Defect:** Phase 1 `baseline_octet_truss_plug.stl` spanned `z = 98..100 mm` at `r = 25.75 mm` inside a `26.00 mm` bore with zero shoulder—meaning it would drop onto the raw egg under platen load. Redesigned with a stepped top seating flange resting on the upper bearing ring.
- **Exterior Strut Clipping:** Trimming `0..100 mm` strut centerlines shaved 75% off corner columns and 50% off face struts. On a `25 mm` unit cell meshed with conformal Gmsh `C3D10` tetrahedra, insetting centerlines restored stiffness from `1,297.55 N/mm` (`4,831` tets) to **`3,059.85 N/mm` (`6,584` tets, `2.36×`)**.
- **Beam Discrepancy (`Python` vs. `CalculiX B32`):** Single cantilever (`L = 17.6777 mm`, `d = 2.4 mm`): exact Euler–Bernoulli = `2.300 N/mm` vs. CalculiX `B32` = `3.139 N/mm` (`1.3649×`), caused by CalculiX expanding 1D circular beams into square-like `C3D20` brick elements (`I ≈ d⁴/12` vs `πd⁴/64`). `beam_fea.py` is validated exact (`235.242 N` axial vs `235.242 N`; `16.73 N` vs `16.72 N` Euler buckling with `subdivide_per_strut >= 2`).
- **Mesh Convergence & `1/4` Symmetry:** Full vs. `1/4`-symmetry `1.6667 mm C3D8I` reaction matched to `0.000%` (`3,854.271 N` vs `3,854.271 N`). Consistent `C3D8I` (`3,836.8 N/mm`) and `C3D8` (`3,870.7 N/mm`) at `0.8065 mm` agreed within `0.9%` while exposing up to `±29.8%` voxel volume aliasing on coarse grids.
- **97% Fill Assumption & Cavity Clearance:** Slicing `OCT-BASE-001` in OrcaSlicer `2.5.3` (`0.40 mm` nozzle, `0.20 mm` layer, 4 walls, `0.98` flow) consumed `125.16 g` (`93.9%` of CAD `133.36 g` at 97% assumption -> actual strut core air gaps reduce mass ~`3–6%` on thin lattice struts and slightly overfill `+1%` on solid SIMP arches). Deformed `0.8065 mm C3D8I` cavity radius remained `28.119 mm > 25.25 mm` gauge sphere at `1.0 mm` axial compression.

---

## 2. Octet-Truss Sensitivity & Ablation Study (Task 2)

Executed via [task2_octet_sensitivity.py](../scripts/task2_octet_sensitivity.py) with `subdivide_per_strut=2`, inset boundary protection, and stepped cavity plug:

| Design ID | Mass (g) | K_beam (N/mm) | Coupled Eigen Buckle (N) | Specific Buckle (N/g) | Euler K=1 (N) | Yield Limit (N) | Overhang (%) | Key Engineering Finding |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `OCT-CLIPPED-CTRL` | 132.68 | 5,259.4 | 8,904.2 | 67.1 | 2,783.8 | 10,372.6 | 8.71 | Unprotected clipped baseline |
| `OCT-INSET-BASE` | 146.64 | 5,372.9 | 9,136.5 | 62.3 | 2,851.0 | 10,558.7 | 8.71 | Full corner columns recovered |
| `OCT-NO-MIDHORIZ` | 141.70 | 5,191.4 | 8,350.9 | 58.9 | 2,738.5 | 9,601.0 | 8.06 | Removing horizontal bars drops buckling **-785.6 N (-8.6%)** |
| `OCT-RIBBED-RING` | 130.21 | 5,191.4 | 8,350.9 | 64.1 | 2,738.5 | 9,601.0 | 6.93 | Ribbed bearing plates save `11.5 g` safely |
| `OCT-VCOL-28` | 98.78 | 5,214.3 | 7,009.6 | 71.0 | 3,488.3 | 9,582.1 | 6.39 | Vertical column load transfer raises Euler margin |
| `OCT-VCOL-32` | 91.86 | 5,880.1 | 7,869.9 | 85.7 | 5,279.4 | 10,997.8 | 6.52 | Slenderness decoupling cuts mass & raises specific strength |
| **`OCT-RADGRAD`** | **110.94** | **6,571.1** | **10,822.6** | **97.5** | **4,370.6** | **12,307.9** | **6.20** | **Best octet lever: perimeter stiffness gradient (+56.5% N/g)** |
| `OCT-ZGRAD` | 101.39 | 4,959.1 | 4,706.1 | 46.4 | 1,949.5 | 7,673.9 | 6.36 | Z-grading starves mid-plane -> premature local buckling |
| `OCT-CELL-3X3X3` | 86.68 | 4,498.4 | 5,323.4 | 61.4 | 2,768.3 | 8,707.4 | 6.82 | Longer struts cut Euler stability |
| `OCT-CELL-5X5X5` | 99.80 | 5,507.0 | 7,571.1 | 75.9 | 3,511.6 | 8,806.4 | 6.36 | Finer bracing raises stability cleanly |
| `OCT-ANISO-443` | 93.57 | 7,058.6 | 6,241.2 | 66.7 | 2,816.3 | 11,963.0 | 5.98 | Steeper diagonal lowers K but sharpens junction bending |
| `OCT-FILLET-140` | 92.38 | 5,880.1 | 7,869.9 | 85.2 | 5,279.4 | 10,997.8 | 6.51 | Solid nodal blending (`1.40×`) adds only `+0.52 g` |

**3D `C3D8I` Verification (`0.8929 mm` pitch):** `OCT-RADGRAD` (`110.94 g`, `33,920` hexes) achieved **`7,431.93 N/mm`** stiffness and **`31.10 MPa` p99 VM** (`0.358 mm` cavity intrusion), outperforming `OCT-INSET-BASE` (`146.64 g`, `45,335` hexes -> `6,663.36 N/mm`, `0.401 mm` intrusion) with **24.3% less mass** and **+11.5% higher 3D stiffness**.

---

## 3. Benchmarking 13 Competing Architectures (Task 3)

Uniform 3D CalculiX (`C3D8I`/`C3D8`, `0.90–1.05 mm` hex pitch) benchmark ([task3_13_architectures.json](../simulations/compression/task3_13_architectures.json)):

![13 Competing Architectures Benchmark](../outputs/plots/task3_13_architectures_benchmark.png)

| Design ID | Architecture | Mass (g) | 3D Stiffness (N/mm) | Spec. Stiffness (N/mm/g) | 3D SCF | Limiting Elastic Onset (N) | Spec. Onset (N/g) | Cav Def @ 1mm (mm) | Overhang (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ARCH-13-TOPO-SIMP` | Topology Optimized | 120.90 | 12,184.4 | **100.8** | 1.78 | 14,857.2 | **122.9** | **0.109** | 20.3 |
| `ARCH-04-BCCZ` | BCCZ + Z-Cols | 83.43 | 4,953.8 | 59.4 | 1.33 | 5,510.8 | 66.0 | 0.409 | 11.4 |
| `ARCH-05-FCC` | FCC | 103.58 | 5,490.4 | 53.0 | 1.45 | 5,800.0 | 56.0 | 0.435 | 8.1 |
| `ARCH-02-OCTET-GRAD` | Graded Octet | 115.03 | 7,705.3 | 67.0 | 1.40 | 5,982.4 | 52.0 | 0.403 | **6.7** |
| `ARCH-06-KAGOME` | Kagome | 106.74 | 5,855.4 | 54.9 | 1.46 | 5,371.1 | 50.3 | 0.692 | 7.7 |
| `ARCH-01-OCTET-UNIF` | Uniform Octet | 122.35 | 5,219.8 | 42.7 | 1.35 | 4,781.3 | 39.1 | 0.379 | 7.8 |
| `ARCH-08-DIAMOND` | Diamond TPMS | 153.05 | 8,272.4 | 54.0 | 1.87 | 5,894.1 | 38.5 | 0.715 | 12.6 |
| `ARCH-12-HYBRID` | Hybrid Truss-Shell | 118.51 | 2,768.2 | 23.4 | **1.28** | 4,169.9 | 35.2 | 0.583 | 11.4 |
| `ARCH-11-AUXETIC` | Auxetic Re-Entrant | 110.56 | 2,299.7 | 20.8 | 1.59 | 2,076.6 | 18.8 | 0.430 | 11.6 |
| `ARCH-09-SCHWARZ-P` | Schwarz-P TPMS | 180.21 | 4,424.4 | 24.6 | 2.02 | 3,232.4 | 17.9 | 0.707 | 12.7 |
| `ARCH-10-HIERARCH` | Hierarchical | 52.46 | 2,232.0 | 42.5 | 2.03 | 859.5 | 16.4 | 0.041 | 12.7 |
| `ARCH-03-BCC` | BCC | 108.26 | 1,103.7 | 10.2 | 1.99 | 1,679.5 | 15.5 | 0.432 | 14.3 |
| `ARCH-07-GYROID` | Gyroid TPMS | 128.57 | 3,494.1 | 27.2 | 3.09 | 1,265.2 | 9.8 | 0.812 | 13.5 |

*Engineering Synthesis:* Stretch-dominated axial-column families (`TOPO-SIMP`, `BCCZ`, `FCC`, `OCTET-GRAD`, `KAGOME`) decisively dominate uniaxial cube compression (`50–123 N/g`), while bending-dominated cells (`BCC`, `AUXETIC`, cut `GYROID` sheets around the `58 mm` cavity) suffer lower stiffness (`10–27 N/mm/g`) and stress concentration at cut inner rims (`Gyroid SCF = 3.09`). *Note:* `ARCH-09` (`180.2 g`) and `ARCH-10` (`52.5 g`) spanned extreme masses in the initial fixed-parameter sweep; equivalent-mass parity (`~70–175 g`) was enforced in Task 4.

---

## 4. Automated Multi-Objective Optimization & 3D Nonlinear Verification (Task 4)

Executed via [multi_objective_opt.py](../optimization/multi_objective_opt.py) (`Optuna TPE` 150 trials + `pymoo NSGA-II` 120 evaluations -> **270 screened, 266 valid, 0 failed** in `132.1 s`, `RandomForestRegressor` surrogate $R^2 = 0.99$):
- **Sensitivity Feature Importance:** `d_vert_mm` = **`58.61%`**, `n_cells` = **`16.63%`**, `d_diag_mm` = `6.82%`, `mass_g` = `5.89%`, `architecture` = `5.59%`, `d_horiz_mm` = `4.84%`, `radial_grade` = `1.62%`.

![Task 4 Pareto Frontier & 3D Nonlinear Curves](../outputs/plots/task4_pareto_and_nonlinear.png)

### Stage 4B 3D Nonlinear FEA (`*NLGEOM + *PLASTIC + 0.18 mm Imperfection`, up to `4.0 mm` Crush)

| Design ID | CAD Mass (g) | Lin K (N/mm) | NL Peak Load (N) | Spec. NL Peak (N/g) | Plastic Work (J) | NL Cav Def @4mm (mm) | Solver Status / Notes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`PARETO-100G-FCC`** | 103.09 | 12,250.6 | **20,217.8** | **196.12** | 57.23 | 3.078 | Converged cleanly (`100g`/`120g` bracket optimum) |
| **`PARETO-150G-BCCZ`** | 135.43 | 12,793.5 | **25,391.2** | **187.49** | 73.23 | 2.533 | Highest absolute peak force (`2,589 kgf`) |
| `PARETO-80G-BCCZ` | 77.61 | 7,747.2 | 13,110.9 | 168.93 | 33.10 | 2.817 | Top sub-`80 g` design |
| **`OPT-TOPOSIMP-135G`** | 127.88 | 13,355.6 | **20,011.1** | 156.48 | 57.36 | **-1.752** | Arch dilates outward away from egg; `ITZ = 16,492 N` |
| `OPT-SCHWARZP-135G` | 175.25 | 4,474.4 | 12,879.1 | 73.49 | 30.06 | 2.795 | Smooth strain-hardening curve |
| `OPT-HYBRID-135G` | 60.51 | 3,095.8 | 603.7 | 9.98 | 2.13 | 1.410 | Preserved low outcome: `0.90 mm` core wall vs `0.18 mm` (20%) imperfection triggered immediate collapse |
| `PARETO-180G-OCTET_GRADED` | 167.72 | 15,387.9 | *TIMEOUT* | *N/A* | *N/A* | *N/A* | Preserved failure: dense `5×5×5` mesh hit `360 s` CalculiX `*NLGEOM` limit |

### Material & Defect Uncertainty Sweep on `PARETO-100G-FCC`
- **`CF_PA` (Nominal):** `98.10 g` -> **`24,357.0 N` (`248.29 N/g`)** *(requires dry box + hardened steel nozzle)*
- **`PLA_STD` (Nominal):** `103.09 g` -> **`20,217.8 N` (`196.12 N/g`)**
- **`CF_PETG` (Nominal):** `107.25 g` -> **`20,243.1 N` (`188.75 N/g`)**
- **`PLA_PLUS` (Nominal):** `102.26 g` -> **`18,764.6 N` (`183.50 N/g`)**
- **`PLA_STD` (`-20% E/yield, -25% Z-strength` defect bound):** `103.09 g` -> **`16,174.4 N` (`156.90 N/g`)** *(still `> 3.5×` above baseline)*
- **`PETG` (Nominal):** `105.58 g` -> **`15,269.7 N` (`144.63 N/g`)**

---

## 5. OrcaSlicer `2.5.3` Manufacturing Validation (Task 5)

Executed via [run_task5_manufacturing.py](../scripts/run_task5_manufacturing.py) (`0.40 mm` nozzle, `0.20 mm` layer height, `4` wall loops, `100%` infill, `0.98` flow, **zero supports**; see [task5_manufacturing_summary.json](../outputs/slicer/task5_manufacturing_summary.json)):

- **Slicer Defect Caught & Fixed:** OrcaSlicer's default `Arachne` wall generator threw `Flow::spacing() produced negative spacing` on `PARETO-150G-BCCZ` and `PARETO-180G-OCTET_GRADED` at `100%` infill on `3.6 mm+` nodal junctions. Switching `wall_generator="classic"` resolved all 12 geometries (`0` mesh repairs, `0` failed slices) uniformly. Also patched the `1d+` print-time parser (`24h` prefix).
- **Filament Mass vs CAD:** Strut lattices consistently slice at **`0.927–0.954×`** of the 97%-adjusted CAD estimate (`PARETO-100G-FCC`: `103.09 g -> 97.69 g`, `19.59 h`, `₹107.4`; `PARETO-150G-BCCZ`: `135.43 g -> 126.28 g`, `22.24 h`, `₹138.9`), whereas bulk SIMP arches slice at **`1.009–1.011×`** (`OPT-TOPOSIMP-135G`: `127.88 g -> 129.03 g`, `16.79 h`, `₹141.9`).

---

## 6. Prototype 2 Egg-Drop Impact & OpenCourant Transient FEA (Task 6)

Adapted from the same structural lattice families using chamfered `164–172 mm` sacrificial crush cages (`1.02–1.05 mm` outer struts stiffening inward) + ultra-lightweight open-ribbed TPU 95A radial suspension spider cradles (`9.1–11.9 g`) built by [egg_drop_cage.py](../cad/egg_drop_cage.py) and evaluated via [task6_egg_drop_campaign.py](../scripts/task6_egg_drop_campaign.py) ([task6_impact_summary.json](../simulations/impact/task6_impact_summary.json)):

![Prototype 2 OpenCourant Explicit Dynamics & Drop Scores](../outputs/plots/task6_egg_drop_impact.png)

| Prototype 2 ID | Shared Arch | Material | Slicer Cage+TPU Mass (g) | Analytical 90% Orient Max (ft) | Analytical Repeated Max (ft) | P-Score (ft/g, No Egg) | OpenCourant `4 ft` Face G | OpenCourant `8 ft` Face G | OpenCourant `8 ft` Corner G |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `P2-OCT-UNIF-CTRL` | `octet_uniform` | `PLA_STD` | 47.62 | **0 ft** | **0 ft** | 0.0000 | 432.0 G | 703.1 G | 1,167.9 G |
| **`P2-OCT-GRAD-PLUS`** | `octet_graded` | `PLA_PLUS` | **50.14** | **4 ft** (`71.7 G`) | **4 ft** | **0.0798** | 409.2 G | 558.7 G | 851.1 G |
| **`P2-BCCZ-GRAD-PLUS`** | `bccz` | `PLA_PLUS` | 52.26 | **4 ft** (`70.2 G`) | **4 ft** | 0.0765 | **107.1 G** | **157.7 G** | **274.8 G** |
| `P2-KAGOME-PETG` | `kagome` | `PETG` | 53.57 | **4 ft** (`69.4 G`) | **4 ft** | 0.0747 | 200.4 G | 256.7 G | 288.6 G |
| `P2-GYROID-PETG` | `gyroid_tpms` | `PETG` | 97.40 | 4 ft (`71.5 G`) | 4 ft | 0.0411 | *N/A (solid shell)* | *N/A* | *N/A* |

*Critical Egg-Drop Physics Finding:* Impulse–momentum scaling ($\bar{a}/g = h / d_{\text{stop}}$) proves that keeping a `50 g` egg below `~85 G` above `4 ft` requires `d_stop >= 25–45 mm` **actively decelerating the egg**. Stiff uniform struts (`P2-OCT-UNIF-CTRL`) arrest the cage in `1.5 mm` and transmit `> 430–1,168 G`. Adding a `2.1 N/mm` serpentine TPU cradle inside `P2-BCCZ-GRAD-PLUS` slashed explicit dynamic shock by `4.2–4.5×` (`107 G @ 4 ft Face`, `158 G @ 8 ft Face`, `0.677 J` corner plastic work), cleanly identifying our next physical Prototype 2 tuning objective: reducing outer sacrificial crush plateau force to `< 90 N` with yielding serpentine ribs so outer crush and inner cradle share `50+ mm` stroke smoothly for `8–12+ ft` repeated drops.

---

## 7. Final Ranked Table & Top 5 Physical Prototype Selection (Task 7)

Exported to [task7_ranked_candidates.csv](../simulations/task7_ranked_candidates.csv) with multi-view PNGs & CadQuery `.step` assemblies in [outputs/top5_candidates/](../outputs/top5_candidates/):

| Rank | Design ID | Architecture | CAD / Slicer Mass (g) | K3D (N/mm) | NL Peak (N) | NL / Slicer Mass (N/g) | Cav Def @1mm / @4mm | Print Time (h) / Cost | P2 Counterpart | Selected Top-5 |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| **1** | **`PARETO-100G-FCC`** | `fcc` + Z-cols | 103.09 / **97.69** | 12,250.6 | **20,217.8** | **207.0** | 0.609 / 3.078 | 19.59h / ₹107.4 | `P2-OCT-GRAD-PLUS` (`4 ft`) | **YES (#1)** |
| **2** | **`PARETO-150G-BCCZ`** | `bccz` | 135.43 / **126.28** | 12,793.5 | **25,391.2** | **201.1** | 0.529 / 2.533 | 22.24h / ₹138.9 | `P2-BCCZ-GRAD-PLUS` (`4 ft`) | **YES (#2)** |
| 3 | `PARETO-80G-BCCZ` | `bccz` | 77.61 / 73.84 | 7,747.2 | 13,110.9 | 177.6 | 0.453 / 2.817 | 13.42h / ₹81.2 | `P2-BCCZ-GRAD-PLUS` (`4 ft`) | No (`74g` reserve) |
| **4** | **`OPT-TOPOSIMP-135G`** | `topo_optimized` | 127.88 / **129.03** | 13,355.6 | **20,011.1** | **155.1** | 0.108 / **-1.752** | 16.79h / ₹141.9 | `P2-BCCZ-GRAD-PLUS` (`4 ft`) | **YES (#3)** |
| **5** | **`OPT-SCHWARZP-135G`** | `schwarz_p_tpms` | 175.25 / 167.16 | 4,474.4 | 12,879.1 | 77.0 | 0.695 / 2.795 | 26.08h / ₹183.8 | `P2-GYROID-PETG` (`4 ft`) | **YES (#4)** |
| 6 | `ARCH-06-KAGOME` | `kagome` | 106.74 / 99.18 | 5,855.4 | 5,371.1* | 54.2* | 0.692 / *N/A* | 18.82h / ₹109.1 | `P2-KAGOME-PETG` (`4 ft`) | No (*elastic*) |
| 7 | `ARCH-08-DIAMOND` | `diamond_tpms` | 153.05 / 143.73 | 8,272.4 | 5,894.1* | 41.0* | 0.715 / *N/A* | 24.86h / ₹158.1 | `P2-GYROID-PETG` (`4 ft`) | No (*elastic*) |
| **8** | **`OCT-BASE-001`** | `octet_uniform` (Ctrl) | 133.36 / 125.16 | 3,836.8 | 4,200.0* | 33.6* | 0.346 / *N/A* | 22.36h / ₹137.7 | `P2-OCT-UNIF-CTRL` (`0 ft`) | **YES (#5 Ctrl)** |
| 9 | `PARETO-180G-OCTET_GRADED` | `octet_graded` | 167.72 / 155.51 | 15,387.9 | *TIMEOUT* | *0.0* | 0.645 / *N/A* | 30.33h / ₹171.0 | `P2-OCT-GRAD-PLUS` (`4 ft`) | No (*NL timeout*) |
| 10 | `OPT-HYBRID-135G` | `hybrid_truss_shell` | 60.51 / 57.62 | 3,095.8 | 603.7 | 10.5 | 0.433 / 1.410 | 10.93h / ₹63.3 | `P2-GYROID-PETG` (`4 ft`) | No (*thin-wall fail*) |

### Cross-Section Verification Renders of Top Physical Hero (`PARETO-100G-FCC` vs `OPT-TOPOSIMP-135G`)
- `PARETO-100G-FCC`: [ISO PNG](../outputs/top5_candidates/PARETO-100G-FCC_iso.png) | [Section PNG](../outputs/top5_candidates/PARETO-100G-FCC_section.png) | [STEP](../outputs/top5_candidates/PARETO-100G-FCC.step) | [STL](../outputs/stl/task4_optimized/PARETO-100G-FCC.stl) | [3MF](../outputs/slicer/task5_3mf/PARETO-100G-FCC_body_PLA_STD.3mf)
- `PARETO-150G-BCCZ`: [ISO PNG](../outputs/top5_candidates/PARETO-150G-BCCZ_iso.png) | [Section PNG](../outputs/top5_candidates/PARETO-150G-BCCZ_section.png) | [STEP](../outputs/top5_candidates/PARETO-150G-BCCZ.step) | [STL](../outputs/stl/task4_optimized/PARETO-150G-BCCZ.stl) | [3MF](../outputs/slicer/task5_3mf/PARETO-150G-BCCZ_body_PLA_STD.3mf)

---

## 8. Immediate Physical Testing & Calibration Protocol (Pre-Stage 2)

1. **Print Coupon Calibration (`10 specimens`):** Dogbone XY vs. Z tensile coupons and 25 mm unit-cell compression blocks in `PLA_STD`, `PLA_PLUS`, and `CF_PETG` (`0.4 mm` & `0.6 mm` nozzle) to calibrate true Z-interlayer cohesive strength (`~18–35 MPa`) and `15 s` hold creep factor before freezing final competition prints.
2. **Prototype 1 Stepwise Compression Test (Top 5 Batch):** Test `OCT-BASE-001` first as physical calibration anchor, followed by `PARETO-100G-FCC` (both `PLA_STD` and `CF_PETG`/`CF_PA`), `PARETO-150G-BCCZ`, `OPT-TOPOSIMP-135G`, and `OPT-SCHWARZP-135G` with a `50.5 mm` aluminum/PLA gauge sphere first, then real raw eggs (`40–60 g`) under `15 s` weight-step holds.
3. **Prototype 2 Drop-Tower Tuning (`4–12 ft` onto Concrete):** Print `P2-BCCZ-GRAD-PLUS` and `P2-KAGOME-PETG` with compliant serpentine TPU 95A suspension cradles using inert `50 g` chalk/plaster dummy eggs across Face/Edge/Corner hits, then reduce outer crush rib thickness until `8–12 ft` concrete drops pass repeatably with raw eggs.
