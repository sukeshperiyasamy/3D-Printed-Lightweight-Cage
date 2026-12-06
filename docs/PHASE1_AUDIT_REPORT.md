# Phase 1 Engineering Audit Report (`OCT-BASE-001`)

**Date:** 2026-12-06  
**Audit Script:** [audit_phase1.py](../scripts/audit_phase1.py) | **Raw Results:** [phase1_audit_results.json](../simulations/compression/phase1_audit_results.json)  
**OrcaSlicer Output:** [baseline.3mf](../outputs/slicer_audit/baseline.3mf)

---

## 1. Summary of Verified Audit Findings & Defects Exposed

The independent Phase 1 audit uncovered **four critical modeling/CAD discrepancies and one physical assembly defect**:

| Audit Area | Phase 1 Claim / Assumption | Audit Measurement / Root Cause | Verdict & Required Fix |
| :--- | :--- | :--- | :--- |
| **1. Top Plug Geometry** | `2.22 g` top plug closes the `52 mm` egg shaft | Plug radius (`25.75 mm`) < shaft radius (`26.00 mm`) with **NO seating ledge, shoulder, or bayonet lip** (`z = 98..100 mm`) | **DEFECT FOUND:** Plug would drop onto the raw egg! Redesign with stepped flange/bayonet lock resting on top perimeter ring. |
| **2. Exterior Strut Clipping (`[0,100]³`)** | Lattice span `0..100 mm` trimmed by `[0,100]³` box | Clipping shaved **75%** off the 4 vertical corner columns and **50%** off outer face struts. Conformal `C3D10` unit cell stiffness jumped **2.36×** (`1,297.6` clipped -> `3,059.9 N/mm` inset) once lattice span was inset by `r_strut`. | **CRITICAL FIX:** Inset lattice centerlines by `r_strut` (`1.2+ mm`) inside `[0, 100]³` so outer columns remain full cross-section. |
| **3. Python vs CalculiX `B32` Beam Stiffness (`5,259` vs `6,344 N/mm`)** | Assumed `B32` matches Euler-Bernoulli circular beam | Single cantilever (`L=17.68 mm`, `d=2.4 mm`) benchmark: exact Euler-Bernoulli = `2.300 N/mm`, CalculiX `B32` (`SECTION=CIRC`) = `3.139 N/mm` (**`1.365×` stiffer**). CalculiX `gen3dfrom1d` expands circular beams into square-like `C3D20` bricks (`I_eff ≈ d⁴/12` vs `πd⁴/64`), inflating bending stiffness (`16/(3π) ≈ 1.70×` before shear). | **EXPLAINED:** Python Euler-Bernoulli (`beam_fea.py`, verified exact `235.242 N` on 2-column axial and `16.73 N` vs `16.72 N` Euler buckling) is the accurate 1D beam baseline; do not treat `B32` `SECTION=CIRC` as exact circular bending. |
| **4. 1-Element/Strut Global Buckling (`21.5 kN` vs `8.98 kN`)** | `beam_fea.py` reported global $\lambda_1 = 4.09$ (`21,524 N`) | `1` element/strut cannot resolve mid-span curvature! Subdividing struts to `2` (`8,904 N`) and `3` (`8,984 N`) sub-elements converged (`<0.9%`) to **`8.98 kN`** (`2.4×` lower). | **FIXED:** Updated [beam_fea.py](../simulations/beam_fea.py) default `subdivide_per_strut = 2`. |
| **5. Voxel Hex Mesh Convergence (`C3D8I` vs `C3D8`)** | Phase 1 mixed `C3D8I` (`1.00`, `0.8065 mm`) and `C3D8` (`0.625 mm`) | Consistent `C3D8I` vs `C3D8` at identical grids (`1.25`, `1.00`, `0.8065 mm`) differ by only **`0.9%–1.8%`**, whereas voxel volume aliasing swung meshed volume from `-18.15%` (`1.67 mm`) to `+29.84%` (`1.25 mm`) to `-3.01%` (`0.8065 mm`). Volume-normalized `C3D8I` converges near **`3,956 N/mm`**. | **VERIFIED:** Use consistent `C3D8I` (or conformal `C3D10` via CadQuery+Gmsh) and report meshed volume error alongside stiffness. |
| **6. Full-Cube vs 1/4-Symmetry Scaling** | `4 × quarter_RF == full_RF` | At identical `1.6667 mm` `C3D8I` grid (`4,819` vs `19,276` hexes): `4 × quarter = 3,854.271 N`, `full = 3,854.271 N` (**`0.0000%` error**). | **VERIFIED:** 1/4-symmetry BCs (`SYMX u_x=0`, `SYMY u_y=0`) are mathematically exact for symmetric loads. |
| **7. Cavity Deformation Clearance** | `0.247 mm` beam intrusion at `1 mm` comp. | `0.8065 mm C3D8I` 3D solid shows `28.336 mm -> 28.119 mm` min cavity radius at `1.0 mm` compression (`0.346 mm` max inward displacement -> `2.869 mm` clearance past `50.5 mm` sphere; egg ellipsoid min normalized distance `1.254 > 1.0`). | **VERIFIED (Linear):** Safe under `1 mm` elastic compression; nonlinear buckling intrusion must still be checked in Task 4. |
| **8. `97%` Material Fill Assumption** | `131.15 g` body (`109.03 cm³ × 1.24 × 0.97`) | Actual **OrcaSlicer `2.5.3` slice** (`0.40 mm` nozzle, `0.20 mm` layer, `4` walls, `100%` infill, `0.98` flow): `102.06 cm³` extruded (`93.6%` of CAD volume), **`126.55 g`**, `0` mesh errors, **`21h 56m 26s`** print time. | **CALIBRATED:** `97%` slightly over-predicts mass (`131.15` vs `126.55 g`) and highlights ~6.4% effective solid raster/flow deficit in thin struts. Slice shortlisted candidates directly in OrcaSlicer. |

---

## 2. Consistent Element-Formulation Convergence Data

| Formulation | Pitch (mm) | Quarter Hexes | Meshed Vol (mm³) | CAD Vol Error (%) | Reaction @ 1 mm (N) | Vol-Normalized Stiffness (N/mm) | p99 VM (MPa) | Max VM (MPa) | Solve (s) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C3D8I` | `1.6667` | `4,819` | `89,240.7` | `-18.15%` | `3,854.3` | `4,709.1` | `31.54` | `34.85` | `0.72` |
| `C3D8I` | `1.2500` | `18,121` | `141,570.3` | `+29.84%` | `6,945.6` | `5,349.3` | `31.87` | `45.68` | `3.17` |
| `C3D8I` | `1.0000` | `31,584` | `126,336.0` | `+15.87%` | `4,901.3` | `4,230.1` | `30.07` | `39.97` | `5.56` |
| `C3D8I` | `0.8065` | `50,408` | `105,753.4` | `-3.01%` | `3,836.8` | `3,955.8` | `29.26` | `38.29` | `9.51` |
| `C3D8` | `1.2500` | `18,121` | `141,570.3` | `+29.84%` | `7,068.6` | `5,444.0` | `31.58` | `41.89` | `2.09` |
| `C3D8` | `1.0000` | `31,584` | `126,336.0` | `+15.87%` | `4,954.3` | `4,275.8` | `30.14` | `38.06` | `3.57` |
| `C3D8` | `0.8065` | `50,408` | `105,753.4` | `-3.01%` | `3,870.7` | `3,990.7` | `29.15` | `36.71` | `5.89` |
| `C3D8` | `0.6250` | `117,758` | `114,998.0` | `+5.47%` | `4,420.3` | `4,191.0` | `30.03` | `40.74` | `19.52` |

**Non-Claim Reminder:** Phase 1's conservative `2.78 kN` (`283.9 kgf`) pinned-strut buckling value is an **unvalidated elastic analytical bound** (`K=1.0`), NOT an experimentally measured capacity. True capacity depends on nonlinear collapse, geometric imperfections, interlayer adhesion, and `15 s` hold creep.
