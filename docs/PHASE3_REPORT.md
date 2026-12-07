# ICAMC 2027 Phase 3 Mission Rank #1 — Comprehensive Engineering Report

**Competition:** ICAMC 2027 Design Challenge 01 — *Make a 3D Printed Lightweight Cage* (IIT Guwahati)  
**Continuation Base:** Preserves Phase 1 baseline (`OCT-BASE-001`), Phase 2 (`f7516e5`), and Phase 3 Research/Literature/`AEGIS` (`4e8dbee`) work intact.  
**Engineering Principle:** Strictly separates (a) published experimental benchmarks, (b) multi-fidelity computational simulations, and (c) unprinted/untested physical experiments (`MATERIAL_CALIBRATION_PLAN.md` & `PHYSICAL_TEST_PLAN.md`). Zero unverified competition capacities or drop survival claims are stated as physical fact.

---

## 1. Executive Summary

1. **Forensic Audit Corrected `PARETO-100G-FCC` Over-Claim (`docs/SIMULATION_AUDIT.md`):** Multi-mesh `C3D8I` convergence (`0.78 mm`), full-cube asymmetric verification without `SYMX/SYMY` locks (`1.28 mm`), and lower-bound defect modeling (`0.85 mm`, `0.35 mm` imperf., `18 MPa` ITZ) verified that the raw `20,217.8 N` (`2.06 tonnes`) peak is an idealized short-time plastic-squash upper bound. Voxel mass inflation (`+12.3%` at `1.00 mm`), sharp corner SCF (`1.77`), Z-interlayer tensile splitting (`6,955–9,934 N`), vertical pole cavity pinch (`2.89–3.08 mm` inside `1.0 mm` pole clearance), and 15 s PLA creep reduce the pre-test conservatively audited egg-safe 15 s rating to **`~6,955–11,200 N` (`~709–1,142 kgf`, `~7.3–11.7 kgf/g`)**.
2. **Paired Two-Prototype Architecture Ranking (`optimization/COMMON_ARCHITECTURE_RANKING.csv`):** Evaluating all 8 structural families jointly across Prototype 1 (`100 mm` compression) and Prototype 2 (`4..40 ft` OpenCourant explicit drop) placed **`BCCZ` (`0.8051`)** #1 and **`TOPO_DUAL` (`0.7685`)** #2, ahead of `AEGIS_V2` (`0.5871`), `HELICAL_VORTEX` (`0.4721`), `FCC` (`0.4705`, limited by a P2 open-frame Maxwell shear mechanism), `OCTET_GRADED` (`0.4130`), `COSINE_CRUMPLE` (`0.3525`), and `OCT-BASE-001` baseline control (`0.1776`).
3. **Mechanistic Weibull Eggshell Fracture Model (`simulations/eggshell_model.py`):** Replaced single-G survival heuristics with combined Reissner/Pasternak shell bending + albumen/yolk fluid pressure surge + biological thickness/mass Monte Carlo scatter calibrated to `P53`/`P54` literature fracture limits (`19.25 MPa @ 27 N` equator plate; `5.60 MPa / 99.99%` distributed TPU pad; `43.80 MPa / 0%` rigid bottom-out rib).
4. **Direct OpenCourant Bayesian Optimization & Cushion Trade (`optimization/IMPACT_OPTIMIZATION_RESULTS.csv`):** Switching Optuna TPE (`40` trials across `115–290 mm` OD and `20–80 g` mass) directly onto OpenCourant explicit multi-orientation trajectories (`added_mass = 0.0%`, `hourglass = 0.0%`, `non_physical_gain <= 0.077%`) eliminated thin-strut surrogate artifacts and identified:
   - **Efficiency Champion (`OPT_01_topo__tens`, `TOPO_DUAL` + `tensegrity`, `PA11_SLS`, `236.0 mm` OD, `25.82 g`):** Verified **`12.0 ft`** across Face, Edge, Corner, and 3 random oblique angles (**`0.4647 ft/g` cage**, `MC = 99.17%`, Drop #2 `99.17%`, `12.16 MPa`).
   - **Height & System-Efficiency Champion (`OPT_11_bccz_serp`, `BCCZ` + `serpentine`, `PA11_SLS`, `269.2 mm` OD, `42.53 g`):** Verified **`16.0 ft`** across all orientations (`24.0 ft` best, **`0.3762 ft/g` cage / `0.1729 ft/g` w/ 50 g egg**, `MC = 96.11%`, `COR = 0.112` nearly dead-stop plastic crush).
   - **Low-Cost Commodity FDM Option (`TR031`, `BCCZ` + `serpentine`, `PLA_STD`, `267.3 mm`, `45.2 g`):** **`12.0 ft`** all-orient (`0.266 ft/g`, `MC = 99.2%`).

![Phase 3 Pareto, 4-Cushion Ablation, and Common Architecture Scores](../outputs/plots/phase3_rank1_pareto_cushions.png)

---

## 2. Forensic Audit Summary: `PARETO-100G-FCC`

Full 17-point verification is documented in [SIMULATION_AUDIT.md](SIMULATION_AUDIT.md). Core numerical evidence from `scripts/run_pareto_fcc_audit.py` (`simulations/compression/audit_fcc/fcc_audit_results.json`):

| Metric | Phase 2 Orig (`1.00 mm` Q-Sym) | Fine Q-Sym (`fcc_qsym_078`) | Full Asymmetric Cube (`fcc_full_128`) | Lower-Bound Defect (`fcc_low_085`) |
| :--- | :---: | :---: | :---: | :---: |
| **Meshed Hex Volume ($\text{cm}^3$ vs `83.48` CAD)** | `93.75` (`+12.3%`) | `88.74` (`+6.3%`) | **`83.61` (`+0.15%`)** | `92.12` |
| **Linear Stiffness (N/mm)** | `13,816.0` | `12,064.5` (`-12.7%`) | `12,669.1` (`-8.3%`) | `9,941.0` (`-28.0%`) |
| **Linear Z-Interlayer Split Limit (N)** | `14,171.2` | `9,933.5` (`-29.9%`) | `12,637.5` (`-10.8%`) | **`6,955.0`** (`-50.9%`) |
| **Nonlinear Plastic Peak (N)** | `20,217.8` | `20,041.2` *(partial @ 1.92 mm)* | `21,065.9` *(softens to `19,824 N`)* | **`16,138.6`** *(conv. `rc=0`)* |
| **Cavity Inward Displacement (mm)** | `3.078` @ 4.0 mm | `0.5565` @ 1 mm lin | `0.6424` @ 1 mm lin | `2.891` @ 3.2 mm |

**Key Audit Engineering Finding:** Removing `SYMX/SYMY` mirror locks in `fcc_full_128` confirms the `~20–21 kN` peak is an actual plastic squash mechanism (analytical mid-section area $A_{\text{eff}} \approx 560\text{ mm}^2 \times 55\text{ MPa} \times \cos 45^\circ \approx 21.8\text{ kN}$), NOT a mirror artifact. However, actual FDM `PLA_STD` will initiate Z-interlayer tensile cleavage (`6.96–9.93 kN`) and cavity vertical pole contact well before full plastic crush. Physical 15 s UTM hold verification is therefore mandatory before claiming competition load ratings.

---

## 3. Common Two-Prototype Architecture Evaluation

Because ICAMC 2027 requires Prototype 1 and Prototype 2 to share the same fundamental structural architecture (`REQ-A06`), all 8 architectures were benchmarked as paired complete systems (`optimization/COMMON_ARCHITECTURE_RANKING.csv`):

| Rank | Architecture Family | P1 Model (`Mass g` / `Material`) | P1 Raw Peak (N) | P1 Audited 15s (`N` / `kgf/g`) | P2 Model (`OD mm` / `Mass g` / `Cushion`) | P2 Verified All-Orient (ft) | P2 Best Orient (ft) | P2 `ft/g` (Cage / w/Egg) | Composite Score |
| :---: | :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| **1** | **`BCCZ`** | `PARETO-150G-BCCZ` (`126.28` / `PLA_STD`) | `25,391.2` | `14,219.1` (`11.48`) | `214.0` / `33.92` / `serpentine` | **`6.0`** | `12.0` | `0.1769` / `0.0715` | **`0.8051`** |
| **2** | **`TOPO_DUAL`** | `P4-TOPO-DUAL-PA11` (`97.85` / `PA11_SLS`) | `6,379.2` | `5,103.4` (`5.32`) | `216.0` / `26.87` / `serpentine` | **`8.0`** | `10.0` | **`0.2978` / `0.1041`** | **`0.7685`** |
| **3** | `AEGIS_V2` | `P4-AEGIS-ASA-80G` (`76.83` / `ASA_FDM`) | `9,324.2` | `6,713.4` (`8.91`) | `248.0` / `39.99` / `gyroid` | `4.0` | `8.0` | `0.1000` / `0.0444` | `0.5871` |
| **4** | `HELICAL_VORTEX` | `P4-HELICAL-ASA-92G` (`91.50` / `ASA_FDM`) | `7,698.2` | `5,542.7` (`6.18`) | `228.0` / `44.10` / `serpentine` | `4.0` | `8.0` | `0.0907` / `0.0425` | `0.4721` |
| **5** | `FCC` | `PARETO-100G-FCC` (`97.69` / `PLA_STD`) | `20,217.8` | `9,704.5` (`10.13`) | `208.0` / `36.43` / `serpentine` | `0.0` | `0.0` | `0.0000` | `0.4705` |
| **6** | `OCTET_GRADED` | `PARETO-150G-OCTET` (`136.0` / `PLA_STD`) | `12,200.0` | `6,710.0` (`5.03`) | `200.0` / `49.97` / `serpentine` | `4.0` | `10.0` | `0.0800` / `0.0400` | `0.4130` |
| **7** | `COSINE_CRUMPLE` | `P4-COSINE-PA11-88G` (`88.20` / `PA11_SLS`) | `8,041.5` | `6,111.5` (`7.07`) | `196.0` / `62.96` / `serpentine` | `0.0` | `0.0` | `0.0000` | `0.3525` |
| **8** | `OCT-BASE-001` *(Ctrl)* | `OCT-BASE-001` (`125.16` / `PLA_STD`) | `4,200.0` | `2,604.0` (`2.12`) | `148.0` / `44.77` / `honeycomb` | `0.0` | `4.0` | `0.0000` | `0.1776` |

**Why `FCC` Disappointed as a Paired P2 Impact Architecture:** While `FCC` excels in confined platen compression (`outer_boundary_frame = True`), trimming `FCC` into a freestanding chamfered sphere without vertical frame columns leaves an open Maxwell shear mechanism (`sh_cr = 90.6 mm`, zero plastic strain `pw = 0.0 J`), confirming that **selection MUST be made jointly (`BCCZ` or `TOPO_DUAL`), not from P1 alone**. Note also that in Task 7 (`task7_ranked_candidates.json`), `OPT-TOPOSIMP-135G` (`129.03 g PLA_STD`) already reached `20,011.1 N` raw peak under SIMP topology optimization, reinforcing `TOPO_DUAL` / `SIMP` versatility across both `PLA` and `PA11_SLS`.

---

## 4. Eggshell Fracture Calibration, Cushion Comparison & Explicit Optimization

### 4.1 Mechanistic Weibull Model (`simulations/eggshell_model.py`)
Benchmarked directly via `EggshellFractureModel(50.0).validate_against_literature()`:
- **Flat-Platen Bare Equator (`27 N`, `a_c = 2.0 mm`):** Peak outer tension = `19.25 MPa`, `p_intact = 53.08%` (`P54` literature experimental rupture `24.6–29.3 N`).
- **Flat-Platen Pole Dome (`49 N`, `a_c = 2.2 mm`):** Peak tension = `17.44 MPa`, `p_intact = 73.28%` (`P53` external fracture threshold `49 N`).
- **Distributed TPU Sleeve (`44 N @ 80 G`, `a_c = 16.5 mm`, `3.5 m/s`):** Peak tension = **`5.60 MPa`** (fluid surge `1.07 MPa`), **`p_intact = 99.99%`**.
- **Bottomed-Out Rigid Cage Rib (`95 N @ 180 G`, `a_c = 3.5 mm`, `4.5 m/s`):** Peak tension = **`43.80 MPa`**, **`p_intact = 0.00%`**.

### 4.2 Controlled 4-Cushion Head-to-Head Explicit Trade (Same `236 mm TOPO_DUAL PA11` Exoskeleton)
Extracted from `phase3_mission_rank1_summary.json` (`cushion_head_to_head_ablation`, tested at `21.40 g` bare cage mass across `Face`, `Edge`, `Corner`):

| Cushion Type | Net Cradle Mass (g) | Total P2 Mass (g) | Safe All-Orient Height (ft) | Efficiency (`ft/g` Cage / w/ Egg) | Peak Egg Force @ Max (N) | Max Eggshell Tension (MPa) | Drop #2 MC Survival (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`tensegrity`** | **`4.42`** (`5.21` TPU) | **`25.82`** | **`12.0`** | **`0.4647`** / **`0.1583`** | `84.9` (`173.1 G`) | `12.16` | **`99.17%`** |
| **`serpentine`** | `7.40` (`8.70` TPU) | `28.80` | **`12.0`** | `0.4166` / `0.1523` | `87.5` (`178.4 G`) | `12.48` | **`99.01%`** |
| **`honeycomb`** | `10.33` (`12.13` TPU) | `31.73` | `10.0` (`12.0` best) | `0.3151` / `0.1223` | `89.0` (`181.6 G`) | `15.52` | `96.08%` |
| **`gyroid`** | `14.77` (`17.36` TPU) | `36.17` | `8.0` (`10.0` best) | `0.2212` / `0.0928` | **`78.3` (`159.8 G`)** | **`8.91`** *(lowest)* | **`99.90%`** |

### 4.3 Explicit Optimization Results (`IMPACT_OPTIMIZATION_RESULTS.csv`) & Energy Verification
Unseeded 2-DOF optimization initially exploited thin-strut buckling (`0.6639 ft/g` at `18.1 g`), which collapsed completely (`sh_cr = 53–57 mm`, zero plastic work) when checked in OpenCourant. Switching Optuna TPE directly onto OpenCourant explicit dynamic sweeps (`40` trials across `115–290 mm` OD and `20–80 g`) yielded `24` verified configurations (`>= 4 ft`), with top 11 exhaustive champions profiled below:

| Champion ID | Architecture / Mat / Cushion | OD / Bay R (mm) | Total P2 Mass (g) | Verified Height (All / Best, ft) | `ft/g` Cage / w/Egg | Peak Tension (MPa) | MC Survival (%) | Drop #2 / 3-Oblique MC (%) | `COR` / Sec Rebound (ft) | Energy Audit (`AddM / HG / Gain %`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`OPT_01_topo__tens`** | `topo_dual` / `PA11_SLS` / `tensegrity` | `236.0 / 60.0` | **`25.82`** | **`12.0`** / `12.0` | **`0.4647`** / `0.1583` | `12.16` | **`99.17`** | `99.17` / **`99.05`** | `0.357` / `1.53` | `0.0 / 0.0 / 0.003` |
| **`OPT_02_topo__tens`** | `topo_dual` / `PA11_SLS` / `tensegrity` | `262.2 / 62.4` | `26.62` | **`12.0`** / `16.0` | `0.4508` / `0.1566` | `11.69` | `99.36` | `99.36` / `98.48` | `0.292` / `1.02` | `0.0 / 0.0 / 0.000` |
| **`OPT_05_bccz_tens`** | `bccz` / `PA11_SLS` / `tensegrity` | `236.0 / 58.0` | `30.22` | **`12.0`** / `16.0` | `0.3971` / `0.1496` | `13.80` | `98.10` | `98.10` / — | `0.351` / `1.48` | `0.0 / 0.0 / 0.000` |
| **`OPT_11_bccz_serp`** | `bccz` / `PA11_SLS` / `serpentine` | `269.2 / 67.5` | `42.53` | **`16.0`** / **`24.0`** | `0.3762` / **`0.1729`** | `15.63` | `96.11` | `96.11` / — | **`0.112` / `0.20`** | `0.0 / 0.0 / 0.062` |
| **`OPT_06_topo__serp`** | `topo_dual` / `ASA_FDM` / `serpentine` | `244.0 / 60.0` | `33.68` | `10.0` / `12.0` | `0.2969` / `0.1195` | `11.51` | `99.42` | `99.42` / — | `0.327` / `1.07` | `0.0 / 0.0 / 0.000` |
| **`OPT_10_bccz_hone`** | `bccz` / `PETG` / `honeycomb` | `269.7 / 64.9` | `48.72` | **`12.0`** / `20.0` | `0.2463` / `0.1216` | `17.37` | `92.69` | `92.69` / — | `0.189` / `0.43` | `0.0 / 0.0 / 0.077` |
| **`OPT_08_topo__gyro`** | `topo_dual` / `PA11_SLS` / `gyroid` | `250.0 / 62.0` | `42.01` | `8.0` / `12.0` | `0.1904` / `0.0869` | **`8.39`** | **`99.94`** | `99.94` / — | `0.301` / `0.72` | `0.0 / 0.0 / 0.000` |

![Explicit Multi-Orientation Weibull Survival and Peak Tensile Stress Curves](../outputs/plots/phase3_explicit_energy_and_audit.png)

**Energy Balance Verification on `OPT_01_topo__tens` (`12.0 ft`, `KE0 = 3.005 J`):**
- `Face`: `IE_end = 2.594 J` (`plastic_work = 0.640 J`, `spring_peak = 2.172 J`), `KE_end = 0.363 J`, `rel_stroke = 30.28 / 34.20 mm`.
- `Edge`: `IE_end = 2.596 J` (`plastic_work = 0.535 J`), `KE_end = 0.342 J`, `rel_stroke = 32.17 / 34.20 mm`.
- `Corner`: `IE_end = 2.147 J` (`plastic_work = 0.300 J`), `KE_end = 0.779 J`, `rel_stroke = 31.04 / 34.20 mm`.

---

## 5. Manufacturing Packages & Immediate Validation Next Steps

All **13 STL + B-Rep STEP + OrcaSlicer `.3mf`** files have been packaged and audited cleanly (`outputs/manufacturing_packages/manufacturing_manifest.json`), with print settings, drying checklists, and SLS vs FDM support trade-offs documented in [PROTOTYPE_MANUFACTURING_GUIDE.md](PROTOTYPE_MANUFACTURING_GUIDE.md).

**Mandatory Experimental Path Prior to IIT Guwahati:**
1. Execute Coupon Matrix **C1–C6** ([MATERIAL_CALIBRATION_PLAN.md](MATERIAL_CALIBRATION_PLAN.md)) to pin lot-specific $\sigma_{t,Z}$, thin-strut Euler knockdown, 15 s PLA/ASA/PA11 creep, and printed TPU cushion lock-up curves.
2. Execute UTM 15 s hold compression proof testing & progressive concrete drop tower (`4 -> 6 -> 8 -> 10 -> 12 -> 16+ ft` with dummy `ADXL375` egg logger followed by candled fresh eggs) per [PHYSICAL_TEST_PLAN.md](PHYSICAL_TEST_PLAN.md).
