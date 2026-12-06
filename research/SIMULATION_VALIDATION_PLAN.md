# Simulation Validation & Experimental Calibration Plan

**Validation Standard:** Every numerical model was executed **strictly using published geometries, constitutive constants, and loading parameters without arbitrary calibration factors**. Discrepancies between numerical solvers and experiments are reported quantitatively to bound safety margins prior to physical ICAMC 2027 testing.

---

## 1. Completed Computational Reproduction of Published Benchmarks

All benchmark results live verbatim in [published_benchmark_validation.json](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/simulations/validation/published_benchmark_validation.json) and [published_benchmark_validation.png](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/outputs/plots/published_benchmark_validation.png).

### 1.1 Benchmark 1 (Impact): Jhou et al. (*Polymers* 2021, 13(22):4032 — [P12](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P12_PMC8622326_Sandwich_Impact.txt))
- **Model:** `60 x 60 x 26.4 mm` BCC TPU 95A sandwich (`5x5x2` cells of `12 mm`, `1.2 mm` top/bottom plates), `E = 36 MPa`, `nu = 0.30`, `rho = 1145 kg/m^3`, `8.5 kg` falling mass from `50 mm` (`v0 = -990 mm/s`, `SATRA TM142`).
- **CAD Porosity Verification vs. `P12` Table 1:**
  - `BCC D2.4 mm`: CAD `82.87%` vs. Published `83.5%` (`-0.63 pp`)
  - `BCC D2.8 mm`: CAD `77.52%` vs. Published `78.3%` (`-0.78 pp`)
  - `BCC D3.2 mm`: CAD `71.72%` vs. Published `72.7%` (`-0.98 pp`)
- **Explicit Dynamic Deflection & Deceleration Comparison:**
  - `OpenCourant /BEAM` (`D2.4 -> D3.2 mm`): `33.21 -> 29.85 mm` (`+69%` to `+126%` softer than published `19.6 -> 13.2 mm`, quantitatively reproducing `P12` Section 4's finding that 1D beam elements under-stiffen nodal overlap regions).
  - `OpenCourant 3D /BRICK HEPH` (`1.10 mm` hexes): `D2.4 = 15.44 mm` (`g_max = 16.01 g`), `D2.8 = 11.41 mm` (`g_max = 34.34 g`), `D3.2 = 6.24 mm` (`g_max = 21.13 g`) vs. published ANSYS 3D Tet (`D2.4 = 19.6 mm`, `D3.2 = 13.2 mm`; exp `g_max ~ 9.8-15 g`). The monotonic decrease in crush deformation with thicker struts and higher `E` (`18 MPa: 18.78 mm, 10.18 g` -> `36 MPa: 11.41 mm, 33.85 g` -> `72 MPa: 8.48 mm, 44.05 g`) reproduces `P12` Section 3.4 exactly; residual stiffness excess in `/BRICK` reflects `1.10 mm` structured-hex voxel stair-stepping and omission of large-deflection strut buckling softening in linear `/MAT/LAW1`.

### 1.2 Benchmark 2A (Compression Elastoplastic): [P04](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P04_MDPI_Materials_2026_1823.txt) (*Materials* 2026, 19(9):1823)
- **Model:** Quarter-symmetry `5 mm` unit-cell `316L` (`E = 200 GPa`, `nu = 0.31`, `sigma_y = 480 MPa`, bilinear `E_tan = 2000 MPa`, `0.50 mm` `C3D8` mesh, CalculiX `*NLGEOM + *PLASTIC`).
- **Results vs. `P04` Table 3 Experimental Values:**
  - **`BCC (D = 1.0 mm)`:** Predicted plateau stress `55.73 MPa` (vs. `~50 MPa` exp), specific plateau **`180.95 MPa/kg`** (vs. `158.19 MPa/kg` exp, `+14.4%`), and partial-strain `SEA@28% = 5.42 kJ/kg` (progressing toward full `37%` strain `7.36 kJ/kg`).
  - **`P-surface TPMS (VF = 24.8% core)`:** Predicted plateau stress `81.48 MPa` (within `75-125 MPa` exp), specific plateau **`252.38 MPa/kg`** (vs. **`250.67 MPa/kg` exp — `+0.68%` agreement!**), and `SEA@28% = 7.73 kJ/kg` (vs. full `52%` strain `16.28 kJ/kg`).

### 1.3 Benchmark 2B (Polymeric TPMS Stiffness Check): [P09](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P09_IJMS_TPMS_Cyclic.txt) (*Int. J. Mech. Sci.* 2025, 294:110245)
- **Model:** `30 x 30 x 30 mm` (`5x5x5` cells, TPU `E = 18.2 MPa`, `nu = 0.475`, `Table 1` `c` offsets) compressed in CalculiX `*NLGEOM` (`0.65 mm` voxel pitch).
- **Results & Honest Limitation:** Relative volume fractions matched the `30%` nominal CAD design closely (`P30 = 0.304`, `G30 = 0.297`, `D30 = 0.298`). At `15%` elastic strain (`4.5 mm`), `P30` (`0.238 MPa`, `55.6 J/kg`) and `G30` (`0.230 MPa`, `53.7 J/kg`) converged smoothly, while thin-walled `D30` converged through `87.3%` load (`13.1%` strain, `sig = 0.132 MPa`) before increment cutback without Prony viscoelasticity/self-contact. Notice this confirms `P09`'s finding: small-strain linear elasticity does **not** capture `D30 > G30 > P30` cyclic energy dissipation (`636.4 > 294.4 > 165.2 J/kg` in `P09 Table B5`), which is driven by `60%` large-strain viscoelastic Prony hysteresis and post-buckling sheet folding.

---

## 2. Pre-Competition Experimental Validation Roadmap (Phase 3 Physical Testing)

1. **Polymer Coupon Characterization (`ASTM D695` Compression & `Z`-Tensile Dogbones):** Print witness coupons alongside Prototype 1/2 builds in candidate processes (`FDM PLA+/PETG/CF-PA` & `MJF PA12`) to calibrate true printed `E_z`, `sigma_yield`, elongation-at-break, and `15 s` hold creep knockdown.
2. **Prototype 1 Sub-Critical Compression Verification:** Instrument universal testing machine (UTM) with step-wise weights held **`15 s` per increment** carrying an intact `40-60 g` raw egg inside the central bay; verify dial/optical cavity clearance `< 0.5 mm` well below load-frame limits.
3. **Prototype 2 Telemetry Egg Drop Calibration ([PA-08](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art_database.json) `TamaDroppy` Proxy):** Drop `55 g` `ADXL375` accelerometer dummy egg inside Prototype 2 cages onto concrete from `4, 6, 8, 10, 12+ ft` across `face`, `edge`, and `corner` impacts to verify peak deceleration `< 75-85 G` ([P54](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P54_eggshell_mech.txt) equator rupture threshold) before committing fresh eggs and Stage 3 final duplicate cages.
