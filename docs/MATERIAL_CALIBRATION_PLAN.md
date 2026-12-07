# ICAMC 2027 — Material & Mesoscale Calibration Plan

**Project:** ICAMC 2027 3D Printed Lightweight Cage Design Challenge (IIT Guwahati)  
**Document Purpose:** Experimental coupon and unit-cell characterization protocol to replace datasheet / literature nominal properties in `materials/materials_db.json` with lot-specific, nozzle-calibrated, process-verified finite element constitutive cards prior to freezing Stage 1 and Stage 2 competition prints.

> [!IMPORTANT]
> No finite element load capacity or explicit impact drop survival prediction should be treated as competition-verified until the printed polymer's **Z-interlayer tensile strength**, **compressive yield/buckling knockdown**, **post-yield ductility**, and **TPU/PEBA hysteresis plateau** are calibrated against physical coupons from the exact printer, spool batch, ambient humidity, and slicer profile used for Prototype 1 and Prototype 2.

---

## 1. Current Uncertainty Requiring Calibration

Across `materials/materials_db.json` and our Phase 3 forensic audit of `PARETO-100G-FCC`, four constitutive parameters dominate physical structural capacity:

| Parameter | Current Literature / Nominal Assumption | Sensitivity / Audit Impact | Required Calibration Coupon |
| :--- | :--- | :--- | :--- |
| **Z-Interlayer Tensile Strength ($\sigma_{t,Z}$)** | `PLA_STD`: 18–26 MPa; `ASA_FDM`: 24–34 MPa; `PA11_SLS`: 44–50 MPa | Horizontal/inclined FCC struts and top cavity arch ribs carry direct Z-tension; low fusion drops `PARETO-100G-FCC` capacity by up to ~40%. | Coupon C1 (Vertical Z-axis dogbone) |
| **Print Cross-Sectional & Modulus Knockdown ($k_E$, $\phi_{\text{fill}}$)** | 97% FDM / 99% SLS fill; nominal $E_Z$ (e.g., 2,600 MPa PLA, 2,050 MPa ASA) | `C3D8I` convergence (`1.00 mm` vs `0.78 mm`) already showed `12.7%` voxel stiffness bias; real raster air gaps and `1.3–2.2 mm` thin struts vary strongly with cooling. | Coupons C2, C3 (XY & Z compression + thin strut tension) |
| **Elasto-Plastic Yield, Softening & Creep** | Idealized von Mises `*PLASTIC` without Rankine tensile cutoff or 15 s viscoelastic dwell creep | Stage 1 requires holding target load for **15 s** without fracture or permanent egg crush. | Coupon C2 + Creep Dwell C2-D |
| **Thin-Strut Local Buckling Knockdown ($\alpha_{\text{imp}}$)** | Deterministic `0.18–0.35 mm` first-mode imperfection in CalculiX | Surface roughness (0.20 mm layer lines), nozzle under-extrusion, and seam notches lower Euler collapse of `1.3–2.5 mm` P2 impact struts. | Coupon C4 (Individual strut buckling array) |
| **Elastomer Hyperelastic + Viscoelastic Plateau** | Effective spring/patch model (`k_tpu`, `a_c`, $\zeta = 0.18$) for `serpentine`, `gyroid`, `honeycomb`, `tensegrity` | Cushion bottoming-out or rigid rib imprint spikes eggshell bending stress above `20.5 MPa`. | Coupons C5, C6 (TPU cylinder + printed cradle crush) |

---

## 2. Coupon Specimen Matrix & Fabrication Spec

Every coupon batch must be printed on the **same machine**, **same nozzle (`0.40 mm` hardened steel)**, **same layer height (`0.20 mm` for rigid cages, `0.16 mm` for TPU cushions)**, and **dried filament (`< 20% RH` drybox, especially for `PA11`, `PETG`, `TPU 95A`, `PC_ABS`)** as the final prototypes. Print **5 replicates per geometry** ($n = 5$ minimum for mean and lower-bound $95\%$ confidence values).

| ID | Specimen Type | Standard / Geometry | Print Orientation | Qty ($n$) | Extracted Parameters |
| :--- | :--- | :--- | :--- | :---: | :--- |
| **C1-XY / C1-Z** | Tensile Dogbone | ASTM D638 Type IV (`115 x 19 x 3.2 mm` scaled gauge `33 x 6 mm`) | Flat XY (`C1-XY`) and Vertical Upright Z (`C1-Z`) | $5 + 5$ | $E_{XY}, E_Z$, $\sigma_{y,t}$, **$\sigma_{t,Z}$ brittle peel cutoff**, $\varepsilon_{\text{break}}$ |
| **C2** | Solid Compression Cylinder | ASTM D695 (`12.7 mm dia x 25.4 mm height`, `100%` infill, `4` wall loops) | Vertical Z (axial) | $5$ | $E_c$, $\sigma_{y,c}$, true stress vs plastic strain curve (`*PLASTIC` calibration) |
| **C2-D** | 15-Second Compression Creep | Same ASTM D695 cylinder held at $60\%, 75\%, 90\%$ of $\sigma_{y,c}$ for **60 s** | Vertical Z | $3$ | **15 s displacement creep factor** $\Delta u_{15\text{s}} / u_0$ & viscoelastic stress relaxation |
| **C3** | Thin-Strut Tensile/Diameter Check | Printed circular/octagonal rods (`L = 60 mm`, nominal CAD $d = 1.2, 1.8, 2.4, 3.0\text{ mm}$) | $45^\circ$ inclined & vertical Z | $4 \times 3$ | Optical/micrometer effective diameter $d_{\text{eff}}$ vs CAD $d_{\text{nom}}$ (extrusion swell / stair-stepping) |
| **C4** | Single-Strut Pin-Ended Buckling | Individual struts (`L = 18, 28, 38 mm`; $d = 1.2, 1.8, 2.5\text{ mm}$) printed at $35.26^\circ$ & $45^\circ$ (FCC/Octet angles) | As-built strut angle ($35.3^\circ / 45^\circ$) | $5 \times 3$ | Empirical buckling knockdown $\alpha_{\text{buck}} = P_{\text{exp}} / P_{\text{Euler}}$ |
| **C5** | Sub-Lattice $2 \times 2 \times 2$ Block | Representative FCC (`PARETO-100G-FCC` strut spec) and AEGIS (`P4` spec) `40 x 40 x 40 mm` blocks | As-printed cube orientation | $3 + 3$ | Effective block modulus, nodal fillet stiffening factor, layerwise delamination threshold |
| **C6-TPU** | Printed TPU 95A / PEBA Cushions | Full-scale printed specimen per morphology: `serpentine`, `gyroid`, `honeycomb`, `tensegrity` | Exact P2 cradle print orientation | $2 \times 4$ | Force-displacement plateau (`F_plat`), full lock-up compaction stroke (`mm`), hysteresis energy loss ($\%$), unloaded rebound time |

---

## 3. Data Processing & FEA Constitutive Updating Workflow

### 3.1 Step 1 — True Geometry & Effective Density Reconciliation
1. Measure actual printed mass of every coupon on a **`0.01 g` analytical balance** ($m_{\text{exp}}$) and compare against watertight CAD mass ($\rho_{\text{nom}} V_{\text{CAD}}$) and OrcaSlicer estimate (`m_slicer`).
2. Measure outer/inner strut widths at 3 locations per C3 rod using a **`0.01 mm` micrometer**. Compute empirical radial offset $\Delta r_{\text{print}} = 0.5(d_{\text{exp}} - d_{\text{CAD}})$.
3. Adjust CalculiX input geometry (or `print_fill_factor`) so FEA voxel volume matches `m_exp / rho_exp` within **`±2.5%`**.

### 3.2 Step 2 — Updating `materials/materials_db.json`
From tests **C1–C4**:
1. Fit linear slope between $0.05\%$ and $0.25\%$ strain (extensometer / crosshead compliance corrected via blank platen run) -> update `youngs_modulus_xy_mpa` and `youngs_modulus_z_mpa` (`min` = mean $- 2\sigma$, `nominal` = mean, `max` = mean $+ 2\sigma$).
2. Extract true-stress vs logarithmic plastic strain ($\sigma_{\text{true}}, \varepsilon_p$) from **C2** compressed to $15\%$ strain and tabulate 6 piecewise points for CalculiX `*PLASTIC`.
3. Update **`tensile_strength_z_mpa`** directly from the $5$ replicates of **C1-Z** (taking $\mu - 1.645\sigma$ lower 5% bound as safety limit for FCC/octet horizontal tie fracture checks).
4. Record **15-second dwell creep ratio** from **C2-D**; scale allowable Stage 1 FEA capacity by $(1 + \phi_{\text{creep}, 15\text{s}})^{-1}$.

### 3.3 Step 3 — Cushion & Impact Model Calibration
From **C6-TPU** cyclic compression (`0 -> 18 mm` at `50 mm/min`, plus a faster `500 mm/min` machine limit rate run):
1. Record compressive force-displacement curves for `serpentine`, `gyroid`, `honeycomb`, and `tensegrity` cradles pressed against a **`43 x 57 mm` wooden/3D-printed rigid egg indenter** resting on the inner cushion sleeve.
2. Measure real **bottoming-out hard-stop onset** (`stroke_lockup_mm`), initial slope (`k_tpu_n_per_mm`), buckling plateau (`F_plat`), and hysteresis ratio ($W_{\text{unload}} / W_{\text{load}}$).
3. Update `CUSHION_SPECS` in `simulations/impact/explicit_audit.py` and re-run `scripts/run_phase3_mission_rank1.py` so the Rank #1 P2 OpenCourant model reflects measured TPU hysteresis instead of textbook Shore 95A estimates.

### 3.4 Step 4 — Pre-Competition Calibration Acceptance Gates
| Check | Pass Criterion | Action if Failed |
| :--- | :--- | :--- |
| **Dimensional Bias** | $\|\Delta r_{\text{print}}\| \le 0.08\text{ mm}$ across all C3 rods | Tune slicer `xy_hole_compensation` / `xy_contour_compensation` & flow ratio (`0.96 -> 1.02`) |
| **Z-Fusion Integrity** | `C1-Z` tensile strength $\ge 70\%$ of datasheet XY or `materials_db["min"]` (`>= 18 MPa` PLA, `>= 24 MPa` ASA) | Increase print temp `+5–10 °C`, cut fan cooling `30–50%`, dry spool 6 h @ `65 °C` |
| **Unit-Cell FEA Correlation** | Predicted **C5** $2 \times 2 \times 2$ stiffness & peak load within **`±12%`** of physical UTM curve | Re-fit CalculiX `imperfection_amp_mm` from **C4** buckling ratio and update `alpha_buck` |
| **Cushion Bottom-Out Margin** | Measured C6 lock-up stroke $\ge 1.15\times$ predicted OpenCourant peak bay travel at target drop height | Soften strut/cushion rib or switch cushion topology (`serpentine` / `tensegrity`) |
