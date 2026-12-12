# ICAMC 2027 — Final Experimental Validation & Test Plan

**Purpose:** Transition from buckling-resolved numerical optimization (`PHASE4_FINAL_REPORT.md`) to experimentally calibrated competition-ready Prototype 1 + Prototype 2 hardware without invalidating eggs or wasting MJF/SLS print cycles.  
**Paired Reference Plans:** [MATERIAL_CALIBRATION_PLAN.md](MATERIAL_CALIBRATION_PLAN.md), [PHYSICAL_TEST_PLAN.md](PHYSICAL_TEST_PLAN.md), [FINAL_MANUFACTURING_SHORTLIST.md](FINAL_MANUFACTURING_SHORTLIST.md).

---

## Stage A — Material & Process Calibration (Witness Coupons + TPU Cushions)

Run **before** full-scale P1/P2 destructive tests using witness coupons printed inside the same powder cake / filament spool batch:

1. **Dimensional & Mass Metrology (`n = 5` per coupon + all frames):**
   - Measure mass (`0.01 g` balance) and outer/strut dimensions (`±0.02 mm` micrometer / optical stereo microscope) on **`C5_BCCZ_2X2X2_BLOCK`** (`2.0 mm` nominal struts) and **`P2_*`** cages along `XY` build plane vs `Z` vertical build axis.
   - **Calibration Update:** Compare measured mass against CAD volume $\times \rho_{\text{nominal}} \times 0.99$; apply effective print-diameter offset $\Delta d_{\text{eff}}$ if measured strut diameters deviate by `> ±0.08 mm`.
2. **ASTM D638 Type IV Tensile (`C1_ASTM_D638_TYPE_IV`, `5× XY + 5× Z`):**
   - Crosshead speed: `5 mm/min` (`ISO 527 / ASTM D638` for `PA12_MJF`, `PA11_SLS`).
   - Extract true stress–strain, Young's modulus $E_{XY}, E_Z$, `0.2%` offset yield $\sigma_y$, elongation at break $\varepsilon_f$, and **Z-interlayer knockdown factor** ($\sigma_{u,Z} / \sigma_{u,XY}$).
3. **ASTM D695 Uniaxial Compression (`C2_ASTM_D695_CYLINDER`, `n = 5`) & Sub-Lattice Crush (`C5_BCCZ_2X2X2_BLOCK`, `n = 3`):**
   - Compress `C2` (`1.3 mm/min`) to establish asymmetric compressive yield $\sigma_{y,c}$ vs tensile yield $\sigma_{y,t}$.
   - Compress `C5` (`2 mm/min`) to progressive buckling collapse (`5 mm` stroke) to calibrate CalculiX geometric imperfection amplitude ($\delta_0 \approx 0.15\text{–}0.35\text{ mm}$) and `/PROP/TYPE3` beam buckle post-peak factor.
4. **Cushion Quasi-Static & Low-Energy Impact Hysteresis (`TPU_95A` / `PEBA_SLS`):**
   - Compress **`TPU_CUSHION_SERPENTINE_TUNED`**, **`TPU_CUSHION_TENSEGRITY_TUNED`**, and baselines across `0 -> 30 mm` at `5 mm/min` (quasi-static plateau $F_{\text{plat}}$) and `500 mm/min` + free-fall `50 g` dart (`2–4 ft`) to verify elastomer damping ratio $\zeta$ (`0.04–0.12`) and lock-up stroke (`~26–31 mm` without hard bottoming!).

---

> [!WARNING]
> **Phase 5 correction (2026-12-13):** Stage B/C values below were updated to the reconciled CAD/FEA numbers. The earlier `P1_TOPO_DUAL_PA12` hold ladder (`4,000 -> 10,000 N`) exceeded its reconciled NL peak (`3,739 N`) at the first step. See [PHASE5_P1_SWEEP_RESULTS.md](PHASE5_P1_SWEEP_RESULTS.md).

## Stage B — Prototype 1 UTM Compression & Mandatory 15-Second Hold Test

**Rule Target:** Cube fits `≤ 100 × 100 × 100 mm`, contains an intact raw chicken egg inside its central removable cavity, and sustains peak compression load cleanly for **`15.0 seconds`** without shattering the egg (`>= 1.6–2.0 mm` safety clearance above egg).

| Specimen Batch | Qty | Target Hold Sequence (`N`) | Stopping Criteria & Telemetry |
| :--- | :---: | :--- | :--- |
| **`OCT-BASE-001` (PLA Control)** | `2` (`#1` dummy wax/wooden egg, `#2` real egg) | Step hold: `2,500 N -> 4,000 N -> 5,500 N` (`15 s` per plateau) | Log crosshead disp, `RF` vs time creep relaxation over `15 s`, acoustic crack onset, post-test cavity clearance check. |
| **`PARETO-150G-BCCZ` (PLA High-Load)** | `2` (`#1` instrumented w/ dummy egg + clay gauge, `#2` real egg) | Step hold: `6,000 N -> 10,000 N -> 13,500 N -> peak` (`15 s` holds) | Measure plasticine/clay top/bottom cavity pinch depth (`<= 1.0 mm` egg-safe gate), check interlayer Z-split near horizontal ties. |
| **`P1_TOPO_DUAL_PA12`** (frozen, 71.36 g) | `1` (calibration only) | Step hold: `1,000 N -> 2,000 N -> 2,800 N -> 3,300 N` (`15 s` holds), then load to failure | Reconciled exact-STL values (Phase 5): `K = 3,138–3,418 N/mm`, NL peak `3,739–4,358 N` (mesh 1.25 / 1.0 mm), Z-interlayer onset `~3,179 N`. Verify egg intact after each hold. |
| **`P1-TD-012`** (Phase 5 G1 candidate, 147.41 g, same density field) | `2` (`PA12_MJF`) | Step hold: `4,000 -> 8,000 -> 12,000 -> 15,000 N` (`15 s` holds; claim ceiling `15 kN` = `0.8x` conservative Z-interlayer onset); calibration specimen continues to failure | Predicted `K = 13,380–13,640 N/mm`; NL plastic peak `27.6–29.3 kN` (mesh-converged ±3 %); Z-interlayer onset `18.1–19.0 kN` (governs, conservative). Requires a **>= 50 kN UTM**. Pending G1 and the organizer Stage 2 load answer. |
| **`P1_PAIR_AEGIS_V2` (`AEGIS_V2` Alt Pair)** | `1–2` (`PA12_MJF` / `ASA_FDM`) | Step hold: `5,000 N -> 8,500 N -> 11,500 N` (`15 s` holds) | Compare against `13,023.2 N` `P99_lin` and inspect hollow rib buckling vs powder drainage quality. |

**Mandatory Video Evidence (`Stage 2 Deadline`):** Continuous single-take camera framing both the specimen cavity + digital UTM load readout during the entire `15 s` dwell, followed immediately by opening the plug and cracking the raw egg into a clean beaker.

---

## Stage C — Prototype 2 Progressive Drop-Tower Campaign (`Stage 3`)

### Test Fixtures & Instrumentation
1. **Egg Screening & Weight Classification:** Candling lamp check (zero micro-cracks), calipers (length & equator diameter), and mass binning across **`40–45 g` (light)**, **`49–51 g` (nominal)**, and **`56–60 g` (heavy)**.
2. **Concrete Anvil & Release Mechanism:** Flat troweled concrete/steel slab target; zero-spin electro-release/burn-cord drop fixture allowing exact repeatable release heights (`4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24 ft`) and repeatable **`face`, `edge`, `corner`, and `oblique (22°/37°)`** preset drop orientations.
3. **High-Speed Video & Shock Telemetry:** `>= 1,000–2,000 fps` side camera w/ calibration scale to measure outer frame crush stroke ($\delta_{\text{cage}}$), rebound COR, and contact duration; plus inert dummy `50 g` triaxial accelerometer (`±500 G`, `>= 10 kHz`) on the first sacrificial drop at each height increment before risking a real raw egg!

### Sequential Drop Matrix

| Unit | Config (`P2` + Cushion + Hardware) | Target Egg Masses | Progressive Heights & Orientations | Pass Gate / Calibration Decision |
| :--- | :--- | :---: | :--- | :--- |
| **`P2_TOPO_DUAL_SERP_FINAL`** (`n=2`) | `56.40 g` PA12 + `8.19 g` Serp Tuned + `1.0 g` = `65.59 g` prot (reconciled) | Dummy `50 g` accel -> Real `50 g` -> Real `42 g` & `58 g` | `8 -> 12 -> 16 -> 18 -> 20 ft` across **Face, Edge, Corner** (`2+` drops per cage if plastic damage `< 5%`) | Confirm peak dummy `G <= 115 G`, `corner` crush `< 60 mm` (no `shell_overshoot`), and intact raw egg at **`>= 16–20 ft`**. Check critical `corner` bottoming onset predicted near `24 ft` (`259.4 G` / `1.33 mm` overshoot). |
| **`P2_TOPO_DUAL_TENS_FINAL`** (`n=2`) | `61.53 g` PA12 + `4.84 g` Tens Tuned + `1.0 g` = `67.37 g` prot (reconciled) | Dummy `50 g` accel -> Real `50 g` -> Real `58–60 g` heavy egg | `8 -> 12 -> 16 -> 18 -> 20 ft` across **Face, Edge, Corner** | Test predicted superior `60 g` robustness (`20 ft` across all `40–60 g` bins in sim: `P_mean = 0.1900`, `P60 = 0.1604`). Verify whether tuned tensegrity avoids bottoming on `58–60 g` eggs. |
| **`P2_AEGIS_V2_ALT`** (`n=1`) | `41.66 g` PA12 + `4.60 g` Tens + `1.0 g` = `47.26 g` prot (reconciled) | Dummy `50 g` accel -> Real `50 g` | `8 -> 10 -> 12 -> 14 ft` (**Face, Edge, Corner**) | Benchmark real egg survival at **`90.7 G`** predicted `14 ft` ceiling (`0.1541 ft/g`) and compare lightweight stiffness retention vs `TOPO_DUAL`. |
| **`P2_BCCZ_SERP_FINAL`** (`n=1`) | `34.28 g` PA11 + `8.06 g` Serp + `1.0 g` = `43.34 g` prot | Dummy `50 g` accel -> Real `50 g` | `6 -> 8 -> 10 -> 12 ft` (**Face, Edge, Corner**) | Benchmark empirical PA11 ductility (`elongation 35%`) vs PA12 MJF and check `-15%` cushion soft sensitivity noted in audit (`80.55%` when `-15%`). |

---

## Model-Calibration & Competition Lock-In Gates

1. **Gate 1 (After Coupons C1/C2/C5 + TPU Quasi-Static):** Update `PA12_MJF` / `TPU_95A` constants in `materials/materials_db.json`; re-run `scripts/run_official_score_optimization.py --resume` using measured $\sigma_y, E, \zeta$, and $F_{\text{plat}}$ prior to committing final competition MJF prints.
2. **Gate 2 (After Dummy-Egg Accel Drop @ `12–16 ft`):** Compare measured high-speed crush stroke ($\delta_{\text{cage, exp}}$) and peak `G` against OpenCourant `subdivide=2` traces. If measured `G` exceeds simulation by `> +15%` (cushion stiffer or strut buckling softer than modeled), retune `tpu_plateau_scale` cleanly in `cad/cushion_specimens.py` (`arm_scale`) — reprinting only a `₹26–63` TPU insert in `< 5 hours` rather than re-printing the `PA12` outer cage!
3. **Competition Lock-In Rule:** Final live IIT Guwahati entry (`P1 + P2`) locks **only** on the pair demonstrating `3/3` zero-fracture real-egg drops (`Face`, `Edge`, `Corner`) at the target competition drop height plus verified `15 s` UTM hold on its exact paired `P1` cube.
