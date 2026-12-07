# ICAMC 2027 — Final Minimum Viable Physical Manufacturing Shortlist

**Manifest Source:** [manufacturing_manifest.json](../outputs/manufacturing_packages/manufacturing_manifest.json)  
**Primary Generator:** [prepare_manufacturing_packages.py](../scripts/prepare_manufacturing_packages.py)  
**Geometry Verification:** `100%` of exported STL files verified `is_watertight = True` and `n_components = 1` via Manifold3D and `trimesh`. All physical masses and capacities remain computational CAD/FEA predictions pending 3D printing, metrology, UTM compression, and drop-tower testing.

---

## 1. Strategic Architecture Selection (Paired P1 + P2 Decision Matrix)

To satisfy the ICAMC 2027 requirement that Prototype 1 (Stage 1/2 compression) and Prototype 2 (Stage 3 egg-drop) share the same fundamental structural architecture while maximizing the **official Stage 3 competition score** $P = H_{\text{ft}} / (m_{\text{protector}} + m_{\text{egg}})$:

| Role | Common Architecture | P1 Compression Package | P2 Egg-Drop Package(s) | Material & Process | Reconciled P2 Total (50 g Egg) | Reconciled OC Score $P_{50}$ |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: |
| **Primary Paired Track (Rank #1)** | **`TOPO_DUAL`** | [`P1_TOPO_DUAL_PA12`](../outputs/manufacturing_packages/P1_TOPO_DUAL_PA12/P1_TOPO_DUAL_PA12.stl) | [`P2_TOPO_DUAL_SERP_FINAL`](../outputs/manufacturing_packages/P2_TOPO_DUAL_SERP_FINAL/P2_TOPO_DUAL_SERP_FINAL_cage.stl) (#1 Track), [`P2_TOPO_DUAL_TENS_FINAL`](../outputs/manufacturing_packages/P2_TOPO_DUAL_TENS_FINAL/P2_TOPO_DUAL_TENS_FINAL_cage.stl) (Alt Cradle) | `PA12_MJF` cage + `TPU_95A` / `PEBA_SLS` cushion | `115.59 g` / `117.37 g` | **`0.2076`** / **`0.1874` ft/g** |
| **Low-G / Compact Backup (`AEGIS_V2`)** | **`AEGIS_V2`** | [`P1_PAIR_AEGIS_V2`](../outputs/manufacturing_packages/P1_PAIR_AEGIS_V2/P1_PAIR_AEGIS_V2.stl) | [`P2_AEGIS_V2_ALT`](../outputs/manufacturing_packages/P2_AEGIS_V2_ALT/P2_AEGIS_V2_ALT_cage.stl) (lowest `90.6 G` egg decel) | `PA12_MJF` cage + `tensegrity` cushion | `97.26 g` | `0.1851` ft/g (`18 ft` single / `16 ft` rep) |
| **Ductile / High-Load FDM Backup (`BCCZ`)** | **`BCCZ`** | [`PARETO-150G-BCCZ`](../outputs/manufacturing_packages/PARETO-150G-BCCZ/PARETO-150G-BCCZ.stl) | [`P2_BCCZ_SERP_FINAL`](../outputs/manufacturing_packages/P2_BCCZ_SERP_FINAL/P2_BCCZ_SERP_FINAL_cage.stl) | `PLA_STD` (P1) / `PA11_SLS` (P2) | `93.34 g` | `0.1286` ft/g (`12 ft`) |
| **Control & Reference Archive** | **`OCTET` / `FCC`** | [`OCT-BASE-001`](../outputs/manufacturing_packages/OCT-BASE-001/OCT-BASE-001.stl), [`PARETO-100G-FCC`](../outputs/manufacturing_packages/PARETO-100G-FCC/PARETO-100G-FCC.stl) | *P1 baselines only* | `PLA_STD` FDM | — | — |

---

## 2. Complete 8-Group Physical Manufacturing Batch (`18` Packages, `24` Manifest Items)

### Group A — Prototype 1 Compression Cubes (`100 × 100 × 100 mm`, w/ Top Insertion Plug)

| Package ID | Material / Process | Net CAD Mass (g) | OrcaSlicer Mass (g) | Print Time (h) | Est. Filament Cost (INR) | Predicted P1 Stiffness / Peak (`C3D8I`) | Files (`STL`, `Plug STL`, `STEP`, `3MF`) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`P1_TOPO_DUAL_PA12`** | `PA12_MJF` (MJF / SLS) | `71.36` | `67.65` (ref) | `11.82` | `575.0` | Exact-STL `C3D8I K = 3,138.08 N/mm`, `NL Peak = 3,738.8 N` (`381.3 kgf`) | [STL](../outputs/manufacturing_packages/P1_TOPO_DUAL_PA12/P1_TOPO_DUAL_PA12.stl), [Plug](../outputs/manufacturing_packages/P1_TOPO_DUAL_PA12/P1_TOPO_DUAL_PA12_plug.stl), [STEP](../outputs/manufacturing_packages/P1_TOPO_DUAL_PA12/P1_TOPO_DUAL_PA12.step), [3MF](../outputs/manufacturing_packages/P1_TOPO_DUAL_PA12/P1_TOPO_DUAL_PA12.3mf) |
| **`P1_PAIR_AEGIS_V2`** | `PA12_MJF` (MJF / `ASA_FDM`) | `92.70` | `87.48` (ref) | `18.51` | `743.6` | `P99_lin = 13,023.2 N`, `beam_onset = 779.36 N` | [STL](../outputs/manufacturing_packages/P1_PAIR_AEGIS_V2/P1_PAIR_AEGIS_V2.stl), [Plug](../outputs/manufacturing_packages/P1_PAIR_AEGIS_V2/P1_PAIR_AEGIS_V2_plug.stl), [STEP](../outputs/manufacturing_packages/P1_PAIR_AEGIS_V2/P1_PAIR_AEGIS_V2.step), [3MF](../outputs/manufacturing_packages/P1_PAIR_AEGIS_V2/P1_PAIR_AEGIS_V2.3mf) |
| **`PARETO-150G-BCCZ`** | `PLA_STD` (FDM 0.4 mm, 4 loops) | `132.75` | `123.60` | `21.90` | `136.0` | `K = 12,793.5 N/mm`, `NL Peak = 25,391.2 N` (`14,219.1 N` audited 15 s) | [STL](../outputs/manufacturing_packages/PARETO-150G-BCCZ/PARETO-150G-BCCZ.stl), [Plug](../outputs/manufacturing_packages/PARETO-150G-BCCZ/PARETO-150G-BCCZ_plug.stl), [STEP](../outputs/manufacturing_packages/PARETO-150G-BCCZ/PARETO-150G-BCCZ.step), [3MF](../outputs/manufacturing_packages/PARETO-150G-BCCZ/PARETO-150G-BCCZ.3mf) |
| **`PARETO-100G-FCC`** | `PLA_STD` (FDM 0.4 mm, 4 loops) | `100.41` | `95.01` | `19.25` | `104.5` | `K = 12,250.6 N/mm`, `NL Peak = 20,217.8 N` (`6.96–11.20 kN` audited) | [STL](../outputs/manufacturing_packages/PARETO-100G-FCC/PARETO-100G-FCC.stl), [Plug](../outputs/manufacturing_packages/PARETO-100G-FCC/PARETO-100G-FCC_plug.stl), [STEP](../outputs/manufacturing_packages/PARETO-100G-FCC/PARETO-100G-FCC.step), [3MF](../outputs/manufacturing_packages/PARETO-100G-FCC/PARETO-100G-FCC.3mf) |
| **`OCT-BASE-001`** | `PLA_STD` (FDM Control, 4 loops) | `131.15` | `122.93` | `22.08` | `135.2` | Baseline Uniform Octet Reference | [STL](../outputs/manufacturing_packages/OCT-BASE-001/OCT-BASE-001.stl), [Plug](../outputs/manufacturing_packages/OCT-BASE-001/OCT-BASE-001_plug.stl), [STEP](../outputs/manufacturing_packages/OCT-BASE-001/OCT-BASE-001.step), [3MF](../outputs/manufacturing_packages/OCT-BASE-001/OCT-BASE-001.3mf) |

---

### Group B — Prototype 2 Egg-Drop Outer Cages (CAD-vs-Simulation Reconciled)

> [!NOTE]
> **Desktop OrcaSlicer Build-Volume Note:** All four Prototype 2 spherical cages have bounding envelopes between `259.9 mm` and `297.5 mm`, which exceed the default `250 × 250 mm` OrcaSlicer desktop FDM bed (`slicer_mass_g: null` in manifest). Print these parts on industrial **`>= 320 mm`** powder-bed **PA12 MJF** (`HP Jet Fusion 4200/5200`) or **PA11 SLS** (`EOS P396`), where powder bed self-supporting eliminates support scarring and yields isotropic strut fusion.

| Package ID | Source Candidate | Material / Process | Bounds (mm) | Reconciled Sim Mass (g) | Net CAD Mass (g) | CAD vs Sim Delta | Cushion + Hardware (g) | Total 50 g Assy (g) | CAD-OC $H_{50}$ (ft) | CAD-Reconciled $P_{50}$ (ft/g) | Files |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`P2_TOPO_DUAL_SERP_FINAL`** | `OPT4_01` | `PA12_MJF` | `292.9 × 293.0 × 293.2` | `56.40` | **`56.40`** | `0.0%` | `8.19 + 1.00` | **`115.59`** | `24.0` | **`0.2076`** | [STL](../outputs/manufacturing_packages/P2_TOPO_DUAL_SERP_FINAL/P2_TOPO_DUAL_SERP_FINAL_cage.stl), [STEP](../outputs/manufacturing_packages/P2_TOPO_DUAL_SERP_FINAL/P2_TOPO_DUAL_SERP_FINAL_cage.step) |
| **`P2_TOPO_DUAL_TENS_FINAL`** | `OPT4_02` | `PA12_MJF` | `297.2 × 297.3 × 297.6` | `61.53` | **`61.53`** | `0.0%` | `4.84 + 1.00` | **`117.37`** | `22.0` | **`0.1874`** | [STL](../outputs/manufacturing_packages/P2_TOPO_DUAL_TENS_FINAL/P2_TOPO_DUAL_TENS_FINAL_cage.stl), [STEP](../outputs/manufacturing_packages/P2_TOPO_DUAL_TENS_FINAL/P2_TOPO_DUAL_TENS_FINAL_cage.step) |
| **`P2_AEGIS_V2_ALT`** | `OPT4_06` | `PA12_MJF` | `259.9 × 259.9 × 259.9` | `41.66` | **`41.66`** | `0.0%` | `4.60 + 1.00` | **`97.26`** | `18.0` (`16` rep) | `0.1851` | [STL](../outputs/manufacturing_packages/P2_AEGIS_V2_ALT/P2_AEGIS_V2_ALT_cage.stl), [STEP](../outputs/manufacturing_packages/P2_AEGIS_V2_ALT/P2_AEGIS_V2_ALT_cage.step) |
| **`P2_BCCZ_SERP_FINAL`** | `HIST_BCCZ_SERP_AUDIT` | `PA11_SLS` | `271.4 × 271.4 × 271.4` | `34.28` | **`34.28`** | `0.0%` | `8.06 + 1.00` | `93.34` | `12.0` | `0.1286` | [STL](../outputs/manufacturing_packages/P2_BCCZ_SERP_FINAL/P2_BCCZ_SERP_FINAL_cage.stl), [STEP](../outputs/manufacturing_packages/P2_BCCZ_SERP_FINAL/P2_BCCZ_SERP_FINAL_cage.step) |

*CAD-to-FEA Parity Resolved (`0.0%` delta):* After repairing the oversized inner-bay boolean sphere clip (`CAD_FEA_RECONCILIATION_REPORT.md`) so all `186` lattice struts remain intact (`20`-gon for `TOPO_DUAL`, `24`-gon for `AEGIS_V2`), OpenCourant runs directly at exact net CAD mass (`< 0.11%` total solver mass balance residual) with zero phantom clamping. See [PRINTING_QUOTATION_PACKAGE/QUOTE_BOM_SUMMARY.csv](../PRINTING_QUOTATION_PACKAGE/QUOTE_BOM_SUMMARY.csv) for vendor print copies.

---

### Group C — Material Calibration Coupons (`PA12_MJF` / `PA11_SLS` Witness Batch)

Print **`5× XY` flat + `5× Z` upright** tensile bars and **`5×`** compression/sub-lattice blocks inside the *exact same powder cake/build job* as Prototype 1 & Prototype 2:

| Coupon ID | Standard / Geometry | Bounds (mm) | Volume ($\text{mm}^3$) | Net CAD Mass (`PA12` / `PA11`) | Slicer Ref (g) | Files |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`C1_ASTM_D638_TYPE_IV`** | ASTM D638 Type IV Dogbone | `115.0 × 19.0 × 3.2` | `3,995.7` | `4.00 / 4.07` | `4.83` | [STL](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C1_ASTM_D638_TypeIV_tensile.stl), [STEP](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C1_ASTM_D638_TypeIV_tensile.step), [3MF](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C1_ASTM_D638_TypeIV_tensile.3mf) |
| **`C2_ASTM_D695_CYLINDER`** | ASTM D695 Cylinder (`D=12.7`, `H=25.4`) | `12.7 × 12.7 × 25.4` | `3,216.3` | `3.22 / 3.28` | `3.81` | [STL](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C2_ASTM_D695_compression_cyl.stl), [STEP](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C2_ASTM_D695_compression_cyl.step), [3MF](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C2_ASTM_D695_compression_cyl.3mf) |
| **`C5_BCCZ_2X2X2_BLOCK`** | `2×2×2` BCCZ Sub-Lattice (`d=2.0 mm`) | `40.0 × 40.0 × 40.0` | `7,484.8` | `7.48 / 7.63` | `8.67` | [STL](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C5_BCCZ_2x2x2_40mm_block.stl), [STEP](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C5_BCCZ_2x2x2_40mm_block.step), [3MF](../outputs/manufacturing_packages/CALIBRATION_COUPONS/C5_BCCZ_2x2x2_40mm_block.3mf) |

---

### Group D — Internal Elastomer Cushion Specimens (`TPU_95A` FDM / `PEBA_SLS`)

| Cushion Package ID | Variant / Arm Scale | Bounds (mm) | CAD Mass (`TPU_95A` / `PEBA_SLS`) | TPU 95A FDM Print Time | Est. Cost (INR) | Files |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`TPU_CUSHION_SERPENTINE_TUNED`** | Tuned w/ `OPT4_01` (`arm_scale = 1.092`) | `76.4 × 76.4 × 76.4` | `8.98 g` / `7.65 g` | `5.25 h` | `63.2` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_serpentine_tuned.stl), [STEP](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_serpentine_tuned.step), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_serpentine_tuned.3mf) |
| **`TPU_CUSHION_TENSEGRITY_TUNED`** | Tuned w/ `OPT4_02` (`arm_scale = 1.083`) | `53.3 × 53.3 × 53.3` | **`5.31 g` / `4.52 g`** | `2.33 h` | `26.2` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_tensegrity_tuned.stl), [STEP](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_tensegrity_tuned.step), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_tensegrity_tuned.3mf) |
| **`TPU_CUSHION_SERPENTINE`** | Baseline (`arm_scale = 1.0`) | `76.2 × 76.2 × 76.2` | `8.70 g` / `7.41 g` | `4.45 h` | `52.9` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_serpentine.stl), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_serpentine.3mf) |
| **`TPU_CUSHION_TENSEGRITY`** | Baseline (`arm_scale = 1.0`) | `53.0 × 53.0 × 53.0` | `5.23 g` / `4.46 g` | `2.23 h` | `24.7` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_tensegrity.stl), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_tensegrity.3mf) |
| **`TPU_CUSHION_HONEYCOMB`** | Ablation (`arm_scale = 1.0`) | `48.6 × 48.7 × 61.2` | `12.13 g` / `10.33 g` | `4.71 h` | `57.0` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_honeycomb.stl), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_honeycomb.3mf) |
| **`TPU_CUSHION_GYROID`** | Ablation (`arm_scale = 1.0`) | `87.4 × 87.4 × 71.9` | `17.36 g` / `14.79 g` | `18.40 h` | `133.7` | [STL](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_gyroid.stl), [3MF](../outputs/manufacturing_packages/TPU_CUSHIONS/tpu_cushion_gyroid.3mf) |

---

## 3. Assembly Bill of Materials (BOM) & Fabrication Guidelines

1. **Retention Hardware Allowance (`fittings = 0.80 g`, `adhesive = 0.20 g`):**
   - `8×` mini ultra-light braided UHMWPE / Vectran retention cords (`0.10 g` total each node-to-cradle tether) or `2×` nylon cable micro-ties (`0.40 g` each) locking the internal elastomer cradle arms symmetrically to the inner lattice bay nodes (`R = 67.5–75.3 mm`) so zero rattling occurs prior to release.
   - `0.20 g` flexible cyanoacrylate / urethane tack bead anchoring the split cradle ring after egg loading (**never bond directly onto the raw chicken eggshell**; cushion grips frictionally).
2. **Prototype 1 Print Orientation & Tolerance Check:**
   - Orient `P1_*` cubes with the **top insertion plug facing `+Z`**; clean removable plug flange ledge (`0.20 mm` radial clearance) with compressed air / `220`-grit deburring before fitting so top steel UTM platen bears evenly on both outer frame and plug crown.
3. **Powder Drainage & Post-Processing (MJF / SLS):**
   - Thinner struts (`2.02–2.36 mm` nominal) must receive dual air-blasting + glass-bead media blasting on internal bays; inspect strut diameters with digital calipers (`±0.08 mm` tolerance) across `X/Y` and `Z` directions and record dry specimen mass on a `0.01 g` analytical scale before mechanical testing.
4. **Egg Loading Access & Seal:**
   - Load `40–60 g` raw chicken egg (pre-weighed to `0.01 g`, candlestick-inspected for hairline shell flaws, equator diameter measured) via the top access aperture into the centered `TPU/PEBA` cradle, close the top retention tether, and weigh the **complete assembled drop unit** prior to every drop test.
