# ICAMC 2027 — Prototype Manufacturing & Slicing Guide

**Package Root:** `outputs/manufacturing_packages/` (`13` watertight hardware packages verified in `outputs/manufacturing_packages/manufacturing_manifest.json`)  
**Formats Included per Part:** Watertight `.stl` + Analytic/OCCT B-Rep `.step` + OrcaSlicer G-code `.3mf`

---

## 1. Complete Hardware Package Inventory

### 1.1 Prototype 1 — `100 x 100 x 100 mm` Compression Cubes (With Removable Egg Plug)

| Package ID | Role | Material | STL Watertight | Slicer Net Part Mass (g) | Plug Mass (g) | Print Time | Nozzle / Layer / Walls | Material Cost (INR) | Manufacturing Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`PARETO-100G-FCC`** | Phase 2 Sub-100 g Reference | `PLA_STD` | Yes | `95.01` | `~2.68` (`97.69` total) | `19h 15m` | `0.4 mm / 0.20 mm / 4 loops` | `104.5` | Tight Z-seam (`random` seam discouraged at sharp joints); requires hot nozzle (`215 °C`, reduced cooling) to prevent early Z-interlayer cracking. |
| **`PARETO-150G-BCCZ`** | **#1 Common-Arch Compression Leader** | `PLA_STD` | Yes | `123.60` | `~2.68` (`126.28` total) | `21h 54m` | `0.4 mm / 0.20 mm / 4 loops` | `136.0` | Balanced axial columns + diagonal shear ribs; most reliable FDM `PLA_STD` compression build (`< 0.1%` print defects). |
| **`OCT-BASE-001`** | Phase 1 Control Baseline | `PLA_STD` | Yes | `122.93` | `~2.22` (`125.15` total) | `22h 05m` | `0.4 mm / 0.20 mm / 4 loops` | `135.2` | Control calibration block for UTM compliance verification. |
| **`P1_PAIR_AEGIS_V2`** | Paired Leader (`AEGIS_V2` Hollow Tube) | `ASA_FDM` | Yes | `62.39` | `~2.2` | `12h 15m` | `0.4 mm / 0.20 mm / 4 loops` | `127.9` | Print inside enclosed chamber (`105 °C` bed, `260 °C` nozzle, `15%` fan max) to prevent corner warping; ductile failure mode. |
| **`P1_TOPO_DUAL_PA11`** | Paired `TOPO_DUAL` Leader | `PA11_SLS` | Yes | `68.99` *(w/ FDM equiv)* | `~2.5` | `11h 49m` *(FDM eq.)* | `PA11 SLS 100 µm / 0.20 eq` | `724.4` | Recommended on powder-bed **PA11 SLS** (`~185 °C` bed, `99%` density, zero support structures, isotropic Z-strength `~46 MPa`). |

### 1.2 Prototype 2 — Conformal Egg-Drop Exoskeletons (`> 200 mm` OD)

| Package ID | Architecture | Material | Recommended Process | Watertight | Net CAD / SLS Part Mass (g) | Slicer w/ FDM Supports (g) | FDM Slicer Time | Key Build Consideration |
| :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| **`P2_RANK1_EFFICIENCY`** (`236 mm` OD) | `topo_dual` | `PA11_SLS` | **Powder-Bed SLS** (`zero support waste`) | Yes | **`16.13`–`21.4`** *(w/ hub)* | `538.35` *(proves FDM supports infeasible!)* | `95h 42m` *(FDM)* | Open `236 mm` geodesic shell **MUST be SLS/MJF powder-bed printed** (self-supporting in unfused PA11 powder -> `~21.4 g` net cage!), OR split horizontally into two hemispherical halves on FDM with keyed lap joints. |
| **`P2_RANK1_HEIGHT`** (`269.2 mm` OD) | `bccz` | `PA11_SLS` | **Powder-Bed SLS** (`EOS P396 >=300 mm bed`) | Yes | **`35.13`–`73.34`** | `146.00` | `23h 01m` | Best drop survival (`16.0 ft` all-orient / `24.0 ft` best); requires `>= 300 mm` SLS chamber (or modular clip assembly) and careful loose-powder bead blasting inside bay vents. |
| **`P2_FCC`** (`208 mm` OD) | `fcc` | `PLA_STD` | FDM w/ tree supports | Yes | `53.48` *(solid-node export)* | `98.09` | `13h 04m` | Fits `256 x 256 mm` plate; fragile open-perimeter shear mechanism observed in explicit drop dynamics (`0.0 ft` all-orient rating — control reference only). |
| **`P2_BCCZ`** (`214 mm` OD) | `bccz` | `PLA_STD` | FDM w/ tree supports | Yes | `53.48` | `98.09` | `13h 04m` | Fits `256 x 256 mm` single-piece FDM plate; pairs with `PARETO-150G-BCCZ` as #1 all-FDM `PLA_STD` competition kit (`6.0 ft` all-orient / `12.0 ft` best). |

### 1.3 Alternative Inner Suspension Cushion Specimens (`TPU_CUSHIONS/`)

| Package ID | Morphology | Net CAD TPU 95A Mass (g) | PEBA SLS Equiv (g) | FDM w/ Support Filament (g) | Print Time (h) | Layer / Walls | Patch Radius (`a_c`) | Primary Trade-off |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`TPU_CUSHION_TENSEGRITY`** | Tri-axial pure tension tendons | **`5.21`** | `4.44` | `13.22` | `2h 34m` | `0.16 mm / 2` | `15.0 mm` | **#1 efficiency (`0.465 ft/g`, `90%` stroke)**; delicate `1.6 mm` spokes require careful organic tree-support removal with flush cutters. |
| **`TPU_CUSHION_SERPENTINE`** | 12 S-curved leaf spring ribs | **`8.70`** | `7.41` | `25.81` | `4h 27m` | `0.16 mm / 2` | `15.5 mm` | **Best ruggedness (`16.0 ft` w/ BCCZ, `0.173 ft/g` w/ egg)**; thick S-leaves peel cleanly from supports with zero tearing. |
| **`TPU_CUSHION_HONEYCOMB`** | 2.2 mm open hexagonal sleeve | `12.13` | `10.33` | `27.81` | `4h 42m` | `0.16 mm / 2` | `13.5 mm` | Crisp printability on direct-drive extruders; slightly higher local hex-cell wall stress (`15.5–17.4 MPa`). |
| **`TPU_CUSHION_GYROID`** | 6.5 mm conforming TPMS pad | `17.36` | `14.79` | `65.24` | `18h 24m` | `0.16 mm / 2` | **`18.5 mm`** | **Lowest eggshell tensile stress (`8.39–8.91 MPa`, `99.94% MC`)**; heavy `65 g` FDM support waste — strongly preferred via **PEBA SLS** if chosen. |

---

## 2. Critical Process Parameters & Print Preparation Checklist

### 2.1 Filament & Powder Conditioning
- **Pre-Dry Rigid Hydroscopic Spools (`PA11`, `ASA`, `PETG`, `TPU 95A`):** Bake `6–8 h` at `65 °C` (`TPU/PETG`) or `80 °C` (`ASA/PA`) and feed directly from an active **`< 20% RH`** drybox via PTFE tube. Wet `TPU` produces stringy micro-bubbles that halve tensile tear resistance on `tensegrity` bands!
- **Bed Adhesion & Warping Control (`100 mm` Cubes):** Clean textured PEI plate with `99% IPA`; apply a light coat of PVP glue stick / Magigoo (`ASA` at `105 °C` bed inside enclosed printer). Add a **`5 mm` outer brim (`0.2 mm` gap)** ONLY on the exterior footprint (remove flush with deburring tool so outer dimension stays `<= 100.0 mm`).

### 2.2 Process Settings (`OrcaSlicer`)
| Setting | Rigid Cubes (`PLA_STD` / `ASA_FDM`) | Cushions (`TPU 95A`) | Why |
| :--- | :---: | :---: | :--- |
| **Nozzle** | `0.40 mm` hardened steel | `0.40 mm` direct drive (`retractions <= 0.8 mm @ 25 mm/s`) | Avoids TPU buckling inside extruder gear path |
| **Layer Height** | `0.20 mm` | `0.16 mm` | Improves Z-surface finish on curved TPU leaves |
| **Infill** | **`100%` Rectilinear**, `4` wall loops (`Cubes`) / `3` (`P2`) | **`100%` Concentric/Rectilinear**, `2` wall loops | Ensures zero sparse internal voids in thin load struts |
| **Print Speed** | `PLA: 120/180 mm/s`; `ASA: 90/140 mm/s` | **`35 mm/s` uniform** (outer & inner) | Constant volumetric flow stabilizes interlayer welding in TPU & ASA |
| **Part Cooling Fan** | `PLA: 60%` (bridges `80%`); `ASA: 10–15%` | `TPU: 50%` | Lower `PLA` / `ASA` fan boosts **Z-interlayer weld strength (`+20–35%`)** crucial for `PARETO-100G-FCC` |
| **Seam Position** | **`Aligned`** (rear face, NOT `Random`) | `Nearest` | Prevents random Z-notch pores around thin `1.6 mm` struts |

---

## 3. Prototype 1 & Prototype 2 Post-Processing & Egg Assembly

1. **Prototype 1 (`100 mm` Cube + Plug):**
   - Lightly sand top platen contact rim with `400-grit` paper on a dead-flat granite/glass sheet until plug flange sits **`<= 0.10 mm` flush** with top bearing plate (no proud edge catching the UTM platen!).
   - Verify removable plug clearance (`0.25 mm` radial margin); secure plug during vertical loading with zero adhesive (or small reversible quarter-turn friction nub per Stage 1 rules).
2. **Prototype 2 (`Exoskeleton + Suspended Egg Cradle`):**
   - For **`PA11_SLS`** cages (`P2_RANK1_EFFICIENCY` / `P2_RANK1_HEIGHT`): inspect all radial nodes under bright backlight to ensure zero un-removed sintered powder pockets remain in the `60–67.5 mm` central bay.
   - Insert fresh medium egg gently into upper access port of the TPU suspension cushion (`serpentine` leaves spread elastically; `tensegrity` collar wraps equator cleanly), then anchor outer radial cushion arms onto the 12 inner hub vertices of the P2 bay using thin `PA/TPU` retention loops (`~0.8 g`) so the egg remains centered under **3-axis tumble**.
   - **Final Pre-Drop Check:** Shake cage gently by hand — verify **zero audible egg rattle** and verify **minimum `>= 22 mm` radial clearance** between outer TPU sleeve and nearest rigid lattice strut edge before any drop above `4 ft`.
