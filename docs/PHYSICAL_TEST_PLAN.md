# ICAMC 2027 — Physical Testing & Validation Protocol

**Project:** ICAMC 2027 3D Printed Lightweight Cage Design Challenge (IIT Guwahati)  
**Scope:** End-to-end physical test SOP covering Stage 1 compression (`Prototype 1`), Stage 2 egg-drop concrete impact (`Prototype 2`), TPU cushioning trials, calibrated eggshell screening, instrumentation, and safety gates prior to IIT Guwahati submission.

> [!CAUTION]
> **Compression & Impact Safety Protocol:** Rigid polymers (`PLA`, `ASA`, `PC-ABS`) loaded past `400–1,000+ kgf` release stored elastic strain energy violently via brittle strut shattering. Always perform high-load compression testing inside an enclosed **polycarbonate blast shield / UTM safety cage** wearing ANSI Z87.1 impact goggles, and restrict laboratory drop-test zones to **zero bystanders within a 4 m concrete splash radius**.

---

## 1. Pre-Test Inspection & Physical Quality Gate (Mandatory for Every Print)

Before any prototype enters a Universal Testing Machine (UTM) or drop fixture:
1. **Mass Measurement:** Weigh structural cage, removable top plug/door, and TPU cradle separately on a calibrated **`0.01 g` balance**. Reject or re-print if mass deviates `> 4%` from OrcaSlicer G-code forecast (indicates under-extrusion, partial clog, or moisture voids).
2. **Dimensional Envelope Verification:** Measure all 3 outer axes (`Lx, Ly, Lz`) with digital calipers (`0.01 mm` resolution) across centerlines and corners:
   - Prototype 1 **must pass a rigid `100.0 x 100.0 x 100.0 mm` go/no-go gauge box** (verify outer dimensions `<= 100.0 mm` including brim cleanup!).
   - Verify internal cavity fits a **`>= 50.5 mm` spherical go-gauge** AND physically test **3 fresh medium hen eggs (`42–44 mm` equator, `55–58 mm` length, `45–55 g`)** for zero rattling, zero hard-rib pinching, and smooth plug closure.
3. **Visual Defect Audit:** Inspect with `5x` loupe for missing layers, Z-seam gaps, stringing bridging inside hollow struts, or corner warp (`> 0.3 mm` platen lift -> reject, affects edge load sharing severely!).

---

## 2. Stage 1 Compression Prototype Test Protocol (Prototype 1)

### 2.1 Candidate Test Order (Lowest Risk -> Finalists)
1. **Control Baseline (`OCT-BASE-001`, ~133 g PLA_STD):** Validates setup, UTM load-cell zeroing, dial indicator egg clearance gauge, and establishes baseline experimentally verified ratio (`~3.0–4.0 kgf/g` expected).
2. **`PARETO-150G-BCCZ` (~139 g PLA_STD) & `AEGIS_V2` Paired Leader (~77–84 g ASA/PA11):** Quantifies buckling plateau ductility vs brittle Z-split risk.
3. **`PARETO-100G-FCC` (~97.7 g PLA_STD):** Strictly audited peak vs sustained capacity verification (remember: Phase 3 forensic audit lowered valid 15 s capacity far below raw `20.2 kN` FEA reaction!).

### 2.2 Apparatus & Instrumentation
- **Load Frame:** Calibrated Servo-Hydraulic / Electromechanical UTM (`>= 30 kN` capacity, class 0.5 load cell) with parallel steel compression platens (`>= 120 x 120 mm`), **supervised by a qualified materials lab technician**.
- **Fallback Verification:** If testing prior to UTM slot with calibrated weights (stage video practice), use guided dead-weight stacking fixture with **lateral restraint guide rails** (never unguided barbell plates above `50 kgf`).
- **Egg Protection Telemetry:**
  - Place a sacrificial fresh egg (sealed inside a thin `0.05 mm` Ziploc bag to contain cleanup if crushed!) inside the cavity, OR during calibration runs place a **3D-printed Crushable Witness Ball (`50.5 mm` diameter wax/chalk ring or digital force-sensitive resistor FSR belt)** plus dial gauge measuring top-platen stroke `Delta_z`.

### 2.3 Loading Procedure (Proof-Hold & Destructive Failure Runs)
| Step | Load / Displacement Protocol | Measurements Logged | Pass / Acceptance Criterion |
| :--- | :--- | :--- | :--- |
| **Step 1 — Seating** | Pre-load `50 N (5 kgf)` @ `1.0 mm/min`; zero crosshead displacement & platen dial gauge. | Initial cage height `H0`, platen parallelism. | Gap under corners `< 0.15 mm`. |
| **Step 2 — Elastic Ramp** | Compress @ `1.5 mm/min` up to `50%` of audited allowable load (e.g., `4,000 N` on `PARETO-100G-FCC`, `3,200 N` on `AEGIS_V2`). | Force–displacement ($F$-$\delta$) slope ($K_{\text{exp}}$ vs FEA stiffness), audible acoustic clicks. | Linear slope within `±15%` of fine-mesh FEA; **zero visible cracks**. |
| **Step 3 — Mandatory 15 s Proof Hold** | Ramp to target competition hold load (`F_hold`) @ `1.5 mm/min`, **HOLD constant load for `15.0 s`** (video stopwatch in frame!). | Crosshead creep $\Delta \delta_{15\text{s}}$, cavity egg inspection after unload. | Hold maintained full `15.0 s`, zero strut snap, egg removed **100% intact (0 cracks)**. |
| **Step 4 — Progressive Destructive Check** *(Reserve duplicate print only)* | Continue monotonic loading (`2.0 mm/min`) to collapse / failure onset (`> 20%` load drop or cavity pinch). | Ultimate peak $F_{\max}$, failure mode (Z-interlayer split vs column Euler vs node peel), egg crush force. | Identifies exact safety margin $F_{\max} / F_{\text{hold}}$ so live final targets stay within **`75–80%`** of proven collapse. |

---

## 3. Prototype 2 Egg-Drop & Cushion Characterization Protocol

### 3.1 TPU Cushion & Eggshell Calibration Bench Checks (Non-Destructive First)
1. **Cushion Platen Press:** Compress each printed cushion type (`serpentine`, `gyroid`, `honeycomb`, `tensegrity`) inside a rigid test bay fixture using a `43 x 57 mm` wooden egg replica at `50 mm/min`. Log force vs travel until lock-up (`> 60 N` sudden slope inflection). Verify `bay_clearance` matches FEA spec.
2. **Eggshell Lot Baseline ($n = 6$ eggs):** Gently compress 3 eggs laterally (equator) and 3 longitudinally (pole) between flat rubber-faced vs bare steel plates (`1 mm/min`) to confirm the retail egg batch sits inside the `P53/P54` literature window (`24–33 N` bare equator, `45–55 N` pole).

### 3.2 Concrete Drop Tower Test Matrix (`Prototype 2`)
- **Surface:** Unpadded smooth/troweled architectural concrete floor slab (exact competition surface).
- **Drop Heights:** Step sequentially **`4 ft -> 6 ft -> 8 ft -> 10 ft -> 12 ft -> 16 ft -> 20 ft -> 24+ ft`**, logging both survival and failure thresholds.
- **Egg Prep:** Fresh chicken eggs weighed (`45–55 g`, length & equator measured with calipers, candled with flashlight prior to test to confirm **zero micro-hairline pre-cracks**), wrapped in a weightless (`0.6 g`) ultra-thin plastic liner for sanitary leak containment without adding cushioning.
- **Orientation Control:** Release from a low-friction **3-axis magnetic/electromagnetic pinch release tripod** set at:
  1. **Face drop (`0 deg`)**
  2. **Edge drop (`45 deg`)**
  3. **Corner / Apex drop (`54.7 deg / 45 deg`)**
  4. **Stage 2 Repeat Drop (`Drop #2` & `Drop #3` at `8 ft` / `12 ft`)** on the *same* un-repaired cage if plastic crush occurred, logging cumulative damage & survivability!

### 3.3 Impact Telemetry & Post-Drop Egg Inspection
1. **High-Speed Video (`>= 240 fps` smartphone + meter stick background):** Track impact velocity $v_0$, outer cage rebound height $h_{\text{reb}}$ ($\text{COR} = \sqrt{h_{\text{reb}}/h_0}$), dynamic cage crush depth, and secondary floor slap.
2. **Inertial Logging (Calibration Surrogate Egg):** Before risking real eggs at new heights (`>= 12 ft`), drop a **`50.0 g` 3D-printed dummy egg housing an `ADXL375` (`±200 G`, `3.2 kHz` SPI) / microcontroller logger** to log real peak acceleration ($G_{\text{peak}}$) and pulse duration ($\Delta t$, verifying open vs closed deceleration waveform against OpenCourant!).
3. **Post-Drop Fresh Egg Inspection:** Remove egg carefully; perform **bright LED candling inspection** in a darkened room + tissue wipe test. Record as **`PASS`** *only* if **zero radial cracks, zero hairline crazing, and zero membrane rupture** occur after full floor rest including secondary bounce.

---

## 4. Failure Documentation & Competition Go/No-Go Matrix

| Observed Test Result | Likely Root Cause | Corrective Redesign Loop |
| :--- | :--- | :--- |
| P1 cracks during 15 s hold at `< 70%` of FEA target | Low Z-interlayer fusion or unfilleted strut root stress riser | Shift to `PA11_SLS` or hot-printed `ASA_FDM` (`265 °C`, `0%` fan inside enclosure), raise fillet radius, adjust `sigma_t,Z` cutoff |
| P2 egg shatters at height where surrogate `G < 90 G` | Cushion local cell-wall contact imprint (point stress > `20.5 MPa`) or cradle rib bottom-out | Switch from `honeycomb` -> `gyroid` / `serpentine` conformal pad (`a_c >= 15.5 mm`) or enlarge bay radius `+3 mm` |
| P2 survives Drop #1 but fails Drop #2 at same height | Outer brittle PLA struts shattered completely in Drop #1 | Use tougher ductile `ASA_FDM` / `PA11_SLS` + bowed `AEGIS_V2` / `COSINE_CRUMPLE` spokes that plastic-hinge cleanly without snapping |
| Strong secondary floor bounce hits egg | High cage COR (`> 0.65`) or resonant spring rebound | Raise TPU cushion hysteresis (`damping_ratio`) & tune plastic plateau fraction (`PLASTIC WORK / KE0 >= 0.55`) |
