# ICAMC 2027 Phase 4 Final Report — Official Score Recovery, Simulation Credibility Audit & Paired Optimization

**Project Scope:** Resumption from commit `40f05b0` under strictly corrected **ICAMC 2027 Official Competition Scoring**, independent OpenCourant / CalculiX credibility auditing, persistent SQLite Optuna optimization across `{40, 45, 50, 55, 60} g` eggs, and CAD-to-simulation manufacturing reconciliation.  
**Motto:** *DESIGN TO WIN. SIMULATE TO VERIFY. TEST TO PROVE.*  
**Important Disclaimer:** Every performance figure in this report is a computational FEA, explicit impact, or CAD/slicer prediction. Physical fabrication, ASTM coupon testing, UTM 15-second holds, and concrete drop-tower tests are required before claiming validated competition performance.

---

## 1. Executive Summary

Resuming Phase 4 surfaced two compounding distortions in prior rankings:
1. **Denominator Bug (Official Score vs Cage-Only Efficiency):** Nine codebase locations optimized or ranked Prototype 2 designs by $H / m_{\text{protector}}$ (omitting the `40–60 g` raw chicken egg and retention fittings), artificially rewarding ultra-light `22–26 g` frames (`P4-01-AEGIS-ASA_FDM` at `0.3514` cage-only vs only `0.1099 ft/g` actual; `OPT_01_topo__tens` at `0.4647` cage-only vs `0.1583 ft/g` actual) over stronger frames capable of surviving taller drops. Full details and all `51` historical recalculations are documented in [OFFICIAL_SCORE_AUDIT.md](OFFICIAL_SCORE_AUDIT.md) and [CORRECTED_CANDIDATE_LEADERBOARD.csv](../optimization/CORRECTED_CANDIDATE_LEADERBOARD.csv).
2. **Buckling & Contact Credibility Bugs (Simulation Audit):** Independent auditing of `explicit_audit.py` and `eggshell_model.py` uncovered four non-conservative artifacts in prior explicit runs: (a) `/PROP/TYPE3` beam end-release flags `"111 111"` (pinned hinges) + single-element struts masked real midspan Euler buckling collapse ($P_{\text{cr}} = \pi^2 EI/L^2$) of ultra-thin `1.36–1.45 mm` shells; (b) over-damped spring viscosity ($\zeta = 0.16$) hid bottoming spikes; (c) un-bounded Reissner patch attenuation allowed up to `7×` stress knockdown at `223 G`; and (d) missing lower-bay pinch / force-lockup detection.

After refactoring the entire optimization stack onto:
$$P_{\text{official}} = \frac{H_{\text{survived, ft}}}{m_{\text{outer\_cage}} + m_{\text{cushion}} + m_{\text{fittings}} + m_{\text{adhesive}} + m_{\text{egg}}}$$
with **`0.80 g` fittings + `0.20 g` adhesive**, **rigid fused `/PROP/TYPE3` joints (`"000 000"`)**, **2-element strut subdivision (`subdivide_per_strut = 2`)**, calibrated **`zeta = 0.06`**, and **exact exported watertight STL net CAD masses**, **`TOPO_DUAL` (`PA12_MJF`)** emerged decisively as the **#1 Paired P1+P2 Architecture**:
- **`P2_TOPO_DUAL_SERP_FINAL` (`OPT4_01`)**: `45.65 g` CAD cage + `8.19 g` tuned serpentine + `1.00 g` hardware + `50 g` egg = **`104.84 g`** total -> **`20.0 ft` all-orientation (`0.1908 ft/g` CAD-reconciled @ 50 g; `0.1862 ft/g` mean over `40–60 g`)**.
- **`P2_TOPO_DUAL_TENS_FINAL` (`OPT4_02`)**: `50.96 g` CAD cage + `4.84 g` tuned tensegrity + `1.00 g` hardware + `50 g` egg = **`106.80 g`** total -> **`20.0 ft` all-orientation (`0.1873 ft/g` CAD-reconciled @ 50 g; `0.1900 ft/g` best mean over `40–60 g`, holding `20.0 ft` even on `60 g` eggs!)**.
- Paired **`P1_TOPO_DUAL_PA12`** cube (`71.36 g` CAD) verified in CalculiX `C3D8I` linear FEA at `K = 6,035.8 N/mm`, `P99_lin = 10,395.9 N`, and `0.905 mm` inward cavity deflection at `1 mm` platen compression.

---

## 2. Task 4 — Simulation Credibility Audit & Physics Corrections

1. **Eggshell Fracture Calibration ([eggshell_model.py](../simulations/eggshell_model.py)):**
   - Benchmarked directly against empirical quasi-static rupture data (`P54`: Z-equator rupture `24.57–29.28 N`; `P53`: `19.9 MPa` tensile strength).
   - Fixed the unbounded Reissner contact-patch attenuation exponent by imposing a physically grounded `0.24` attenuation floor (`dist_atten = max(0.24, 1.0 / (1.0 + 0.42 * (max(0.0, mu - 0.55) ** 0.90)))`), eliminating prior `~7×` stress suppression so high-G pre-audit impacts (`223.5 G / 109.6 N`) drop below `35%` predicted survival rather than reporting false `96%` safety.
2. **Rigid Frame Joints & Midspan Euler Buckling (`subdivide_per_strut = 2` in [explicit_audit.py](../simulations/impact/explicit_audit.py)):**
   - Fixed the `/PROP/TYPE3` beam end-release card from `"   111 111         0"` to **`"   000 000         0"`** so fused 3D-printed lattice joints transfer bending moment accurately, and split every lattice strut into `>= 2` explicit elements (`372–444` beams at `2×`, `522–666` at `3×`).
   - *Immediate Discovery:* Historical ultra-light `1.45 mm` shell `HIST_TOPO_TENS_AUDIT` (`OPT_01_topo__tens`, `25.82 g`) collapsed from its previously optimistic `12 ft` down to **`4.0 ft` (`0.0528 ft/g`)** once midspan buckling was resolved, while `HIST_BCCZ_SERP_AUDIT` (`OPT_11_bccz_serp`, `42.53 g`) dropped from `16 ft` to **`10.0 ft` (`0.1081 ft/g`)**.
3. **Viscous Damping (`zeta = 0.06`) & Pinch / Lock-Up Safeguards:**
   - Reduced spring viscous damping from `0.16` to elastomer-realistic **`0.06`** (eliminating `+42 G` spurious viscous impact spikes at low heights and false stroke suppression at `12–16 ft`), and added explicit lower-bay node pinch tracking (`bay_overshoot_mm > 0`) + plateau force-lockup (`ratio > 1.85`) diagnostics.
4. **3× Mesh Convergence, Oblique Drops, `±15%` Uncertainty & Repeated Drops:**
   - Top finalists (`OPT4_01..OPT4_04`, `OPT4_06`) show tight convergence between `2×` and `3×` beam discretization (`97.62–99.33%` MC survival), pass all three arbitrary oblique impact orientations (`(22°,17°)`, `(68°,31°)`, `(37°,73°)` at `97.86–99.67%` MC), maintain `0.000–0.016%` non-physical numerical energy gain, and remain `>= 95.32%` intact under `+15%` stiff variation. *(Note: thinner `PA11_SLS` / `ASA_FDM` cushions in `OPT4_03` / `OPT4_04` bottomed out under `-15%` soft variation -> motivating paired `±0.08` arm_scale buffer).*

---

## 3. Persistent Official-Score Optuna Optimization (`32` Trials, `{40..60} g` Egg Sweep)

Resumable SQLite search (`optimization/optuna_official_score.db`, `32` trials / `29` valid, `2,069.8 s`) evaluated buckled-resolved designs across `topo_dual`, `aegis_v2`, `bccz`, `cosine_crumple`, `helical_vortex` and `{PA12_MJF, PA11_SLS, ASA_FDM}`:

| Rank | Candidate ID | Arch / Mat / Cushion | Outer Dia (mm) | Cage / Cush / Tot50 (g) | $H$ (`40/45/50/55/60` g) ft | $P_{50}$ (Sim) | Mean $P_{40\text{–}60}$ | $P_{60}$ | 3× Mesh MC% | CAD-Reconciled $P_{50}$ |
| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **#1** | **`OPT4_01_TOPO_SERP_PA12_MJF`** | `topo_dual` / `PA12_MJF` / `serpentine` | `290.6` | `53.89 / 8.19 / 113.08` | `24 / 24 / 20 / 20 / 16` | **`0.1769`** | `0.1862` | `0.1300` | `98.09%` | **`0.1908`** (`20 ft @ 104.84g`) |
| **#2** | **`OPT4_02_TOPO_TENS_PA12_MJF`** | `topo_dual` / `PA12_MJF` / `tensegrity` | `294.9` | `58.83 / 4.84 / 114.67` | `24 / 24 / 20 / 20 / 20` | `0.1744` | **`0.1900`** | **`0.1604`** | `97.62%` | **`0.1873`** (`20 ft @ 106.80g`) |
| **#3** | `OPT4_03_TOPO_TENS_PA11_SLS` | `topo_dual` / `PA11_SLS` / `tensegrity` | `255.0` | `40.60 / 4.86 / 96.46` | `16 / 16 / 16 / 14 / 14` | `0.1659` | `0.1591` | `0.1315` | `98.15%` | — |
| **#4** | `OPT4_04_TOPO_TENS_ASA_FDM` | `topo_dual` / `ASA_FDM` / `tensegrity` | `255.0` | `36.57 / 5.65 / 93.22` | `16 / 14 / 14 / 12 / 12` | `0.1502` | `0.1479` | `0.1163` | `98.62%` | — |
| **#5** | `OPT4_06_AEGI_TENS_PA12_MJF` | `aegis_v2` / `PA12_MJF` / `tensegrity` | `257.7` | `39.61 / 4.60 / 95.21` | `16 / 16 / 14 / 14 / 12` | `0.1470` | `0.1532` | `0.1141` | `99.33%` | **`0.1541`** (`14 ft @ 90.84g`) |
| **#6** | `OPT4_05_BCCZ_TENS_PA12_MJF` | `bccz` / `PA12_MJF` / `tensegrity` | `260.0` | `31.05 / 4.86 / 86.91` | `14 / 12 / 12 / 10 / 10` | `0.1381` | `0.1357` | `0.1032` | `98.25%` | — |
| **#7** | `HIST_BCCZ_SERP_AUDIT` | `bccz` / `PA11_SLS` / `serpentine` | `269.2` | `35.13 / 7.40 / 92.53` | `12 / 10 / 10 / 8 / 8` | `0.1081` | `0.1056` | `0.0780` | `99.58%` | `0.1286` (`12 ft @ 93.34g`) |
| **#8** | `HIST_TOPO_TENS_AUDIT` | `topo_dual` / `PA11_SLS` / `tensegrity` | `236.0` | `21.40 / 4.42 / 75.82` | `6 / 6 / 4 / 4 / 4` | `0.0528` | `0.0650` | `0.0466` | `99.99%` | — |

**Orientation Mechanics Insight (`OPT4_01`):** At `20.0 ft` (`50 g` egg), `OPT4_01` passes all three canonical orientations with zero bottoming (`face: 107.3 G / 98.39%`, `edge: 98.6 G / 99.06%`, `corner: 99.7 G / 98.98%`). At `24.0 ft`, `face` (`97.43%`) and `edge` (`98.76%`) still pass, whereas **`corner` exceeds outer shell stroke (`64.33 mm` crush, `shell_overshoot_mm = 1.33 mm`) and bottoms out at `259.4 G` (`37.59 MPa`, `26.68%` MC)**.

![Official Score Pareto & Egg-Mass Sensitivity](../outputs/plots/official_score_pareto_and_egg_sensitivity.png)

---

## 4. Task 5 — Feasibility Study for Higher Competition Scores (`> 0.25, 0.30, 0.40 ft/g`)

An explicit parametric + OpenCourant wide-envelope study (`high_score_exploratory_study` in `official_score_optimization_summary.json`) tested whether extreme diameters (`220–420 mm`) and ideal shock strokes (`66.4–141.6 mm`) could push official competition scores past `0.25–0.40 ft/g` without violating competition rules:

1. **Physical Impulse–Stroke Bound (`100 G` Safe Decel Limit):** On a nominal `100–108 g` total assembly (`50 g` egg + `~50–58 g` protector), achieving $P = 0.30\text{–}0.40\text{ ft/g}$ requires surviving **`30–43 ft` (`9.1–13.1 m`)** free fall onto rigid concrete. Even with an idealized rectangular `90 G` deceleration pulse, stopping from `40 ft` (`v_0 = 15.4 m/s`) demands $s_{\min} = v_0^2 / (2 \cdot 90 g) \approx \mathbf{135\text{ mm}}$ **pure uniform decelerating stroke**, plus residual structural frame clearance (`>= 180 mm` outer shell crush + bay thickness $\rightarrow$ `~450+ mm` sphere).
2. **Parametric Ideal-Stroke Bound vs Full-3D Explicit Check:**
   - Idealized parametric envelope: at `250 mm` (`85.9 g` assy) -> `0.1397 ft/g` (`12 ft`); at `310 mm` (`93.4 g`) -> `0.1713 ft/g` (`16 ft`); even at an unprinted `420 mm` envelope (`108.4 g` assy, `141.6 mm` ideal stroke), pure impulse mechanics peaks at **`0.2214 ft/g` (`24 ft`)** — still well below `0.25–0.40 ft/g`.
   - When scaled directly to wide `320 mm` and `360 mm` 3D lattice cages in buckling-resolved OpenCourant without boosting strut slenderness mass, longer slender struts soften and stall at **`12.0 ft` (`0.1274` and `0.1176 ft/g`)**.
3. **Qualified Design-Domain Verdict:** Within the **investigated design domain and model assumptions** (shared `TOPO_DUAL` / `BCCZ` / `AEGIS_V2` P1+P2 solid-polymer lattice topologies printed in `PA12_MJF` / `PA11_SLS` / `ASA_FDM` without aerodynamic deceleration devices, bounded by `220–420 mm` envelopes, nominal `<= 100–110 G` calibrated Reissner eggshell fracture thresholds with zero fluid-drag damping, and a `1.00 g` retention-hardware mass budget), verified solutions do not exceed **`~0.208 ft/g`** at a `50 g` nominal egg (`~0.227 ft/g` at `40 g`) — falling short of `0.25–0.40 ft/g`. This finding is strictly **scoped to the explored architecture class and modeling assumptions** (it does **not** establish a universal mathematical upper bound across novel compliant mechanisms, fiber-reinforced shells, ultra-large deployable frames, or aerodynamic deceleration designs outside this search space). Further, see [FINAL_DESIGN_FREEZE.md](FINAL_DESIGN_FREEZE.md) and [CAD_FEA_RECONCILIATION_REPORT.md](CAD_FEA_RECONCILIATION_REPORT.md) for the subsequent repair of the inner cradle bay clipping and OpenCourant cushion-mass double-count.

![Task 5 High-Score Feasibility Frontier](../outputs/plots/task5_high_score_feasibility_frontier.png)

---

## 5. Next Immediate Actions

Proceed directly with the 8-group manufacturing batch and sequential test matrix defined in [FINAL_MANUFACTURING_SHORTLIST.md](FINAL_MANUFACTURING_SHORTLIST.md) and [FINAL_EXPERIMENTAL_PLAN.md](FINAL_EXPERIMENTAL_PLAN.md):
1. Submit shared **`PA12_MJF` build job** (`C1/C2/C5` coupons + `P1_TOPO_DUAL_PA12` + `P2_TOPO_DUAL_SERP_FINAL` + `P2_TOPO_DUAL_TENS_FINAL` + `P1/P2 AEGIS_V2` alt) alongside local FDM **`PLA_STD` P1** controls (`PARETO-150G-BCCZ`, `OCT-BASE-001`) and **`TPU_95A`** tuned cushions.
2. Execute **Gate 1 coupon testing (`C1/C2/C5`) + Stage 1 15-second UTM holds** -> calibrate `materials_db.json` -> run **Gate 2 dummy-egg accelerometer drops -> progressive `40–60 g` raw-egg verification** ahead of IIT Guwahati Stage 2 (`25 Jan 2027`) and Live Finals (`24–25 Feb 2027`).
