# Phase 3 Forensic Structural Audit: `PARETO-100G-FCC` (`20,217.8 N` Peak Compression)

**Audited Specimen:** `PARETO-100G-FCC` (`fcc` 5×5×5 lattice, `PLA_STD`, 100×100×100 mm cube w/ 58 mm spherical bay + 51 mm top shaft & plug)  
**Baseline Phase 2 Figures Audited:** OrcaSlicer G-code Mass = **`97.69 g`** | CAD Body + Plug Mass = **`103.09 g`** (`83.48 cm^3` CAD body) | Phase 2 Nonlinear Peak = **`20,217.8 N` (`2,061.6 kgf`, ~2.06 metric tonnes)**  
**Audit Verdict:** **`20,217.8 N` is a short-time plastic-squash upper bound (`*PLASTIC`, idealized nominal properties, zero tensile fracture cutoff, zero 15 s creep). It MUST NOT be claimed as validated "two-tonne" Stage 1 capacity prior to physical UTM + 15 s hold validation.**  
**Conservatively Audited Egg-Safe 15-Second Allowable Range (Pre-Test):** **`~6,955–11,200 N` (`~709–1,142 kgf`, `~7.3–11.7 kgf/g`)** depending on printed Z-interlayer fusion and egg pole orientation.

---

## 1. Multi-Mesh, Symmetry-Released & Lower-Bound Audit Results (CalculiX `C3D8I`)

To independently test mesh bias, `SYMX/SYMY` symmetry locks, and print-defect sensitivity (`scripts/run_pareto_fcc_audit.py`), three new solid `C3D8I` analyses were executed directly on `PARETO-100G-FCC`:

| Audit Case | Mesh / Mode | Hex Volume ($\text{cm}^3$) | Linear $K$ (N/mm) | Linear Z-Tensile Onset ($N$) | Max SCF | Nonlinear Peak ($N$) | Peak Disp (mm) | Cavity Inward Disp (mm) | Convergence Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Phase 2 Orig** | 1/4-sym, `1.00 mm` `C3D8I` | `93.75` (`+12.3%` vs CAD) | `13,816.0` | `14,171.2` | — | **`20,217.8`** | ~`2.20` | **`3.078`** @ 4.0 mm | Converged (`inc 19`, residual spikes in early steps) |
| **`fcc_qsym_078`** | 1/4-sym, `0.7812 mm` `C3D8I` (`46,527` hex) | `88.74` (`+6.3%` vs CAD) | **`12,064.5`** (`-12.7%`) | **`9,933.5`** (`-29.9%`) | `1.77` | `20,041.2` (partial @ `t=0.5984`) | `1.92`+ | `0.5565` @ 1 mm lin | Partial (`360 s` wall limit at Inc 11, post-peak slope) |
| **`fcc_full_128`** | **Full Cube (NO `SYMX/SYMY`)**, `1.2821 mm` (`39,676` hex) | **`83.61`** (`+0.15%` vs CAD) | **`12,669.1`** (`-8.3%`) | **`12,637.5`** (`-10.8%`) | `1.44` | **`21,065.9`** (partial peak @ `t=0.6125`) | `1.96` | `0.6424` @ 1 mm lin | Partial (`360 s` wall limit at Inc 12, softened to `19,823.9 N`) |
| **`fcc_low_085`** | 1/4-sym, `0.8475 mm`, **`E=2,100 MPa`, `sy=45 MPa`, `stz=18 MPa`, `0.35 mm` imp.** | `92.12` | **`9,941.0`** (`-28.0%`) | **`6,955.0`** (`-50.9%`) | `1.49` | **`16,138.6`** (`-20.2%`) | `2.02` | **`2.891`** @ 3.2 mm | **100% Converged** (`rc=0`, softened to `12,510.2 N`) |

---

## 2. Independent Analytical Sanity Check

To check whether `~20 kN` is physically plausible or numerically spurious:
1. **Nominal Load-Bearing Section Area:** CAD volume $= 83,480\text{ mm}^3$ across $H = 100\text{ mm}$ height gives mean solid area $\bar{A} = 834.8\text{ mm}^2$ (OrcaSlicer effective extruded section $\bar{A}_{\text{slice}} \approx 788\text{ mm}^2$). Excluding top/bottom plates and subtracting the central `58 mm` void, the mid-height `FCC` diagonal lattice section carries effective projected vertical area $A_{\text{eff}} \approx 480\text{–}560\text{ mm}^2$.
2. **Compressive Squash Limit:** With nominal `PLA_STD` compressive yield $\sigma_{y,c} = 55\text{ MPa}$ resolved along $45^\circ$ diagonal ribs, pure plastic squash upper limit is $F_{\text{squash}} \approx 560 \times 55 \times \cos(45^\circ) \approx 21.78\text{ kN}$. Scaling yield linearly to the minimum bound ($\sigma_{y,c,\min} = 45\text{ MPa}$) predicts $20,218 \times (45/55) = 16,542\text{ N}$, matching `fcc_low_085`'s converged `16,138.6 N` within `2.4%`.
3. **Why FEA Reaches Squash While Real FDM Risks Early Fracture:** Pure J2 von Mises plasticity (`*PLASTIC`) lets `PLA` deform compressively indefinitely without brittle interlayer delamination or tensile cleavage cracking. Real `PLA_STD` exhibits **`< 3.5–6%` elongation at break** and brittle Z-seam tension cleavage around `18–26 MPa`!

---

## 3. Verification Across All 17 Engineering Audit Criteria

| # | Audit Item | Observed Evidence / Calculation | Audit Finding & Severity |
| :---: | :--- | :--- | :--- |
| 1 | **Reaction Force Calculations** | Full `TOP` platen nodal reaction `RF3` checked directly in `.dat`: `fcc_full_128` reaches `-21,065.9 N`; `fcc_qsym_078` reaches `4 x (-5,010.3 N) = -20,041.2 N`. | **VERIFIED** (`RF` math is genuine solver output, not post-processing sign error). |
| 2 | **Quarter-Symmetry Scaling (`SYMX/SYMY`)** | Comparing `fcc_full_128` (no mirror locks, full 100×100×100 cube) vs `fcc_qsym_078`: peak load `21,065.9 N` (full) vs `20,041.2 N` (`4x` quarter) with softening post-`1.96 mm` (`19,823.9 N` at Inc 12). | **VERIFIED FOR AXIAL PEAK**; note global sway mode shape cannot appear in 1/4-sym, though `0.30 mm` full-cube imperfection confirmed squash dominates over global column sway before `2.0 mm`. |
| 3 | **Consistency of Units** | Solver inputs strictly `[mm, N, MPa, tonne]` -> stiffness `N/mm`, force `N`, energy `mJ/J` (`35.84 J` in `fcc_low_085` at 3.2 mm). | **PASS** (zero mm/m unit mismatch). |
| 4 | **Material Constitutive Models** | `*PLASTIC` uses isotropic Mises plasticity (`55 MPa` nominal -> plateau) with **ZERO tensile fracture cutoff, ZERO Rankine split criterion, ZERO rate dependence, and ZERO damage softening**. | **MAJOR LIMITATION** — allows cracked tensile ribs around horizontal ties and top arch to carry unphysical load. |
| 5 | **Actual Geometry & Voxel Volume Inflation** | Phase 2 `1.00 mm` voxel mesh meshed **`93.75 cm^3`**, exceeding watertight CAD (`83.48 cm^3`) by **`+12.3%`** and OrcaSlicer G-code (`78.8 cm^3`) by **`+19.0%`**. Fine `0.78 mm` mesh reduced volume to `88.74 cm^3` and `full_128` matched CAD (`83.61 cm^3`). | **MODERATE INFLATION BIAS** — `1.00 mm` voxel discretization artificially inflated linear stiffness (`13,816` -> `12,065 N/mm`, `-12.7%`). |
| 6 | **Boundary Conditions & Constraints** | Bottom platen `DOF 3 = 0` (`Z=0`) + corner XY tie (`DOF 1,2`) and prescribed uniform `Z` displacement on `TOP` platen (`DOF 3 = -3.2..-4.0 mm`). Represents an infinitely stiff perfectly parallel steel UTM platen. | **IDEALIZED** — lacks top-plate rotational compliance or platen parallelism error (`0.1–0.2 mm` real shim misalignment). |
| 7 | **Contact Conditions** | Monolithic tie between top plug flange / bearing plate and lattice body (no frictional sliding separation modeled at `1.2 mm` plug ledge). | **OPTIMISTIC** — real removable plug seam may locally uplift or bear unevenly under radial cavity expansion. |
| 8 | **Stress Concentrations (SCF)** | Resolving mesh (`1.00 -> 0.7812 mm`) increased `lin_scf` (`max_vm / p99_vm`) to **`1.77`**, and `lin_max_principal_tensile_mpa` rose to `36.44 MPa` @ `1 mm` (`9,933.5 N` Z-tensile limit). | **SEVERE RISK** — unfilleted voxel corners under-predict local crack initiation on `1.00 mm` grids. |
| 9 | **Local & Global Buckling** | Post-yield load curves in `fcc_full_128` (`21,066 -> 19,824 N`) and `fcc_low_085` (`16,139 -> 12,510 N`) capture nonlinear geometric+plastic buckling collapse around `1.96–2.02 mm`. | **VERIFIED PLASTIC BUCKLING** under `0.18–0.35 mm` first-mode imperfection. |
| 10 | **Mesh Convergence** | Linear stiffness drops `13,816` (`1.00 mm`) -> `12,669` (`1.28 mm` full) -> `12,065 N/mm` (`0.78 mm`), showing voxel staircasing had NOT converged cleanly at `1.00 mm`! | **REQUIRES FINER <=0.75 mm CONFORMAL TET/HEX** for precision `< 5%` stiffness convergence. |
| 11 | **Solver Convergence** | `.cvg` files show transient nonlinear residual excursions during initial step cutbacks before sub-stepping converged (`rc=0` in `fcc_low_085`); `qsym_078` and `full_128` hit `360 s` wall-clock cap past peak (`Inc 11/12`). | **VERIFIED TO PEAK + POST-PEAK SOFTENING**, but expensive C3D8I runs limit parametric exploration. |
| 12 | **Artificially Stiff Constraints** | Prescribed rigid top Z-plane + monolithic cavity ring prevents local strut twist/slip at platens. Removing `SYMX/SYMY` in `fcc_full_128` preserved `~21 kN` peak, ruling out mirror-lock artificial peak. | **LOW SYMMETRY BIAS, MODERATE PLATEN BIAS**. |
| 13 | **Plastic Deformation Limits** | At `3.2–4.0 mm` platen compression (`3.2–4.0%` global strain), local diagonal nodes exceed `8–12%` equivalent plastic strain (`PEEQ`), surpassing `PLA_STD` nominal tensile elongation at break (`4.5%`). | **CRITICAL CONSEQUENCE** — real `PLA_STD` struts will brittle-fracture before absorbing full ductile curve tail! |
| 14 | **Geometric Imperfections** | Raising imperfection from `0.18 mm` (Phase 2) -> `0.35 mm` + min material spec (`fcc_low_085`) knocked nonlinear peak down **`-20.2%` (`20,218 -> 16,139 N`)**. | **HIGH SENSITIVITY** — must calibrate imperfection against Coupon **C4** (`MATERIAL_CALIBRATION_PLAN.md`). |
| 15 | **Interlayer Failure (Z-Tension)** | Horizontal tie members and equator arch ribs develop high principal tensile stress under axial crushing: linear tensile limit is **`14,171 N`** (`1.00 mm`), **`12,638 N`** (`full_128`), **`9,934 N`** (`qsym_078`), and **`6,955 N`** (`fcc_low_085` @ `18 MPa` min PLA fusion!). | **DOMINANT REAL-WORLD FAILURE MODE** — Z-splitting governs actual usable strength of `PARETO-100G-FCC`! |
| 16 | **Maximum Allowable Cavity Deformation** | At `3.2–4.0 mm` compression, `max_cavity_inward_disp_mm` reaches **`3.078 mm`** (Phase 2) and **`2.891 mm`** (`fcc_low_085`). A **`57.0 mm` vertical hen egg** inside a **`58.0 mm` sphere** has only **`1.0 mm` pole clearance** (`2.89–3.08 mm` pinches and shatters the egg if placed vertically!). At **`<= 1.6 mm` global stroke (`~16 kN` max / `~11 kN` derated)**, cavity deflection stays `< 0.90 mm` (`egg-safe`!). | **STRICT EGG-PROTECTION CEILING (`Delta_Z <= 1.6 mm`)** — restricts valid displacement well short of `2.20 mm` peak! |
| 17 | **Sustained Load During Mandatory 15-Second Hold** | `PLA_STD` exhibits measurable viscoelastic creep at room temperature under $> 55\%$ yield stress (typically `~10–15%` stress relaxation / `0.2–0.4 mm` additional creep over `15 s`), whereas CalculiX solves an instantaneous rate-independent static step. | **REQUIRES `0.85x` CREEP KNOCKDOWN & 15 s UTM HOLD TEST** (`PHYSICAL_TEST_PLAN.md`). |

---

## 4. Peak FEA Reaction vs. Valid Egg-Safe 15-Second Capacity

| Capacity Definition | Load ($N$) | Load ($\text{kgf}$) | Specific Ratio ($\text{kgf/g}$ @ `97.69 g`) | Physical Validity |
| :--- | :---: | :---: | :---: | :--- |
| **Phase 2 Raw FEA Nonlinear Peak** | `20,217.8` | `2,061.6` | `21.10` | **NOT VALIDATED CAPACITY.** Short-time upper bound neglecting Z-split, creep, and cavity pinch. |
| **Full-Cube Asymmetric Plastic Peak (`fcc_full_128`)** | `21,065.9` | `2,148.1` | `21.99` | Same plastic upper bound confirmed without `SYMX/SYMY` locks. |
| **Lower-Bound Defect Plastic Peak (`fcc_low_085`)** | `16,138.6` | `1,645.7` | `16.85` | Peak if ductile yield only (`sy=45 MPa`, `0.35 mm` imperf.), still >2.8 mm cavity pinch past egg poles. |
| **Z-Interlayer Tensile Split Limit (`fcc_qsym_078` nominal / `fcc_low_085` min)** | `6,955–9,934` | `709–1,013` | `7.26–10.37` | **GOVERNING FIRST-CRACK THRESHOLD** for brittle FDM `PLA_STD` Z-fusion (`18–26 MPa`). |
| **Conservatively Audited 15-Second Egg-Safe Capacity (`0.85x` creep, `< 0.9 mm` cavity disp)** | **`~6,955–11,200`** | **`~709–1,142`** | **`~7.3–11.7`** | **RECOMMENDED PRE-TEST DESIGN RATING** until lab UTM 15 s hold validates higher real fusion. |
