# ICAMC 2027 — Forensic CAD-to-FEA Reconciliation Report

**Purpose:** Resolve the previously reported `-13.4%` (`58.83 -> 50.96 g`) and `-15.3%` (`53.89 -> 45.65 g`) CAD-to-simulation mass discrepancies, verify actual STL cross-sectional geometry, joint stiffness, mass distribution, and P1/P2 nonlinear capacity prior to freezing manufacturing hardware.  
**Verification Scripts:** [audit_cad_fea_reconciliation.py](../scripts/audit_cad_fea_reconciliation.py), [run_final_design_freeze_verification.py](../scripts/run_final_design_freeze_verification.py)  
**Machine Outputs:** [cad_fea_reconciliation_results.json](../optimization/cad_fea_reconciliation_results.json), [final_design_freeze_verification.json](../optimization/final_design_freeze_verification.json)

---

## 1. Root Causes of the CAD-to-FEA Discrepancies

Forensic inspection of the CAD solid generators and OpenCourant explicit deck builder exposed **three compounding discrepancies**:

| Discrepancy Source | Root Cause in Code | Exact Quantitative Impact | Fix Applied & Verified Result |
| :--- | :--- | :--- | :--- |
| **1. Severed Inner Cradle Bay Ring (`-8.8` to `-9.1 g`)** | `cad/topo_opt.py` L598 & `cad/generative_architectures.py` L650 subtracted `sphere(r_cradle - 1.2)`. Because straight icosahedron chord struts connecting hubs at `r_cradle` dip radially inward to $0.85065\,R_{\text{cradle}}$ (`64.05 mm` for SERP, `61.42 mm` for TENS, `48.66 mm` for AEGIS), cutting at `r_cradle - 1.2` (`74.1 / 71.0 / 56.0 mm`) severed **all `30` inner cradle ring struts**! | Deleted **`9.12 g`** (`30` of `186` struts) in `SERP`, **`8.79 g`** in `TENS`, **`6.39 g`** in `AEGIS_V2`; collapsed CalculiX `B32` full-cage stiffness by **`-57.6%`** (`23.84 -> 10.11 N/mm`) and Euler-Bernoulli stiffness by **`-63.8%`** (`34.2 -> 12.4 N/mm`). | Restricted inner egg-zone cut cleanly inside chord midpoints (`r_inner_clear = min(r_cradle - 1.2, 0.835*r_cradle - 2*d_in)` $\approx 60.0\text{ mm}$). All **`186` struts remain `100%` intact** with `24+ mm` clearance to cushions. |
| **2. Polygon Cross-Section Loss & `0.92` Node-Overlap Factor** | Prior CAD built `12`-gon prisms ($A_{12}/A_{\text{circ}} = 0.95493$, $I_{12}/I_{\text{circ}} = 0.91228$), and fast analytic estimators assumed `0.92x` (`-8%`) nodal overlap instead of actual `-2.1%` overlap. | Under-predicted true circular flexural buckling stiffness by `-8.8%` (`12`-gon) and caused prior `53.89 / 58.83 g` `0.92x` estimate vs true `20`-gon intact CAD **`56.40 g` (`SERP`) / `61.53 g` (`TENS`)**. | Upgraded `TOPO_DUAL` to `segments=20` ($A_{20}/A_{\text{circ}} = 0.98363$, $I_{20}/I_{\text{circ}} = 0.96758$, watertight `56.40 / 61.53 g`), `AEGIS_V2` to `segments=24` (`41.66 g`), updated analytic overlap to `0.967`, and applied exact $f_A, f_I$ inside `/PROP/TYPE3`. |
| **3. OpenCourant Cushion Double-Count & `extra_cage_g` Clamp** | `simulations/impact/explicit_audit.py` assigned cushion mass to `/PROP/TYPE4/4` **AND** duplicated it on `/ADMAS/0/2`, **AND** clamped `extra_cage_g = max(1.5, cage_mass_g - beam_mass_g)`. | Inflated dynamic mass in the solver (`+8.19 g` phantom cushion + `+1.5 g` clamped junction mass -> `~122.8 g` dropped during old `45.65 g` run while scoring with `104.84 g`!). | Removed duplicate `/ADMAS/0/2`, scaled distributed `/BEAM` density directly so beam mass matches **`net_cad_mass_g` `100%`**, and placed only explicit `fittings (0.80 g) + adhesive (0.20 g)` on `/ADMAS/0/1`. Verified `solver_total_mass_g` matches expected assembly mass within **`0.00–0.13 g` (`< 0.11%`)**. |

---

## 2. Exact CAD vs FEA Reconciliation Matrix (`P2` Assemblies)

Measured directly on repaired intact STL geometries (`PA12_MJF` $\rho_{\text{nom}} \times 0.99 = 0.9999\text{ g/cm}^3$; `PA11_SLS` $\times 0.99 = 1.0197\text{ g/cm}^3$):

| Candidate ID | Strut Facets ($N$) | Intact Struts / Severed Bug | Raw Circle Beam Mass (g) | Unmerged $N$-gon Mass (g) | Intact CAD STL Mass (g) | Union Overlap Delta | Hardware (`0.8+0.2` g) + Cushion (g) | Total 50 g Assy (g) | Radioss Solver Total Mass (g) | Pre-Fix vs Intact `K_B32` (N/mm) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`P2_TOPO_DUAL_SERP_FINAL`** | `20` | `186 / 156` | `58.58` | `57.62` | **`56.40`** | `-2.12%` | `1.00 + 8.19` | **`115.59`** | **`115.50`** (`-0.09 g`) | `10.11 -> 23.84` (`+136%`) |
| **`P2_TOPO_DUAL_TENS_FINAL`** | `20` | `186 / 156` | `63.94` | `62.90` | **`61.53`** | `-2.17%` | `1.00 + 4.84` | **`117.37`** | **`117.24`** (`-0.13 g`) | `10.89 -> 25.27` (`+132%`) |
| **`P2_AEGIS_V2_ALT`** | `24` | `138 / 108` | `43.09` | — | **`41.66`** | `-3.32%` | `1.00 + 4.60` | **`97.26`** | **`97.26`** (`0.00 g`) | — |
| **`P2_BCCZ_SERP_FINAL`** | `12` | — | `35.19` | — | **`34.28`** | — | `1.00 + 8.06` | **`93.34`** | **`93.34`** (`0.00 g`) | — |

### 3D Continuum `C3D10` Hub Joint Stiffness Audit
To test whether spherical fused nodal joints (`node_r * 1.06`) alter stiffness relative to idealized `/BEAM` centerlines, the top 7-strut crown hub cluster of `P2_TOPO_DUAL_SERP_FINAL` was modeled in Gmsh OpenCASCADE (`38,321` nodes, `18,136` quadratic `C3D10` tetrahedra) and solved in CalculiX:
- **Centerline `/BEAM` cluster stiffness:** `103.65 N/mm`
- **Full 3D `C3D10` fused solid cluster stiffness:** **`107.88 N/mm`** (**`1.041x`**, `+4.1%` local nodal stiffening over un-filleted centerline beams — confirming centerline `/BEAM` models are slightly conservative in stiffness by `~4%`).

---

## 3. Prototype 1 (`P1_TOPO_DUAL_PA12`) Exact-STL Nonlinear `C3D8I` Audit

Auditing `P1_TOPO_DUAL_PA12.stl` (`69,090.5 mm^3`, `71.36 g` CAD in `PA12_MJF`) directly via quarter-symmetry `C3D8I` hexahedral nonlinear compression (`pitch = 1.25 mm`, `9,618` elements, `0.20 mm` geometric imperfection, `max_disp = 4.0 mm`) revealed that prior manifest numbers (`K = 6,035.8 N/mm`, `P99_lin = 10,395.9 N`) originated from an earlier higher-volume grid:
- **Exact STL `C3D8I` Linear Stiffness:** **`3,138.08 N/mm`**
- **Linear P99 Yield Onset / Interlayer Tensile Limit:** `4,843.9 N` / `3,179.3 N`
- **Converged Nonlinear Buckling Peak (`NLGEOM + *PLASTIC` @ `2.0 mm`):** **`3,738.8 N` (`381.3 kgf`, `52.39 N/g` / `5.34 kgf/g`)**, softening cleanly to `3,304.8 N` at `4.0 mm` (`0.0 mm` inward cavity collapse across the `58 mm` sphere).
- **Updated Pre-Test P1 Manifest Values:** [manufacturing_manifest.json](../outputs/manufacturing_packages/manufacturing_manifest.json) now stores `3,138.08 N/mm` and `3,738.8 N` peak (`~300–320 kgf` pre-test target for 15 s hold) rather than `10.4 kN`.

---

## 4. Resolution of the Task 4 `24 ft` Serpentine Corner Overshoot

Why did `P2_TOPO_DUAL_SERP_FINAL` report `24 ft corner` bottoming (`1.33 mm shell_overshoot_mm`, `259.4 G`) previously, yet pass `24 ft` cleanly once fixed?
1. The pre-fix solver dropped **`~122.8 g`** (`+9.7 g` spurious double-counted cushion + clamped `/ADMAS` mass) atop a cage whose CAD had `9.12 g` missing from the inner bay ring.
2. Re-evaluating exact intact `T4_BASE_SERP_INTACT` (`56.40 g` cage + `8.19 g` cushion + `1.00 g` hw + `50.0 g` egg = `115.59 g`, `115.50 g` in solver) proves **`24.0 ft` survives canonical AND oblique drops (`mc = 97.9%`, zero overshoot, `P50 = 0.2076 ft/g`)**, while **`26.0 ft` fails (`edge` bay overshoot `4.19 mm`, `31.74%`)**.
3. Parametric Task 4 trials around `SERP` confirm **no modification improves on the baseline freeze**:
   - `T4_MOD2_DOUT236_REINF` (`d_out = 2.36 mm`, `65.31 g`): stiffening outer struts prevented progressive shell crush, slamming `5.55 mm` bay overshoot at `24 ft` (`31.95%` MC, fails!).
   - `T4_MOD1_OD304_CLR` (`118.11 g`, `P50 = 0.2032`), `T4_MOD3_PS142_CUSH` (`115.88 g`, `P50 = 0.2071`), and `T4_MOD4_OD302_R765_PS138` (`121.62 g`, `P50 = 0.1973`) all pass `24 ft`, at lower official efficiency than baseline (`0.2076 ft/g`).
