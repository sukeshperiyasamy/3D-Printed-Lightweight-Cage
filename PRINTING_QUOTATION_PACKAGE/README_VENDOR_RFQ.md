# ICAMC 2027 — Production Printing Quotation Package (`FROZEN`)

## 1. Architecture Parity Confirmation (Competition Rule Requirement)
Both Primary Prototype 1 (`P1_TOPO_DUAL_PA12`) and Prototype 2 (`P2_TOPO_DUAL_SERP_FINAL` / `P2_TOPO_DUAL_TENS_FINAL`) derive strictly from the same **TOPO_DUAL** dual-stage topology architecture. Backup pairs (`AEGIS_V2` and `BCCZ`) likewise pair P1 & P2 inside matching structural families.

## 2. Vendor Print Specifications & Critical Requirements
1. **Powder-Bed MJF / SLS (`01_PRIMARY`, `03_COUPONS`, `04_AEGIS`, `P2_BCCZ`):**
   - Use virgin-blend **PA 12 MJF** (`HP Jet Fusion 4200/5200` class, `>= 320 mm` bed) for Primary & AEGIS parts; **PA 11 SLS** (`EOS P396` class) for `P2_BCCZ_SERP_FINAL`.
   - **DO NOT rescale parts** — STL units are **millimeters (`mm`)**. Check bounding boxes against [QUOTE_BOM_SUMMARY.csv](QUOTE_BOM_SUMMARY.csv).
   - **Zero solid sacrificial supports inside lattice bays.** Remove unfused powder via compressed air + glass-bead blast across all 186 lattice struts and hollow drain ports.
   - Print **witness coupons `C1` (`5x XY + 5x Z`), `C2` (`5x`), and `C5` (`3x`) inside the EXACT SAME build cake** as the P1 & P2 cages for batch property traceability.
2. **Cushions (`02_PRIMARY_CUSHIONS_TPU_OR_PEBA`):**
   - Print in **PEBA SLS** (`7.65 g` / `4.52 g`) or **Shore 95A TPU FDM** (`8.98 g` / `5.31 g`, `0.16 mm` layer height, `2` perimeter loops, `100%` infill, `25 mm/s` print speed).
3. **Assembly Fittings & Tolerance Allowance (`1.00 g` Hardware Budget):**
   - Anchor the split elastomer cradle arms symmetrically to the `12` inner icosahedral cage vertices using **`8x` micro braided UHMWPE tethers (`0.80 g` total)** plus **`0.20 g` flexible tack adhesive bead** on the cradle seam **only (never bond onto the eggshell)**.
   - Measure dry mass on a `0.01 g` balance before egg loading (`<= ±3%` of CAD nominal) and record all measurements into [../docs/EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv](../docs/EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv).