# ICAMC 2027 — Final Physical Test Checklist & Pre-Competition Gate Signoff

**Rule:** No predicted stiffness, compression capacity, drop height, or competition score may be reported as competition-ready until the corresponding row below passes physical measurement and is logged into [EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv](EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv).

---

## 1. Pre-Print Quotation & Vendor Inspection (`PRINTING_QUOTATION_PACKAGE/`)
- [ ] Verify STL files in [PRINTING_QUOTATION_PACKAGE/QUOTE_BOM_SUMMARY.csv](../PRINTING_QUOTATION_PACKAGE/QUOTE_BOM_SUMMARY.csv) (`0` non-manifold edges, `1` component each).
- [ ] Confirm vendor PA12 MJF (`>= 320 mm` bed) and PA11 SLS build-job nesting keeps all **`C1` (`5× XY + 5× Z`)**, **`C2` (`5×`)**, and **`C5` (`3×`)** witness coupons inside the **exact same powder build cake** as **`P1_TOPO_DUAL_PA12`** and **`P2_TOPO_DUAL_*`**.
- [ ] Print **`TPU_CUSHION_SERPENTINE_TUNED`** & **`TPU_CUSHION_TENSEGRITY_TUNED`** (`0.16 mm` layers, `100%` infill, support-free `PEBA_SLS` or slow `25 mm/s` `TPU_95A` FDM) plus `OCT-BASE-001` / `PARETO-150G-BCCZ` (`PLA_STD`).

## 2. Incoming Metrology & Powder-Drainage Signoff
- [ ] Air-blast and glass-bead blast every P2 outer lattice node & inner icosahedral cradle bay ring (`186` struts; zero trapped unfused powder).
- [ ] Dry-weigh every P1, P2, cushion, and coupon specimen on a calibrated **`0.01 g` analytical scale**; flag any mass drift `> ±3.0%` from net CAD mass (`56.40 g` SERP / `61.53 g` TENS / `71.36 g` P1_TD).
- [ ] Measure strut diameters with a **`±0.02 mm` micrometer** across `5` outer + `5` inner bay struts (`XY` vs `Z`) and verify top P1 plug seats cleanly with `~0.20 mm` clearance on the flange ledge without binding.

## 3. Gate 1 — Witness Coupon & Cushion Characterization
- [ ] **ASTM D638 Type IV (`C1`, `5 mm/min`):** Log $E_{XY}, E_Z$, `0.2%` offset yield, elongation at break, and $Z$-anisotropy ratio ($\sigma_{u,Z} / \sigma_{u,XY}$).
- [ ] **ASTM D695 (`C2`, `1.3 mm/min`) & `2×2×2` Block (`C5`, `2 mm/min`):** Log compressive yield $\sigma_{y,c}$, elastic plateau, and strut Euler collapse load vs simulation.
- [ ] **Cushion Quasi-Static & Dart Impact (`TPU/PEBA`):** Compress `0 -> 30 mm` at `5 mm/min` & `500 mm/min`; record plateau force (`~45–47 N`), hysteresis energy, and damping ratio $\zeta$; confirm no bottoming before `~26–30 mm`.
- [ ] **Calibration Gate:** Update [materials_db.json](../materials/materials_db.json) with measured batch properties and re-verify OpenCourant predictions before sacrificing full-scale P2 frames.

## 4. Gate 2 — Prototype 1 UTM Compression & Mandatory 15-Second Hold
- [ ] **Architecture Lock Check:** Confirm P1 and P2 entry share identical `TOPO_DUAL` (`or backup AEGIS_V2 / BCCZ`) architecture.
- [ ] **Plasticine Clearance Pre-Run:** Insert wooden/wax dummy egg with top/bottom clay gauge strips (`1.5 mm` thick) to measure actual cavity inward pinch at `75%` target hold load before using a live raw chicken egg.
- [ ] **Live Raw-Egg 15-Second Hold (`Stage 2 Video`):**
  - [ ] Weigh & candle-inspect raw chicken egg (`40–60 g`).
  - [ ] Place steel platen cleanly across `100 × 100 mm` top face & seated removable plug.
  - [ ] Load monotonically at `2–5 mm/min` to target hold plateau (`~2,800–3,200 N` initial target for `P1_TOPO_DUAL_PA12`, `~11,500–13,500 N` for `PARETO-150G-BCCZ`), hold **`15.0 seconds`** with live UTM load display + stopwatch + specimen continuously inside a single unedited camera frame.
  - [ ] Record 15 s load relaxation (`N`) and creep displacement (`mm`), unload cleanly, remove top plug, and crack the egg open into a clear beaker on video.

## 5. Gate 3 — Prototype 2 Progressive Drop-Tower Campaign (`Stage 3`)
- [ ] **Assembly Pre-Weigh:** Load candled egg into cradle, secure `0.80 g` braided UHMWPE retention cords (`0.20 g` tack bead on split seam — **never on eggshell**), and weigh **complete assembled drop unit** (`egg + cage + cushion + fittings + adhesive`).
- [ ] **Inert Dummy `50 g` Accelerometer Check (`>= 10 kHz`, `1,000+ fps` side video):** Drop first at **`8 ft -> 12 ft -> 16 ft -> 20 ft`** in worst-case **`Corner`** orientation. Verify measured peak `G <= 115 G`, zero cushion hard-stop spike, and post-impact frame integrity.
- [ ] **Real Raw-Egg Progressive Envelope (`40–45 g`, `49–51 g`, `56–60 g`):**
  - [ ] Start at `12 ft` (`Face`, `Edge`, `Corner`) -> `16 ft` -> `20 ft` -> `22 ft` -> `24 ft` (`ZERO` spin electro-release onto flat concrete).
  - [ ] Inspect inner bay struts, cushion arms, and raw eggshell via candling after **every single drop**; log single-drop ceiling AND consecutive Drop-2 survival.
- [ ] **Final Go/No-Go Competition Lock:** Lock IIT Guwahati entry on the architecture pair demonstrating **`3/3` zero-fracture real-egg drops (`Face/Edge/Corner`)** at target score height plus verified **`15 s` UTM hold**.
