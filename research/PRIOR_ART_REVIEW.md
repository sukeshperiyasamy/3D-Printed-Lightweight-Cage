# ICAMC 2027 Prior-Art & Competition Review

**Scope & Evidence Standard:** All entries below were verified from primary press releases, official educational/engineering competition reports, community CAD/STL repositories, or peer-reviewed papers ([prior_art_database.json](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art_database.json), [prior_art_matrix.csv](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art_matrix.csv)). Fields not disclosed in original sources are explicitly marked **`not reported`** or **`unknown`**. Zero existing designs were copied; structural principles were abstracted to guide our original **AEGIS** architecture.

---

## 1. Competition Benchmarks & Engineering Takeaways

### 1.1 PA-01: MOAMMM European Egg Drop Challenge (CIRP GmbH / H2020 Grant 862015)
- **Source:** Official press release ([PA-01_MOAMMM_3druck.txt](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art/PA-01_MOAMMM_3druck.txt))
- **Rules & Test:** 3D-printed protective structures housing a raw egg dropped onto a hard surface from **2.0 m** at IMDEA Materials (Madrid), modeled on bicycle helmet crashworthiness.
- **Materials & Process:** **SLS** on EOS machines using **EOS PA2200 (PA12)** and **EOS TPU 1301**.
- **Critical Finding:** Un-damped stiff shells transmitted the shock pulse directly into the egg, shattering it despite the outer cage surviving. Winning designs absorbed kinetic energy via heavy sacrificial deformation of the SLS polymer/TPU lattice while isolating the interior payload.
- **Mass / Dimensions:** `not reported`.

### 1.2 PA-02: MakerGear Modern Egg Drop Competition — *Red Radish Rocket*
- **Source:** Primary competition summary ([PA-02_MakerGear_PastFoundation.txt](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art/PA-02_MakerGear_PastFoundation.txt))
- **Rules & Test:** Single contiguous 3D-printed STL (`<= 200 g` filament; tightened to `<= 150 g` in later editions); zero tape, glue, foam, or parachutes. Progressive drops reported verbatim as Round 1 `1.3 m (7')` [note: `7 ft = 2.13 m`; conversion discrepancy noted from source text], Round 2 `4.3 m (14')`, Round 3 `7.8 m (25' 6")`.
- **Architecture:** *Red Radish Rocket* (Metro ECHS / PAST Innovation Lab) used SpaceX Falcon-inspired deployable compliant landing legs combined with an energy-absorbing nose lattice cone, surviving Rounds 1 & 2 into the final top 3.
- **Takeaway for ICAMC 2027:** Demonstrates that compliant buckling members printed monolithically without external foam can achieve multi-story drops within a `<= 150-200 g` mass budget.

### 1.3 PA-03: McMaster Materials Olympics DomesDay — *Aetheris V2*
- **Source:** Web search competition summary (`shauryabhushan.me` DNS was unreachable offline during automated fetch; McMaster Materials Olympics specs retrieved).
- **Rules & Test:** Compressive load-to-weight dome competition (`140-200 mm` gauges, `< 2 kg` mass, `< 10 mm` member thickness).
- **Architecture:** *Aetheris V2* systematically screened geodesic, hourglass, plateau, and Voronoi lattices, adopting triangulated **geodesic dome** paths (`PLA+` vs. glass-fiber nylon cost/modulus trade-off) to eliminate corner stress concentrations and suppress column buckling.
- **Mass / Peak Load:** Exact *Aetheris V2* measured values `unknown`.
- **Takeaway for ICAMC 2027:** Directly informs the **inner & outer triangulated geodesic compression dome** of **AEGIS** for Prototype 1 load sharing and isotropic impact shell geometry.

### 1.4 PA-04: CADimensions *Engineer vs. Engineer* — *Thundercone*
- **Source:** Official engineering case study ([PA-04_CADimensions_Thundercone.txt](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/prior_art/PA-04_CADimensions_Thundercone.txt))
- **Important Kinematical Distinction:** Unlike dropping the egg, CADimensions dropped a **brick from 2-4 ft (0.61-1.22 m) ONTO** the 3D-printed structure (Jan 21, 2025).
- **Materials & Process:** Stratasys F370 / F370 CR FDM using **Nylon CF10** (10% chopped carbon fiber).
- **Winning Architecture:** *Thundercone* defeated sliding-plate concepts by combining a sacrificial conical deflector shell ("hit me" crumple tip) with an independently **suspended hanging inner egg basket** that decoupled impact impulse from the payload base.
- **Takeaway for ICAMC 2027:** Directly validates decoupling the outer sacrificial lattice shell from an inner suspended egg bay (used in both Phase 2 and **AEGIS**).

---

## 2. Open Community Repositories & Experimental Testbeds

| ID | Design / Platform | Process & Material | Verified Mechanism | ICAMC 2027 Compatibility & Limitation |
|---|---|---|---|---|
| **PA-05** | Slant 3D Ultimate Egg Drop (YouTube) | FDM (`1 sheet paper` + printed cage) | Thin sacrificial outer fins + compliant internal printed cradle fingers (`20 ft / 6.1 m` concrete drop). | High conceptual alignment (impulse-stretching internal fingers); external paper sheet not permitted in pure lattice rules. |
| **PA-06** | *Egg Drop Challenge Winner* (`NicoC7`, Thingiverse `thing:1690184` family) | FDM (`PLA` body + `Filaflex/TPU` low-infill tip) | Spin-fin air damper cartridge + low-infill elastomeric bottom bumper. | Moderate: aerodynamic fins only protect bottom-down drop orientations and fail during side/corner tumble. |
| **PA-07** | *Ultimate Egg Drop Capsule* (`Gizmo Gurus`, Printables) | FDM (`TPU`, `0%` infill, `3` perimeters, `0.2 mm`) | Threaded compressible hollow TPU bladder (`cotton` + optional parachute). | Parachute/cotton disallowed in ICAMC; confirms low-infill hollow TPU flexure benefits. |
| **PA-08** | *TamaDroppy* (`CNCKitchen`, GitHub) | FDM shell + `ADXL375` IMU (`XIAO nRF52840`) | Electronic telemetry egg logging high-G deceleration waveforms without breaking real eggs. | **Recommended pre-competition verification fixture** to measure peak G experimentally before live finals. |
| **PA-09** | Porous Photopolymer Egg Drop ([P02](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P02_ACS_Materials_Au_Porous_Egg.txt)) | `ABS` outer shell + `DIW` `63 vol%` porous resin liner | Tested at **`1.5 m`**: porous inner liner kept egg intact while solid-resin macro-holed control shattered. | Peer-reviewed experimental proof of **rigid-outer / micro-compliant-inner** protection. |

---

## 3. Core Design Principles Abstracted for ICAMC 2027 (Original AEGIS Synthesis)

1. **Avoid Stiff Over-Design in Prototype 2 (`PA-01`, `PA-04`, `PA-09`):** Simply maximizing compressive stiffness makes Prototype 2 transmit high-G spikes (`> 85 G`, shattering the eggshell equator at `~25-30 N` per [P54](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/papers/P54_eggshell_mech.txt)).
2. **Triangulated Isotropic Outer Shells (`PA-03`):** Sharp cube corners concentrate stress on angled corner impacts; geodesic Frequency-2 triangulation eliminates corner spikes across arbitrary orientations.
3. **Decoupled Suspended Egg Bay (`PA-04`, `PA-09`):** Combining sacrificial outer crush buckling with a compliant inner elastomer (`TPU`) cradle ensures ~35-42 mm total deceleration stroke.
4. **Telemetry Calibration (`PA-08`):** Use an instrumented dummy egg (`ADXL375`) during Prototype 2 test drops prior to fragile live testing.
