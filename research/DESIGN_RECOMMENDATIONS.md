# Engineering Design Recommendations for ICAMC 2027 (**AEGIS Architecture**)

Guided directly by verified full-text literature and prior-art findings ([LITERATURE_REVIEW.md](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/LITERATURE_REVIEW.md), [RESEARCH_GAPS.md](file:///c:/Users/LOKIKENDE/Downloads/3d%20design/research/RESEARCH_GAPS.md)):

## 1. Adopt **AEGIS** (Adaptive Energy-absorbing Graded Integrated Structure) as Primary Unified Family
Combine three mutually reinforcing mechanisms in BOTH Prototype 1 and Prototype 2:
1. **High-Inertia Hollow Perimeter Columns & Bearing Stabilization (for Stage 2 Qualification):** Following Euler buckling theory and `P26` / `P36` (`+16%` SEA via high-$I$ struts), use hollow annular vertical/perimeter columns ($r_i/r_o \approx 0.48\text{--}0.52$, solid nodal plugs, `1.6 mm` transverse drain holes for SLS/MJF) in Prototype 1 to lock in **Top-10 compression capacity** well above `350-500 kgf` under `< 200 g`.
2. **Nested Frequency-2 Icosahedral Geodesic Protection Dome (`PA-03`, `P29`):** Enclose the `58 mm` sphere (`Prototype 1`) / suspended cradle bay (`Prototype 2`) inside a triangulated Frequency-2 geodesic shell (`42` nodes, `120` equilateral triangles). In Prototype 2, this eliminates sharp corners and guarantees nearly uniform multi-orientation crush behavior (`face ~ edge ~ corner`).
3. **Decoupled Graded Outer Crush Zone + Compliant Equatorial Cradle (`PA-01`, `PA-04`, `P02`, `P12`, `P54`):** In Prototype 2, reverse the radial gradient so slender outer geodesic struts (`~1.05 mm`) buckle softly first (`~100-130 N` plateau) while an open-ribbed `TPU` inner serpentine cradle (`~6-9 g`) distributes inertial force evenly around the egg waist (keeping peak deceleration `< 75-85 G` across `>= 30-40 mm` total travel).

## 2. Strategic Process & Material Selection (`FDM` vs `SLS` vs `MJF`)
- **Primary Competition Recommendation (`Prototype 1 & Prototype 2`): MJF `PA12_MJF` (`HP 3D HR PA12`) + `TPU` Cradle (`or monolithic SLS/MJF PA12 graded compliant`)**
  - Achieves ~94% Z-to-XY modulus isotropy (`1700 / 1800 MPa`), `18%` ductility without brittle carbon-fiber fracture (`P52`), zero support scars on complex geodesic overhangs, crisp `0.85-1.05 mm` thin sacrificial Prototype 2 struts, and open/drained hollow channels avoiding the `+28%` TPMS trapped powder penalty (`P04`).
- **Best Low-Cost In-House FDM Baseline / Prototype Iterator: FDM `PLA+` (Prototype 1 + early Prototype 2 tests) & `PETG` (ductile Prototype 2 cage)**
  - `CF_PA` / `CF_PETG` are **recommended ONLY for compression-heavy Prototype 1 backups** (`+73%` modulus boost), **NOT Prototype 2**, because `2%` elongation triggers brittle strut shattering on concrete rebound.
- **Avoid Pure Semi-Closed TPMS Without Drainage in SLS/MJF:** `P04` proves high powder entrapment risk (`+17-28%`) and severe transient shock spikes (`13x BCC`).

## 3. Do NOT Over-Stiffen Prototype 2
- ICAMC Stage 1 (25 pts) + Stage 2 (50 pts) act strictly as **Top-10 qualification gates**; Stage 3 scores `Drop Height / Assembly Mass`. Increasing Prototype 2 strut thickness or using brittle `PLA_STD` / `CF_PA` boosts drop stiffness at the direct expense of raising egg `g-max` above the `~65-85 G` shell fracture ceiling (`P12`, `P54`).
