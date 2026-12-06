# Material Property Database & Anisotropy Protocol

## Purpose
This directory stores printable polymer properties (`materials_db.json`) with source uncertainty ranges and FDM/FFF anisotropy notes.

## Key Engineering Rules
1. **Do NOT rank materials solely by filament datasheet XY tensile strength.**
   - **Prototype 1 (Compression Cube)** fails primarily by **local Euler strut buckling** ($P_{\text{cr}} \propto E_z I / L^2$), **nodal shear/compression yielding** ($\sigma_{y,c}$), or **interlayer tensile splitting** under off-axis strut bending ($\sigma_{t,z}$).
   - **Prototype 2 (Egg Protector)** requires high **specific energy absorption** ($U_{\text{abs}} / \rho$), controlled progressive buckling/plastic crush without brittle shattering, and multi-axis toughness at the egg interface (e.g., graded rigid outer shell + 3D-printed TPU 95A internal suspension cradle).
2. **Anisotropy & Process Factors:**
   - Printed FDM parts typically exhibit 15–35% lower effective modulus ($E_z$) and 35–60% lower tensile/splitting strength ($\sigma_{t,z}$) across build layers (`Z` direction) compared to XY filament raster orientation, especially for chopped carbon-fiber blends (`CF_PETG`, `CF_PA`).
   - Strut diameters of 1.6–3.0 mm printed with a 0.4 mm nozzle contain only 4–7 extrusion perimeters; dimensional accuracy, flow rate, and thermal weld fusion dominate real stiffness and strength.
3. **Recommended Physical Coupon Tests (Phase 4 Calibration):**
   - **Uniaxial compression cylinders / single-unit-cell octet blocks** (`25×25×25 mm`) printed alongside the full cube to measure effective printed modulus $E_{\text{printed}}$ and collapse stress.
   - **Single-strut 45° diagonal tensile & 3-point bending coupons** printed at the exact competition layer height, nozzle temperature, and cooling fan profile.
   - **Mass verification** on a 0.01 g analytical scale to calibrate `print_fill_factor`.
