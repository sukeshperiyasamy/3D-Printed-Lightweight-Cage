# Design data: both prototypes

ICAMC 2027 Design Challenge 01 · 1 January 2027 · cube `P1-TD-012`, egg cage `P2-LT-02`

**Nothing here has been physically measured.** Sizes and masses come from CAD, material values are nominal, and performance is simulated.

**Do not order prints yet.** The egg cushion does not connect to the cage (see Prototype 2), and the organisers have not confirmed that the two designs count as the same architecture.

## Prototype 1: compression cube

### Geometry (CAD)

| Item | Value |
|---|---|
| Outer size | 100 × 100 × 100 mm |
| Mass | **147.4 g** (body 145.1 g, lid 2.3 g); limit is under 200 g |
| Material volume | 147.4 cm³ |
| Load path | 4 corner columns and 4 side columns; each side column splits in two above mid-height |
| Column thickness at the thinnest | about 5–6 mm |
| Smallest horizontal cross-section | 692 mm², at 43.5 mm height |
| Egg space | 58 mm diameter sphere, centred in the cube |
| Top opening | 52 mm diameter |
| Lid | 56.3 mm diameter, 2.4 mm thick, 0.25 mm clearance all round |
| Top and bottom plates | 1.6 mm nominal; material under the columns makes them thicker in places |

### Material and process

| Item | Value |
|---|---|
| Material | PA12 nylon, Multi Jet Fusion (MJF) |
| Density | 1.01 g/cm³, with 99% fill assumed |
| Stiffness, vertical | 1,700 MPa |
| Compressive yield | 50 MPa |
| Tensile strength across layers | 46 MPa |
| Print direction | Upright, load along the layers' stacking direction |
| Supports | None needed in powder |

### Performance (simulated, three mesh sizes)

| Item | Value |
|---|---|
| Stiffness | 12.6–12.7 kN/mm |
| Collapse load | **17.0–17.8 kN** (about 1,735–1,812 kgf) |
| Collapse load per gram | **115–121 N/g** |
| Cautious limit, first layer-crack risk | **12.7 kN** (86 N/g); this value still varies with mesh size |
| Failure mode | Corner columns bend sideways near mid-height |
| Inward movement of the egg space | under 0.01 mm |

Not modelled: cracking, creep during the 15 s hold, contact with the egg, and print variation.

## Prototype 2: egg-drop cage

### Geometry (CAD)

| Item | Value |
|---|---|
| Outer size | 270 mm across, including the struts |
| Layout | 54 joints and 186 solid round struts |

| Strut group | Count | Diameter (mm) | Length (mm) |
|---|---:|---:|---:|
| Outer shell | 120 | 2.01–2.53 | 73–83 |
| Braces | 36 | 1.91–2.07 | 64–83 |
| Inner ring | 30 | 2.44 | 73 |

### Mass

| Part | Mass (g) | Basis |
|---|---:|---|
| Cage | 47.8 | CAD |
| Cushion | 4.7 | Estimate used in the simulation; the CAD cushion is 4.5 g |
| Fittings and adhesive | 1.0 | Allowance |
| **Total without egg** | **53.5** | |
| **Total with a 50 g egg** | **103.5** | |

### Material and process

| Item | Cage | Cushion |
|---|---|---|
| Material | PA11 nylon, SLS | PEBA elastomer, SLS |
| Density | 1.03 g/cm³ | 1.01 g/cm³ |
| Stiffness, vertical | 1,550 MPa | 52 MPa |
| Tensile strength across layers | 46 MPa | 14 MPa |

### Performance (simulated, egg model not calibrated)

| Egg mass (g) | 40 | 45 | 50 | 55 | 60 |
|---|---:|---:|---:|---:|---:|
| Highest drop passing the shell-stress check (ft) | 20 | 20 | 18 | 18 | 16 |
| Peak deceleration (g-force) | 119 | 110 | 99 | 92 | 86 |
| Score (ft/g, egg included) | 0.214 | 0.203 | 0.174 | 0.166 | 0.141 |

20 ft was the highest drop simulated.

**Use 14 ft (0.135 ft/g) for a 50 g egg, not 18 ft.** The model ignores struts hitting the egg. A separate clearance check found the struts stay clear in all six directions only up to 14 ft. At 16 ft the crushed cage reaches the egg in one direction, and at 18 ft in two. Other egg masses are not checked. Data: `optimization/p2_lt02_egg_strut_clearance.json`; video: `docs/media/P2-LT-02_drop_simulation_14ft_vs_18ft.mp4`.

### Open problem: the cushion is not attached

- The cushion arms reach 45 mm from the centre. The inner ring joints are 69 mm from the centre.
- The smallest gap between cushion and cage is **21.5 mm**, so nothing holds the egg yet.
- The drop simulation **assumes** a working connection. The heights above only apply once one is designed.
- Longer arms or added links will change the mass and the score.

## Open decisions

1. **Same architecture:** the cube uses columns between plates and the cage uses a triangulated ball. Confirm with the organisers or redesign the cage.
2. **Cushion connection:** design it, then rerun the drop simulation.
3. **Different nylons:** PA12 for the cube and PA11 for the cage. Confirm this is allowed.
4. **Cube version:** `P1-TD-013` (154.8 g) reached 130 N/g, but on one mesh size only.

## Files

| File | Contents |
|---|---|
| `P1-TD-012_body.stl`, `P1-TD-012_lid.stl` | Cube and lid |
| `P2-LT-02_cage.stl` | Egg cage |
| `P2-LT-02_cushion_UNATTACHED.stl` | Cushion, for reference only |
| `P2-LT-02_struts.csv`, `P2-LT-02_nodes.csv` | Every strut and joint |
| `design_data.json` | Measured CAD values |

Each STL is one closed solid, in millimetres. To regenerate them, run `scripts/export_stage1_design_data.py`. Cube results are in `optimization/p1_topo_dual_sweep_corrected.jsonl`; drop results are in `optimization/p2_light_verified.jsonl`.
