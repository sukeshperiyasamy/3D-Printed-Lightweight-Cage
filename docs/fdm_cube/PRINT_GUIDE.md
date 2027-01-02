# FDM cube: print guide

Design `PARETO-150G-BCCZ`, a lattice of vertical columns with diagonal braces that rise at about 36°, for a normal FDM printer with a 0.4 mm nozzle.

**Simulated only.** No cube has been printed or tested yet.

For dates, the trial test and the Stage 2 video, follow [CUBE_PRINT_AND_TEST_STEPS.md](CUBE_PRINT_AND_TEST_STEPS.md).

## Files

| Print order | File | Size (mm) | Solid PLA mass |
|---|---|---|---:|
| 1 | `TEST_PIECE_corner.stl` | 41 × 41 × 42 | about 12 g |
| 2 | `FDM_cube_lid.stl` | 55.3 × 55.3 × 2.4 | about 3 g |
| 3 | `FDM_cube_body.stl` | 100 × 100 × 100 | about 137 g |

Files are already the right way up. Do not rotate or scale them.

## Printer needed

- Build space of at least 110 × 110 × 105 mm
- 0.4 mm nozzle; thinnest struts are about 1.3 mm
- PLA, dry and from a single spool

## Slicer settings

| Setting | Value |
|---|---|
| Layer height | 0.20 mm |
| Walls | 4 |
| Infill | 100% |
| Nozzle / bed temperature | 210–215 °C / 60 °C, or as the spool label says |
| Speed | 40–60 mm/s, with outer walls at 30–40 mm/s |
| Part cooling | Off for the first layer, then about 60%; 80–100% for bridges |
| Supports | **Off** to start. Short horizontal struts and the top plate print as bridges. The diagonals rise at 36°, shallower than the usual 45° guideline, so check them on the test piece. If they droop, slow down and add cooling, then try tree supports |
| Brim | 5 mm, outside only |
| Seam | Aligned or rear, not random |
| First-layer expansion ("elephant foot") | Compensate by 0.15–0.2 mm |

An earlier OrcaSlicer run estimated **about 22 hours** and **126 g** for the cube with lid. Your printer will differ.

## Bambu Lab printers (Bambu Studio)

The cube fits the A1 (256 mm bed), the A1 mini (180 mm bed), and the P1 and X1 series.

1. Choose your printer, the 0.4 mm nozzle and the matching PLA profile. Keep its temperatures instead of the ones above.
2. Start from the **0.20 mm Standard** profile, then change:
   - Strength: wall loops **4**, sparse infill density **100%**
   - Support: **off**
   - Quality: seam position **Aligned**, elephant foot compensation **0.15 mm**
   - Others: brim type **Outer brim only**, width **5 mm**
   - Speed: outer wall about **60 mm/s**, inner wall and infill about **100 mm/s**
3. On the A1 and A1 mini the bed moves, which can shake a tall lattice. If the struts look rough near the top, print in **Silent** mode.
4. Use one plain PLA spool. Avoid silk, matte, wood or foaming PLA, which are usually weaker.
5. Slice and check the preview: every strut should be solid, and the total mass should be about 125-137 g.

## Steps

1. Print the test piece. Struts should be joined at every node, with no missing bridges and no layer splitting when squeezed by hand.
2. If bridges sag, slow them down and increase cooling. If layers split, raise the nozzle temperature by 5 °C and reduce cooling.
3. Print the lid, then the cube. Trim the brim and any strings.
4. Check the cube:
   - every outside dimension is 100.0 mm or less
   - cube plus lid weighs under 200 g
   - a ball just over 50 mm passes through the top opening
   - the lid sits flush or slightly below the top face
5. Put in a raw 40–60 g egg with its long axis vertical, then fit the lid.

Print at least two cubes: one to break in a trial, one for the Stage 2 video.

## Expected strength (simulated, nominal PLA)

| | 1.25 mm mesh | 1.00 mm mesh | 0.80 mm mesh |
|---|---:|---:|---:|
| Collapse load | 20.0 kN | 23.2 kN | 23.5 kN |
| Load at first layer-crack risk | 15.4 kN | 10.7 kN | 14.3 kN |
| Model volume compared with CAD | 99.8% | 106% | 103% |

**Plan around 10 kN (about 1,000 kgf, or 74 N/g at 135 g), not 20 kN.** PLA is brittle and FDM layers are its weak point. The model does not include cracking, creep during the 15 s hold, contact with the egg, or print defects. The meshes differ by up to 18% on collapse load, so treat these as rough figures.

## Compression test

- Use the institute's universal testing machine or another guided press. **Do not hand-stack weights:** the cube can shatter suddenly.
- Wear eye protection and put a clear shield around the cube.
- Load in steps of 1 kN, holding each for 15 s. Stop at the first crack sound or drop in load.
- Record the cube mass, each load step and whether the egg is intact.
