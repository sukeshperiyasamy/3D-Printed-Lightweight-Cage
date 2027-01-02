# Test bars: PLA and PETG

These bars show how strong your own prints are and how far they stretch. Test them **before printing the egg cage**. Nothing has been printed yet.

![Test bars](TEST_BARS_preview.png)

## Print

| Plate | File | Print in | Bars |
|---|---|---|---:|
| Flat | `BARS_FLAT_x5.stl` | PLA, then PETG | 5 + 5 |
| Upright | `BARS_UPRIGHT_x5.stl` | PLA, then PETG | 5 + 5 |

That is 20 bars on four plates, about 35 g of each filament. Each bar is 90 mm long, and its middle is 5 x 4 mm.

- Use the **same spools, printer and profile** as the real parts. Dry the PETG first.
- 0.4 mm nozzle, 0.20 mm layers, 4 walls, 100% infill, no supports
- Do not turn or scale the files. Do not change settings between flat and upright.
- Upright plate: add an 8 mm outer brim and use Silent mode if the bars wobble. Trim the brim afterwards.
- Label each bar on its wide end: filament, F or U, and number. Example: `PETG-U-3`.

## Test

Use the institute's tensile testing machine with a load cell of about 2-5 kN. Expect bars to break somewhere between 350 and 1,250 N. Wear eye protection.

1. Measure the width and thickness of the middle in three places. Use the smallest area.
2. Draw two thin pen lines 25 mm apart, centred on the middle section. Measure the exact gap.
3. Clamp only the wide ends, with the bar straight.
4. Pull at 5 mm/min until it breaks. Record the highest force.
5. Film the pen lines close up, square to the bar, or use a clip-on extensometer if there is one. Measure the gap in the last frame before the break.
6. If a bar breaks inside the grips, mark it and do not count it. Print a spare.

**Do not calculate stretch from the machine's own movement.** The grips slip, so it reads too high.

- Strength (MPa) = highest force (N) / smallest area (mm2)
- Stretch (%) = 100 x (last gap - starting gap) / starting gap

Fill in `TEST_BAR_RESULTS.csv`.

## What the results mean

Judge by the **lowest** good bar in each group, not the average.

**Egg cage at 4 ft.** Both the flat and the upright bars must reach the mark, because struts run in both directions.

| Filament | Simulated worst stretch | Lowest bar must reach |
|---|---:|---:|
| PETG | 4.9% | **6.9%** |
| PLA | 2.5% | **3.5%** (same safety margin) |

- One filament passes: use it for the cage. Both pass: use the one with more to spare.
- **Neither passes: do not print the cage.** Send me the results so it can be resized.
- The upright PETG bars are the real hurdle. With the nominal data in this project, they would split at only about 2% stretch.

**Compression cube (PLA).** The 10 kN planning load assumes the upright bars hold 30 MPa.

- Lowest upright PLA bar at 30 MPa or more: keep 10 kN.
- Below 30 MPa: planning load = 10 kN x lowest strength / 30. For example, 24 MPa gives 8 kN.

## Limits

- This is a slow pull. A drop is far faster, and plastics often stretch less when loaded fast. If the machine allows, print a second set and repeat at its top speed.
- The bars have smooth shapes. Real joints have corners that concentrate stress, so passing bars do not prove the cage will survive.
- The shape is based on ISO 527-2 type 1BA with longer ends. Describe it that way, not as a certified ISO test.

These will be the project's first physical measurements. Keep the videos and the raw machine files for the report.
