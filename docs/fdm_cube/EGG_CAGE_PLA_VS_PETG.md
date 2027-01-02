# Egg cage filament: PLA or PETG?

> **Superseded on 2 January 2027. Do not use the strut results below.** They used coarse strut pieces, which understate stretch near joints, so neither filament's 8 ft result can be trusted. In the redesigned cage both filaments passed at 4 ft. See `docs/petg_cage/PETG_CAGE_GUIDE.md`.

**Use PETG for the egg cage.** PLA struts are predicted to snap even at the 4 ft starting height. Keep PLA for the compression cube.

**Simulated only.** Uncalibrated model with nominal filament data. Nothing has been printed or dropped.

## What was compared

- The same 242 mm cage in both filaments, which fits the 256 mm bed of a Bambu Lab A1
- The cube's 5-cell column-and-diagonal lattice, stretched to 48 mm cells, with 596 equal struts
- 50 g egg, soft TPU cushion assumed attached, six landing directions, single drops

## Result for 1.8 mm struts (lightest version)

| | PLA | PETG |
|---|---:|---:|
| Cage mass | 72.2 g | 74.0 g |
| Total mass with egg | 128.7 g | 130.4 g |
| Highest drop passing the egg checks | 8 ft | 8 ft |
| Worst strut stretch at 4 / 6 / 8 ft | 6.8 / 8.3 / 9.8% | 7.1 / 8.6 / 9.2% |
| Stretch at break, typical (range) | 4% (2-7%) | 15% (8-35%) |
| Struts past the typical breaking point at 4 / 6 / 8 ft | 7 / 8 / 9 | 0 / 0 / 0 |
| Score if the cage holds | not valid, struts break | 0.061 ft/g at 8 ft |

Thicker struts (2.2 and 2.6 mm) did not stop PLA breaking and added 35-76 g. With the weakest PETG in the range, one strut passes its breaking point at 6 ft.

**Check this choice with test bars.** It depends on PETG stretching much further than PLA. One published study found the opposite for its printed samples: PETG reached at most 6.9%, and PLA was more ductile (doi:10.46519/ij3dptdi.1779348).

## Limits

- Broken struts are counted but not removed, so PLA's 8 ft egg result is optimistic.
- Strut stretch is averaged over half a strut. Real joints see more, so PETG's margin is smaller than it looks.
- Layer bonding, print defects and repeated drops are not modelled.
- A lighter 4-cell version (28-57 g) ran the cushion out of travel in at least one direction at 4 ft in both filaments. Its cushion mounting needs redesign before it can be judged.

## What this means for the design

This lattice is too stiff in flat and edge landings: it crushes only 2-7 mm, so the cushion does nearly all the work and runs out at 10 ft. At 0.061 ft/g it scores under half of the nylon cage P2-LT-02 (0.135 ft/g at 14 ft). A competitive FDM cage needs fewer struts that bend more, and a cushion that is actually attached.

Data: `optimization/p2_fdm_filament_compare.jsonl`. Script: `scripts/p2_fdm_filament_compare.py`.
