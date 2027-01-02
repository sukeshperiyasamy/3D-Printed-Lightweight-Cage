# PETG egg cage for the Bambu Lab A1

**Simulated only.** Nothing has been printed or dropped. Pull test bars from your own spool first (see `docs/test_bars/TEST_BAR_GUIDE.md`), then print one set and drop-test it before relying on any number here.

**This replaces the first PETG cage (209 mm, 2.2-3.0 mm struts). Do not print that one.** Its 8 ft result was wrong: the model used coarse strut pieces that averaged out bending near the joints. With finer pieces its struts stretch up to 32% at 4 ft, so some would probably break.

![Cage and egg net](PETG_cage_preview.png)

## Design

- Same lattice pattern as the FDM cube: straight columns plus body-centred diagonals, 4 cells across with a hollow centre
- 120 struts, 3.8-5.2 mm thick (the earlier lattice cage had 596)
- Two identical halves, 190 x 190 x 92 mm each, held by 16 cable ties, two at each joint pad
- Egg sits in a TPU net hung on 20 TPU straps, each hitched round a real cage joint

| Part | File | Print | Material | Mass each |
|---|---|---:|---|---:|
| Cage half | `cage_half_x2.stl` | 2 | PETG | 45.7 g |
| Egg net | `egg_net_x1.stl` | 1 | TPU 95A | 3.8 g |
| Keeper cross | `keeper_x1.stl` | 1 | TPU 95A | 0.4 g |
| Short strap | `strap_short_x12.stl` | 12 | TPU 95A | 0.19 g |
| Long strap | `strap_long_x8.stl` | 8 | TPU 95A | 0.21 g |
| Cable ties and pins | 3.6 mm ties, 1.75 mm filament | 16 + 8 | nylon / PETG | 4.5 g allowed in total |

Total: 103.9 g, or **153.9 g with a 50 g egg**.

## Simulated drops

| 50 g egg, 12 landing directions | 4 ft | 6 ft |
|---|---:|---:|
| Directions passed | **12 of 12** | 1 of 12 |
| Worst strut stretch (limit 6.9%) | **4.9%** | 25.0% |
| Lowest egg survival estimate | 92% | 83% |
| Smallest gap to the egg net | 5.5 mm | struts reach the net |

- **Score at 4 ft: 0.026 ft/g.** None of the 262 candidates searched for 6 or 8 ft met the 6.9% limit.
- **Why 6.9%:** it is the highest stretch one published study measured for printed PETG (doi:10.46519/ij3dptdi.1779348). Your PETG could still be worse, so test it.
- **The result is steady:** worst stretch is 4.5%, 4.7% and 4.9% with 1, 2 and 3 model pieces per strut diameter.
- **Other cases at 4 ft, six directions:** passes with 40 g and 60 g eggs, TPU 25% softer and PETG 15% less stiff. With TPU 25% stiffer, one flat landing gives 84.6% egg survival, just under the 85% limit. With softer TPU the gap falls to 0.8 mm.
- **Layer splitting is not ruled out.** Peak stress is above the nominal 32 MPa strength across layers. Struts could split there before stretching 4.9%.
- **PLA also passed at 4 ft in this cage**, peaking at 2.5%. Typical PLA breaks at 4%, but weak PLA breaks at 2%. Let your test bars decide.

## Printing

**Cage halves (PETG, 0.4 mm nozzle)**
- Flat pads down, as supplied. Do not scale.
- 0.20 mm layers, 4 walls, 100% infill, 5 mm outer brim
- **Tree supports on**: the level struts span up to 44.5 mm
- Remove supports gently and check every joint

**TPU parts (TPU 95A)**
- Dry the spool. On the A1, feed TPU from the external spool, not the AMS lite.
- Straps and keeper: flat, 0.20 mm layers, 100% infill. Print three spare straps.
- Net: upright as supplied, 0.16-0.20 mm layers, slow, supports on. This is the hardest print, so do it first.

## Assembly

1. Pull each strap's loop round a cage joint and pass the strap through its own loop. Short straps go on the 12 joints nearest the centre, long straps on the 8 inner corner joints. Joints on the split line are shared, so fit those 4 straps after step 4.
2. Stretch the net over the egg and close its open top with the keeper cross.
3. Push each strap's end bar through its slot in the net. Use the bar that leaves the strap just taut, then trim the rest.
4. Put a 7 mm piece of 1.75 mm filament in each pad hole as a pin, and close the halves.
5. Tie each of the 8 pads with **two** 3.6 mm cable ties, one on top of the other, through its notches, and trim. The worst simulated pull on one pad is 274 N at 4 ft. Check the rating on your packet: two ties together need at least 400 N.
6. Weigh the full assembly.

## First tests

1. Hang 1.5 kg from one strap. It should stretch, not tear or pull out of the net.
2. Drop with a 50 g dummy egg from 2 ft, then 4 ft. Film it and check every joint after each drop. Expect struts to break at 6 ft.
3. Repeat with a raw egg at 4 ft.

## Not modelled

- Weak layer bonding, print defects and damage from earlier drops
- The net itself, strap ends tearing and the cable-tie joints, which are treated as perfect
- Real TPU behaviour: a typical 95A curve is assumed
- Strut stretch is averaged over a third of a strut diameter. Local notches and joint corners see more

Re-run: `scripts/p2_petg_strap_cage_final.py`. Search: `scripts/p2_petg_strap_safe_search.py`. Data: `optimization/p2_petg_strap_final.jsonl`, `optimization/p2_petg_strap_mesh_check.json`.
