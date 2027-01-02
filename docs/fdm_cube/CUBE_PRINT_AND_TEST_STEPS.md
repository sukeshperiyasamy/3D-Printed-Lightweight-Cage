# PLA cube: print and test steps

Goal: a finished Stage 2 compression video by **25 January 2027**. Slicer settings are in [PRINT_GUIDE.md](PRINT_GUIDE.md).
All strength figures here are **simulated**. Nothing has been printed or tested yet.

## Target dates

| Dates | Job |
|---|---|
| 2-3 Jan | Print the corner test piece. Book the testing machine. Send the organiser questions |
| 3-5 Jan | Print the trial cube and lid (about 22 hours) |
| 5-9 Jan | Print the video cube and a spare, once the trial cube passes its checks |
| 8-12 Jan | Trial test: load the first cube until it fails |
| 13-18 Jan | Film the video cube |
| 19-22 Jan | Spare days for a repeat. Edit the video |
| 23 Jan | Submit, two days early |

The Stage 1 report is due 15 January, in the middle of this.

## Ask the organisers first

1. The website says "standard weights added gradually". Is a universal testing machine, holding each load for 15 seconds, accepted instead?
2. Does a load step still count if the egg cracks, or if one strut cracks but the cube holds?

Do not film the final video until question 1 is answered.

## A. Print

You need about 450 g of plain PLA for three cubes, three lids and the test piece. Use one spool if possible.

1. Print `TEST_PIECE_corner.stl` with supports off.
2. Check it: every strut joined, no drooping diagonals, no gaps, and no layers splitting when squeezed by hand.
3. If it fails, change one thing, then print it again:
   - drooping struts: slow down and add cooling, then try tree supports
   - splitting layers: nozzle 5 C hotter and less cooling
4. Print the lid and the trial cube with exactly the settings that passed. Write the settings down.
5. Check the trial cube before printing more:
   - each side is 100.0 mm or less
   - cube plus lid weighs under 200 g (expect 125-140 g)
   - a ball just over 50 mm goes in through the top
   - the lid does not stand above the top face
   - top and bottom faces are flat: it does not rock on a flat table
6. Print the video cube and the spare with the same spool and settings. Write a number on each.

## B. Book the testing machine

Ask the lab for:

- a compression machine of **at least 30 kN** (simulated collapse is 20.0-23.5 kN)
- two flat plates, each larger than 100 x 100 mm
- **load control**, so it can hold a set force for 15 seconds. Holding the position instead lets the force fall
- a clear shield, and permission to test with a raw egg inside

Do not stack weights by hand. The planning load is about 1,000 kg and PLA can shatter suddenly.

## C. Trial test (cube 1)

1. Weigh the cube with its lid, and weigh the egg (40-60 g, no cracks).
2. Put the egg in with its long axis upright and fit the lid. If the lid will not sit flush, use a smaller egg.
3. Put the cube on a tray or plastic sheet, centred, printed bottom face down.
4. Apply 0.1 kN to settle it. Check that both faces touch the plates evenly.
5. Go up in **1 kN steps** to 8 kN, then **0.5 kN steps**. Hold each for **15 seconds**.
6. At each step, record the load, movement, any cracking sound and whether the egg looks intact.
7. Carry on until the cube breaks. Film it all: it shows where and how the cube fails.
8. The result is the **last step held for the full 15 seconds**, not the peak load.

| Trial result | What to do |
|---|---|
| 10 kN or more | Film the video cube |
| 7-10 kN | Usable, but look at where it broke. Layer splitting: improve the print settings first |
| Below 7 kN | Do not film yet. Send me the photos and load log |
| Egg cracks before the cube | Check whether the egg touched the lid or struts |

These cut-offs are our own guide, not competition rules.

## D. Stage 2 video (cube 2)

Show these in one continuous shot if you can:

1. Team name and date
2. The cube measured on all three sides
3. The cube with lid on the scale, with the reading clear
4. The egg on the scale, then going into the cube
5. The full loading run, with the **cube, load reading and a running timer** all visible
6. Each step called out loud: "5 kN, holding for 15 seconds"
7. The egg taken out and shown after the test

Use a tripod and a second phone on the load display. Keep the original files and the machine's data file.

The marks are 35 for load per gram, 10 for the video and 5 for the plan for the final.

**Load per gram = last valid load (N) / cube mass with lid (g).** Example: 10,000 N / 135 g = 74 N/g.

Record every test in [CUBE_TEST_LOG.csv](CUBE_TEST_LOG.csv).
