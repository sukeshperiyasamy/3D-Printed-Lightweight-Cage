# ICAMC 2027 Design Challenge 01 — Verified Competition Rule Matrix

**Challenge:** ICAMC 2027 · Design Challenge 01 · A 3D Printed Lightweight Cage  
**Host / Organisers:** Indian Institute of Technology Guwahati (IIT Guwahati) & Innovative Society of Additive Manufacturing and Characterization (ISAMC); Industry partner: AnyD Materials Private Limited  
**Primary Official Source:** <https://icamc.in/icamc-2027-challenge/> (retrieved 2026-12-06)  
**Secondary Source:** <https://www.voxelmatters.com/3d-printed-egg-cage-iit-guwahati-challenges-students-to-protect-an-egg-from-a-fall/> (Roksana Slusarczyk, 2026-12-02)  
**Contact:** `registration@icamc.in` | WhatsApp Mr. Syed: `+91 78388 61963`

---

## 1. Eligibility & AI-Assisted Engineering Verification

| Item | Status | Official Statement / Finding | Action / Implication |
| :--- | :--- | :--- | :--- |
| **Participant Eligibility** | **Officially Confirmed** | Open to any student currently enrolled at a college in India, and school students aged 16+ (Class 11–12), solo or teams of up to 2. Mixed school/college teams allowed. Under-18 participants require parent/guardian consent and must attend finals with a parent, guardian, or teacher. **Working professionals are NOT eligible.** | **USER ACTION REQUIRED:** Verify your current enrolled student status in India (college or Class 11–12, age 16+) before paying the non-refundable ₹590 fee. |
| **AI-Assisted Engineering** | **Partially Verified (Needs Full Brief Check)** | Public Design Challenge 01 page explicitly prohibits AI-written essays *only* in the separate Kids (10–16) Essay Competition. For Design Challenge 01, the registration declaration states *"We will use our own ideas"* and Stage 1 requires a 3-page report *"backed by FEA, analytical modelling or published research."* No ban on computational optimization, CAD automation, or AI-assisted engineering is stated publicly. | Core design concepts, engineering trade-offs, and writing must be owned and defended by the team. Inspect the post-registration **full competition brief** and ask organizers if AI-tool disclosure is required in the Stage 1 report. |
| **Registration & Full Brief Access** | **Officially Confirmed** | Open 20 Nov 2026 – 1 Jan 2027. Fee: ₹590 per team (₹500 + 18% GST, non-refundable, UPI `isamciitg@canara`). Full competition brief, Stage 1 template, Team ID, and WhatsApp invite are sent within 2 working days *after* registration verification. | Register early once eligibility is confirmed so we obtain the full competition brief and Stage 1 template immediately. |

---

## 2. Competition Timeline & Scoring Matrix

### 2.1 Verified Timeline

| Milestone | Date | Deliverable / Event | Source Classification |
| :--- | :--- | :--- | :--- |
| Team Registration | 20 Nov 2026 – 1 Jan 2027 | Online form + ₹590 UPI payment | Officially Confirmed |
| Full Brief & Template | Within 2 working days of verification | Full competition brief, Stage 1 template, Team ID, WhatsApp invite | Officially Confirmed |
| **Stage 1 Submission** | **By 15 Jan 2027** | 3-page concept report covering both prototypes (FEA / analytical / literature) | Officially Confirmed |
| **Stage 2 Submission** | **By 25 Jan 2027** | Video of step-by-step compression test (15 s hold per standard weight step) | Officially Confirmed |
| Finalist Announcement | 27 Jan 2027 | Top 10 teams selected for IIT Guwahati finals | Officially Confirmed |
| **Stage 3 Live Final** | **24 or 25 Feb 2027** | Live egg-drop competition at IIT Guwahati | Officially Confirmed |
| Conference & Finalist Stay | 24–27 Feb 2027 | Free stay/food for 10 finalist teams + free ICAMC 2027 pass (25–27 Feb) | Officially Confirmed |

### 2.2 Verified Scoring System & Judging Panel

- **Judging Panel (Officially Confirmed):** Dr. R. L. Narayan (IIT Delhi), Dr. Ajeet Kumar (IIT Guwahati), Dr. Prateek Saxena (IIT Mandi), Mr. Samkett Shah (3D Printing Expert).
- **Stage 1 — Concept Report (25 marks total):**
  - Technical / engineering rigour: **10 marks**
  - Design for Additive Manufacturing (DfAM): **10 marks**
  - Presentation: **5 marks**
- **Stage 2 — Compression Test Video (50 marks total):**
  - Load-to-mass efficiency (highest valid load / cube mass): **35 marks**
  - Video quality / compliance: **10 marks**
  - Plan for final (egg-drop strategy): **5 marks**
- **Stage 3 — Live Egg Drop Final:**
  - Ranked by best intact-egg performance efficiency score:
    $$P = \frac{\text{Drop Height (ft)}}{\text{Complete Assembly Mass (g)}}$$
  - Example on official site: $8\text{ ft} / 120\text{ g} = 0.0667\text{ ft/g}$.
- **Prizes (Officially Confirmed):** 1st ₹1,00,000 | 2nd ₹50,000 | 3rd ₹25,000 | 4th–10th ₹5,000 each (total ₹2,10,000, advertised as ₹2,00,000+ pool). Travel is self-funded.

---

## 3. Technical Requirements Matrix

### Category A — Officially Confirmed Requirements (`icamc.in`)

| ID | Prototype | Parameter | Official Requirement |
| :--- | :--- | :--- | :--- |
| `REQ-A01` | Both | Shared Architecture | Both Prototype 1 and Prototype 2 **must use the same load-bearing structural architecture**; outer geometry, size, and materials may be adapted per test. |
| `REQ-A02` | Both | Manufacturing | Must be 3D-printed. **Any 3D-printable material** and any geometry are permitted. |
| `REQ-A03` | Prototype 1 (Cube) | Outer Envelope | `100 × 100 × 100 mm` cube. |
| `REQ-A04` | Prototype 1 (Cube) | Central Cavity | Any shape, large enough to accommodate a sphere **over 50 mm in diameter**. |
| `REQ-A05` | Prototype 1 (Cube) | Egg Inside Compression | **Keep a raw egg (40–60 g) inside the cavity during the compression test.** |
| `REQ-A06` | Prototype 1 (Cube) | Mass Limit | Strictly **under 200 g**, including all fittings and auxiliary parts. |
| `REQ-A07` | Prototype 1 (Cube) | Loading Protocol | Compressed between **two rigid parallel plates**, standard weights added gradually, **each step held for 15 seconds**. |
| `REQ-A08` | Prototype 1 (Cube) | Performance Metric | Highest valid load per gram of cube mass. |
| `REQ-A09` | Prototype 2 (Egg Cage) | Quantity | Bring **at least two identical cages** to the live final. |
| `REQ-A10` | Prototype 2 (Egg Cage) | Geometry | Same architecture as Prototype 1; outer size and shape are team's choice. |
| `REQ-A11` | Prototype 2 (Egg Cage) | Egg & Cushioning | Medium raw chicken egg (**40–60 g**), held snugly. **Internal cushioning is allowed.** |
| `REQ-A12` | Prototype 2 (Egg Cage) | Drop Protocol | Free fall onto **concrete**, starting at **4 ft** (up to **2 attempts** to qualify), increasing by **2 ft** each subsequent round (6, 8, 10, ... ft). |
| `REQ-A13` | Prototype 2 (Egg Cage) | Aerodynamic Restriction | **No parachutes or devices that slow down the fall.** |
| `REQ-A14` | Prototype 2 (Egg Cage) | Performance Metric | $P = \text{Drop height (ft)} / \text{Complete assembly mass (g)}$, egg completely intact. |

### Category B — Information from Secondary Sources (`voxelmatters.com`, Dec 2, 2026)

| Item | Detail | Notes |
| :--- | :--- | :--- |
| Pedigree | Based on classic egg-drop challenge by Prof. Atul Chokshi (IISc) and Dr. R. Lakshmi Narayan (IIT Delhi), adapted from paper to 3D printing. | Explains judge Dr. Narayan's emphasis on strength-to-weight, buckling vs fracture, and DfAM. |
| Conference Organisers | Jointly organized by IIT Guwahati, IIT Kharagpur, and NERIST; conference sessions 26–27 Feb 2027 (official page lists free finalist access 25–27 Feb 2027). | Consistent with official ICAMC page. |
| Printing Service | ARC (`+91 78388 61963`) confirmed as paid option for teams without printers. | Also confirmed in official FAQ. |

### Category C — Unverified Assumptions (Must NOT Be Treated as Rules)

| ID | Assumption | Why Unverified | Engineering Impact |
| :--- | :--- | :--- | :--- |
| `ASM-01` | "Valid load" in Prototype 1 requires the egg inside to remain uncracked AND structural integrity without total collapse. | Official webpage says *"Keep a raw egg (40–60 g) inside the cavity during the compression test"* and *"Highest valid load per gram"*, without defining exact egg-survival or deflection cutoff publicly. | We must design Prototype 1 so the inner cavity experiences negligible intrusion/strain up to peak load AND verify exact failure/validity definition in the full brief. |
| `ASM-02` | "Complete assembly mass" in Prototype 2 includes the egg + cage + internal cushioning + fasteners. | Official example: `8 ft / 120 g = 0.0667 ft/g`. A 40–60 g egg + ~60–80 g cage = ~120 g strongly suggests egg is included, OR a ~120 g cage alone. | **Critical:** Whether the denominator is $m_{\text{cage}}+m_{\text{cushion}}+m_{\text{egg}}$ or $m_{\text{cage}}+m_{\text{cushion}}$ changes optimal cage mass! Optimize for low cage mass (~35–75 g) which dominates under *both* interpretations, and verify in full brief. |
| `ASM-03` | Stage 1 (25 marks) + Stage 2 (50 marks) = 75 marks determines Top 10 finalist selection, with Stage 3 final starting from clean slate (or combined?). | Official FAQ says Stage 1 out of 25 and Stage 2 out of 50, then 10 best teams compete at IIT Guwahati ranked by best intact-egg score $P$. | Verify exact finalist selection weightings and tie-breakers in full brief. |
| `ASM-04` | Multi-material printing, sacrificial crush zones, elastomer/TPU internal suspension, and two-piece interlocking/hinged access for egg insertion are allowed. | Public FAQ explicitly says *"Any material you can 3D print"* and *"Internal cushioning allowed"*, and Prototype 1 allows *"fittings and auxiliary parts"* (counted in <200 g). | Needs verification on whether non-3D-printed cushioning (e.g. foam/silicone) is allowed or if internal cushioning must also be 3D-printed (e.g., TPU lattice). Designing 100% 3D-printed TPU/polymer cushioning avoids any ambiguity! |
| `ASM-05` | What counts as "same structural architecture" between Prototype 1 and Prototype 2. | Not quantitatively defined on public webpage (e.g., same unit-cell topology vs. identical cell scale/material). | Keep the primary load-bearing unit-cell topology (e.g., functionally graded / hybrid lattice family) identical across both prototypes, only adapting outer envelope (100 mm cube vs conformal impact shell) and density grading. |

### Category D — Questions Requiring Organizer Clarification (Before Finalizing Stage 1 / Stage 2)

1. **Prototype 1 Egg Survival & Failure Criterion:** During the Stage 2 compression test, must the raw egg inside the 50+ mm cavity remain uncracked for a load step to be "valid"? What constitutes end-of-test (egg breakage, visible strut fracture, or set deflection)?
2. **Prototype 1 Standard Weights & Load Apparatus:** For the self-recorded Stage 2 video, what range of loads do teams typically apply with "standard weights" (e.g., barbell/calibration plates, deadweight stack, or calibrated lever/screw frame), and are there maximum load or platen flatness rules? What if a lattice sustains >200–500 kg (2–5 kN), which is impractical/unsafe with stacked hand weights without a guided rig or UTM?
3. **Prototype 1 Egg Access & Fittings:** Is a two-part interlocking/clamped cube or removable top/side lattice hatch permitted for inserting the raw egg into the central cavity, provided the total assembly with fittings is <200 g and fits within 100 × 100 × 100 mm?
4. **Prototype 2 "Complete Assembly Mass" Definition:** In $P = \text{Height (ft)} / \text{Complete Assembly Mass (g)}$, does "complete assembly mass" include the 40–60 g raw chicken egg, or only the 3D-printed cage + cushioning + fasteners?
5. **Prototype 2 Internal Cushioning & Multi-Material Rules:** Must the "internal cushioning" and all components of Prototype 2 also be 3D-printed (e.g., 3D-printed TPU suspension/pads), or are non-printed foams/rubber bands allowed? Are multi-material combinations (e.g., rigid CF-nylon/PETG outer lattice + TPU inner cradle) permitted?
6. **Prototype 2 Sacrificial / Modular Replacement Between Rounds:** Teams must bring "at least two identical cages." If a cage suffers plastic crush damage at 6 ft or 8 ft while protecting the egg, can a team switch to their second identical cage for the next round, or must one cage survive all cumulative rounds (or is the second cage a backup for the 4 ft second attempt / damage)?
7. **Definition of "Same Structural Architecture":** Can Prototype 1 use a rigid engineering polymer (e.g., CF-PETG / CF-PA / PLA+) and Prototype 2 use a tougher/more ductile polymer or graded wall thickness while sharing the identical unit-cell lattice topology?
8. **AI Tool Usage Disclosure:** Are computational optimization, generative CAD scripts, and AI-assisted research/drafting tools permitted for Design Challenge 01 as long as all designs and engineering claims are verified and owned by the student team?
9. **Dimensional Tolerances:** What dimensional tolerance applies to the `100 × 100 × 100 mm` outer envelope (e.g., `100.0 ± 0.5 mm` or strictly `≤ 100.0 mm`) and the `> 50 mm` sphere cavity check (e.g., verified with a 50 mm+ go-gauge sphere)?
