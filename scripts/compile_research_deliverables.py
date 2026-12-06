"""Compile curated research databases, CSV matrices, material properties, benchmarks, and BibTeX from verified local catalogs."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"
RESEARCH_DIR = ROOT / "research"


def _bibtex_key(rec: dict) -> str:
    authors = rec.get("authors") or ["Unknown"]
    first_a = re.sub(r"[^A-Za-z]", "", (authors[0].split(",")[0].split()[-1] if authors[0] else "Anon")) or "Anon"
    yr = str(rec.get("year") or "0000")
    return f"{first_a}{yr}_{rec['id']}"


def _categorize_topic(rec: dict) -> str:
    t = (rec.get("title") or "").lower()
    if "eggshell" in t or "egg" in t:
        return "Eggshell Impact & Fracture Mechanics"
    if "hollow" in t or "i-beam" in t or "bamboo" in t:
        return "Hollow-Strut & High-I Lattices"
    if "auxetic" in t or "re-entrant" in t:
        return "Auxetic Negative-Poisson Metamaterials"
    if "tpms" in t or "gyroid" in t or "minimal surface" in t:
        return "TPMS Sheet vs Strut Lattices"
    if "pa12" in t or "polyamide" in t or "multi jet fusion" in t:
        return "PA12 SLS / MJF Polymer & AM Processes"
    if "tpu" in t or "elastomeric" in t or "sandwich" in t or "rebound" in t:
        return "TPU Impact Cushioning & Cyclic Recovery"
    if "graded" in t or "gradient" in t:
        return "Functionally Graded Metamaterials"
    if "hierarchical" in t or "hybrid" in t or "plate-lattice" in t:
        return "Hierarchical & Hybrid Truss-Shell Architectures"
    if "geodesic" in t or "spherical" in t:
        return "Geodesic / Spherical Shell Buckling"
    return "Lattice Compression & AM Energy Absorption"


def build_literature_files(catalog: list[dict]) -> None:
    clean_recs = [r for r in catalog if r["id"] not in ("P31", "P55")]

    # 1) literature_database.json
    enriched = []
    for r in clean_recs:
        ev = r.get("evidence") or {}
        enriched.append({
            "id": r["id"],
            "bib_key": _bibtex_key(r),
            "category": _categorize_topic(r),
            "title": r["title"],
            "authors": r["authors"],
            "year": r["year"],
            "journal": r["journal"],
            "volume": r.get("volume"),
            "issue": r.get("issue"),
            "pages": r.get("pages"),
            "doi": r["doi"],
            "cited_by": r.get("cited_by", 0),
            "access_status": r["access"],
            "local_full_text_file": r.get("full_text_file"),
            "key_material_process_lines": (ev.get("material_process_lines") or [])[:4],
            "key_geometry_test_lines": (ev.get("geometry_and_test_lines") or [])[:4],
            "key_performance_lines": (ev.get("performance_metric_lines") or [])[:5],
        })
    (RESEARCH_DIR / "literature_database.json").write_text(json.dumps(enriched, indent=2), encoding="utf-8")

    # 2) literature_matrix.csv
    with (RESEARCH_DIR / "literature_matrix.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ID", "BibKey", "Year", "Category", "Journal", "DOI", "Access", "FullTextFile", "CitedBy", "Title", "VerifiedEvidenceSnippet"])
        for e in enriched:
            snip = " | ".join((e["key_performance_lines"] or e["key_geometry_test_lines"] or e["key_material_process_lines"])[:2])
            w.writerow([
                e["id"], e["bib_key"], e["year"] or "not reported", e["category"], e["journal"] or "not reported",
                e["doi"], e["access_status"], e["local_full_text_file"] or "none", e["cited_by"],
                e["title"], snip[:280],
            ])

    # 3) references.bib
    bib_lines = []
    for e in enriched:
        authors_str = " and ".join(e["authors"]) if e["authors"] else "Unknown"
        bib_lines.append(f"@article{{{e['bib_key']},")
        bib_lines.append(f"  title = {{{e['title']}}},")
        bib_lines.append(f"  author = {{{authors_str}}},")
        if e["journal"]:
            bib_lines.append(f"  journal = {{{e['journal']}}},")
        if e["year"]:
            bib_lines.append(f"  year = {{{e['year']}}},")
        if e.get("volume"):
            bib_lines.append(f"  volume = {{{e['volume']}}},")
        if e.get("issue"):
            bib_lines.append(f"  number = {{{e['issue']}}},")
        if e.get("pages"):
            bib_lines.append(f"  pages = {{{e['pages']}}},")
        if e["doi"]:
            bib_lines.append(f"  doi = {{{e['doi']}}},")
        bib_lines.append("}")
        bib_lines.append("")
    (RESEARCH_DIR / "references.bib").write_text("\n".join(bib_lines), encoding="utf-8")
    print(f"Saved literature_database.json, literature_matrix.csv, references.bib ({len(enriched)} entries, "
          f"{sum(1 for e in enriched if e['access_status']=='FULL_TEXT_LOCAL')} FULL_TEXT_LOCAL)")


def build_material_and_benchmark_csvs() -> None:
    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    with (RESEARCH_DIR / "material_properties.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "MaterialID", "Name", "Process", "Density_g_cm3", "Exy_MPa", "Ez_MPa", "Z_to_XY_ModulusRatio",
            "CompressiveYield_MPa", "TensileStrength_Z_MPa", "Elongation_pct", "PoissonRatio",
            "IndicativeCost_INR_kg_Range", "SourceNotes_And_LiteratureCrossRef"
        ])
        for mid, m in mats.items():
            exy = float(m["youngs_modulus_xy_mpa"]["nominal"])
            ez = float(m["youngs_modulus_z_mpa"]["nominal"])
            w.writerow([
                mid, m["name"], m["process"], m["density_g_cm3"]["nominal"], exy, ez, round(ez / exy, 3),
                m["yield_strength_compression_mpa"]["nominal"], m["tensile_strength_z_mpa"]["nominal"],
                m["elongation_at_break_pct"]["nominal"], m["poisson_ratio"],
                f"{m['cost_inr_per_kg']['min']}-{m['cost_inr_per_kg']['max']}", m["notes"],
            ])

    # Strictly observed verbatim benchmarks from local full texts (no invented values!)
    bench_rows = [
        ["BM-01", "P12", "10.3390/polym13224032", "Polymers 2021 13(22):4032", "TPU 95A (FDM)", "BCC & ECC sandwich 60x60x26.4 mm (12 mm cell, D=2.4/2.8/3.2 mm)", "Dynamic Drop SATRA TM142 (8.5 kg, h=50 mm, v0=990 mm/s)", "Table 1 porosities: BCC 83.5/78.3/72.7%, ECC 78.5/72.1/65.4%; Sec 3.1-3.2: FE max_def BCC-D2.4=19.6 mm, BCC-D3.2=13.2 mm, ECC-D2.4=13.5 mm (g-max=9.8), ECC-D3.2=9.0 mm (g-max=15); Exp R=0.98(def), 0.89(g-max)", "Primary Dynamic Impact Reproduction Benchmark (OpenCourant 3D + BEAM)"],
        ["BM-02", "P04", "10.3390/ma19091823", "Materials 2026 19(9):1823", "316L SS (SLM)", "50x50x52 mm (10x10x10 cells, 5 mm cell, BCC D=1.0 mm vs G/D/P TPMS)", "Quasi-static 5 mm/min + Impact 35 m/s FE", "Table 3: BCC spec_plat=158.19 MPa/kg, SEA=7.36 kJ/kg, eps_pl=0.37; P-surf spec_plat=250.67 MPa/kg, SEA=16.28 kJ/kg; Gyroid spec_plat=365.8 MPa/kg, SEA=25.4 kJ/kg; Impact peak_accel BCC=2.42e4 vs P-surf=3.20e5 m/s^2; Table 2 over-mass TPMS +16.8-28.3% vs truss +0.9-10.7%", "Primary Quasi-Static Compression Reproduction Benchmark (CalculiX *NLGEOM+*PLASTIC)"],
        ["BM-03", "P09", "10.1016/j.ijmecsci.2025.110245", "Int J Mech Sci 2025 294:110245", "TPU (FDM, E=18.2 MPa, nu=0.475)", "30x30x30 mm (5x5x5 cells, P30 c=0.525, G30 c=0.461, D30 c=0.257)", "Cyclic compression 20 mm/min to CS=0.60", "Table 4 actual mass: P30=8.92g, G30=9.52g, D30=11.27g vs 8.21g CAD; Table B5 Cycle-1 SED(J/kg): P30=165.2, IWP30=254.5, G30=294.4, D30=636.4; UD(%): 43.48-57.87%", "Primary Polymeric TPMS Stiffness & Energy Ordering Benchmark (CalculiX 3D)"],
        ["BM-04", "P16", "10.3390/polym15030713", "Polymers 2023 15(3):713", "SLA Acrylic Resin 1 & Tough Resin 2", "76.2x76.2x76.2 mm Octet-truss (3^3..6^3, L=9..18 mm, R=0.5..1.5 mm)", "Quasi-static 0.762 mm/s (0.01/s)", "Sec 4.2.1: Resin 1 tensile sy=46 MPa, eps_f=0.09 (brittle oscillations); Resin 2 sy=23 MPa, eps_f=1.90, toughness=39 MJ/m^3; Resin 2 R0.5 EA increases +1132% (0.02->0.29 MJ/m^3) from L=18->9 mm", "Polymer Octet Strut Failure Mode vs Ductility Baseline"],
        ["BM-05", "P10", "10.1038/s41598-026-36271-1", "Sci Rep 2026 TPU Rebound", "TPU 98A (FDM, E=200 MPa, nu=0.46)", "38x30x34 mm 5-layer hexagonal/graded lattices (#1-#5), 10.12-16.67 g", "3-cycle compression 5 mm/min to 20 mm", "Sec Results: Uniform dense #2 EA=3979.98 mJ (cycle 3); Vertically graded #3 highest SEA=264.62 mJ/g, ERR=51.44%, RDR<13%, SDR=97.41%; Beamless #5 failed diag collapse (lowest SDR=43.17%)", "Graded vs Uniform Rebound & Transverse Stabilization Evidence"],
        ["BM-06", "P36", "10.3390/polym17212817", "Polymers 2025 17(21):2817", "PA12 (MJF)", "30x30x10 mm (3x3x1 Octet, 10 mm cell, ~30% RD)", "Quasi-static MTS 25 kN compression", "Abstract & L553: Circular Octet SEA=0.79 J/g; Rotated elliptical high-I Octet SEA=0.92 J/g (+16% via up to 4x higher Euler buckling moment I)", "MJF PA12 Cross-Sectional Moment-of-Inertia Design Justification"],
        ["BM-07", "P52", "10.3390/polym14214595", "Polymers 2022 14(21):4595", "PLA vs PLA+<20%CF (FDM)", "TPMS Primitive/Gyroid/Diamond 6 & 12 mm cell", "Quasi-static compression", "Table 2: PLA E=2865 MPa, sigma_t=56 MPa, elong=8%; PLA+CF E=4950 MPa (+73%), sigma_t=48 MPa, elong=2% (-75% ductility)", "CF Stiffness vs Brittleness Tradeoff Baseline"],
        ["BM-08", "P54", "10.5539/jfr.v1n4p96", "J Food Res 2012 1(4):96", "Hen's Eggshell (Raw)", "Intact hen egg compressed along X-blunt, X-sharp, Z-equator", "Compression 0.0167, 0.167, 1.67 mm/s & drop bar", "Table 3-5: Mean Z-axis rupture force 24.57 N (0.0167 mm/s) -> 29.28 N (1.67 mm/s); Blunt X 27.47 -> 36.21 N; Sharp X 33.75 -> 44.88 N", "Quantitative Eggshell Equator Fracture Ceiling Justification"],
        ["BM-09", "P02", "10.1021/acsmaterialsau.1c00017", "ACS Mater Au 2021", "Paraffin-templated porous photopolymer + ABS shell", "ABS outer casing + 63 vol% porous DIW cubic lattice liner", "Egg drop height = 1.5 m (~5 ft)", "Sec Conclusions / Fig 7: Egg protected with 63 vol% porous liner survived 1.5 m undamaged; pure solid resin control with macro holes shattered", "Porous Micro-Compliant Cushioning Egg Drop Benchmark"],
        ["BM-10", "P37", "10.1016/j.jmrt.2023.09.061", "J Mater Res Technol 2023", "PA12 (SLS) vs PlasGray (DLP)", "20x20x20 mm lattices, RD=0.23 Gyroid & trusses", "Quasi-static compression", "Abstract L35: PA12 SLS Gyroid at RD=0.23 achieved 68% energy absorption efficiency", "SLS PA12 Plateau Energy Efficiency Reference"],
    ]
    with (RESEARCH_DIR / "experimental_benchmarks.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["BenchmarkID", "PaperID", "DOI", "Citation", "MaterialProcess", "SpecimenGeometry", "TestMethod", "VerbatimReportedMetrics", "ProjectRole"])
        w.writerows(bench_rows)
    print("Saved material_properties.csv & experimental_benchmarks.csv cleanly.")


def build_prior_art_files() -> None:
    entries = [
        {
            "id": "PA-01",
            "name": "MOAMMM European Egg Drop Challenge (CIRP GmbH)",
            "source_type": "Official Press Release (3druck.com / H2020 Grant 862015)",
            "local_source_file": "research/prior_art/PA-01_MOAMMM_3druck.txt",
            "url": "https://3druck.com/en/press-releases-2/crashing-instead-of-hiding-easter-egg-rescue-at-cirp-gmbh-54107490/",
            "competition_rules": "3D-printed protective shell/lattice housing raw egg dropped onto hard surface at IMDEA Materials (Madrid) analogous to bicycle helmet impact absorption.",
            "winning_architecture": "Sacrificial energy-absorbing elastomer/polymer lattice cage absorbing impact via severe localized structural deformation.",
            "material": "EOS PA2200 (PA12) and EOS TPU 1301",
            "printing_technology": "SLS (EOS powder-bed systems)",
            "cage_dimensions": "not reported",
            "cage_mass": "not reported",
            "max_sustained_load": "not applicable (impact challenge)",
            "max_survived_drop_height_m": 2.0,
            "failure_mechanisms": "Under-damped stiff/low-damping designs transferred shock wave directly to the shell causing internal fracture; winning design sustained major sacrificial shell damage to keep egg intact.",
            "energy_absorption_mechanisms": "Sacrificial lattice collapse + elastomeric hysteresis in SLS TPU 1301 / PA2200.",
            "cad_stl_available": "No (proprietary industrial hackathon entries)",
            "evidence_quality": "High (H2020 MOAMMM industrial research press release)",
            "compatibility_with_icamc_2027": "High for Prototype 2 insights (proves sacrificial compliance over over-stiff transmission and validates SLS PA12/TPU 1301).",
        },
        {
            "id": "PA-02",
            "name": "MakerGear Modern Egg Drop Competition - Red Radish Rocket",
            "source_type": "Competition Report (PAST Foundation)",
            "local_source_file": "research/prior_art/PA-02_MakerGear_PastFoundation.txt",
            "url": "https://www.pastfoundation.org/post/the-classic-eggdrop-experiment-with-an-applied-stem-twist",
            "competition_rules": "Single contiguous 3D-printed file, <= 200 g filament (<= 150 g later editions), no glue/tape/foam/parachutes/external hardware; progressive rounds.",
            "winning_architecture": "Red Radish Rocket (conical Falcon-rocket-inspired crumpled landing leg + integrated lattice nose cone).",
            "material": "FDM thermoplastic filament (exact polymer grade not reported)",
            "printing_technology": "FDM/FFF",
            "cage_dimensions": "not reported",
            "cage_mass_g": "<= 200 g limit (exact printed mass not reported)",
            "max_sustained_load": "not applicable",
            "max_survived_drop_height_m": "Round 1: 1.3 m (source printed '7\'', conversion discrepancy noted); Round 2: 4.3 m (14 ft) survived into Top-3 final (Round 3 target 7.8 m / 25 ft 6 in)",
            "failure_mechanisms": "Insufficient single-piece compliant travel or stiff tail strikes in higher drops.",
            "energy_absorption_mechanisms": "Printable deployable/compliant landing legs & integrated lattice crumple zone in single monolithic print.",
            "cad_stl_available": "No",
            "evidence_quality": "High primary educational competition report (August 2020, 11 schools)",
            "compatibility_with_icamc_2027": "Very high (identical <= 200 g mass spirit and hard-drop progression format).",
        },
        {
            "id": "PA-03",
            "name": "McMaster Materials Olympics DomesDay - Aetheris V2",
            "source_type": "Secondary Engineering Search / McMaster Materials Olympics Portfolio",
            "local_source_file": "web_search (shauryabhushan.me DNS unreachable offline)",
            "url": "https://shauryabhushan.me/experience/domesday",
            "competition_rules": "Materials Olympics DomesDay compressive dome test: 140-200 mm gauges, < 2 kg total weight, < 10 mm member thickness, maximize sustained compressive load / weight.",
            "winning_architecture": "Aetheris V2 (triangulated geodesic / hourglass / Voronoi lattice dome balancing buckling resistance with open load paths).",
            "material": "PLA+ vs Glass-Fiber Nylon trade-off evaluated (cost vs stiffness)",
            "printing_technology": "FDM/FFF (modeled in Fusion 360)",
            "cage_dimensions": "140-200 mm dome gauge (exact Aetheris V2 mm unknown)",
            "cage_mass": "< 2000 g rule (exact mass unknown)",
            "max_sustained_load": "unknown",
            "max_survived_drop_height_m": "not applicable (compression challenge)",
            "failure_mechanisms": "Strut Euler buckling and nodal corner stress concentration in un-triangulated frames.",
            "energy_absorption_mechanisms": "Continuous triangulated geodesic dome membrane force distribution.",
            "cad_stl_available": "No",
            "evidence_quality": "Medium (author portfolio offline during DNS check; competition rules verified via McMaster search)",
            "compatibility_with_icamc_2027": "High for Prototype 1 compression dome stabilization and directly inspired AEGIS geodesic shell.",
        },
        {
            "id": "PA-04",
            "name": "CADimensions Engineer vs. Engineer - Thundercone",
            "source_type": "Official Engineering Case Study (CADimensions)",
            "local_source_file": "research/prior_art/PA-04_CADimensions_Thundercone.txt",
            "url": "https://resources.cadimensions.com/cadimensions-resources/the-cadimensions-egg-drop-challenge",
            "competition_rules": "Defend raw egg against falling brick dropped 2-4 ft (0.61-1.22 m) ONTO egg-holder structure (Note: inverted test kinematics vs dropping egg).",
            "winning_architecture": "Thundercone: sacrificial outer cone with 'hit me' crumple tip + suspended hanging inner egg basket isolated from outer shell impact.",
            "material": "Nylon CF10 (10% chopped carbon fiber nylon)",
            "printing_technology": "FDM (Stratasys F370 / F370 CR)",
            "cage_dimensions": "not reported",
            "cage_mass": "not reported",
            "max_sustained_load": "not reported (brick drop impact from 2-4 ft survived)",
            "max_survived_drop_height_m": "0.61-1.22 m (2-4 ft brick dropped onto cage)",
            "failure_mechanisms": "Rigid sliding faceplates transmitted impact impulse into egg base.",
            "energy_absorption_mechanisms": "Geometric impact deflection (conical nose) + suspended hanging inner egg basket decoupling inner bay from outer crush zone.",
            "cad_stl_available": "No (SOLIDWORKS 3DEXPERIENCE internal case)",
            "evidence_quality": "High engineering competition write-up (Jan 21, 2025)",
            "compatibility_with_icamc_2027": "Conceptual inspiration for suspended inner egg bay decoupled from sacrificial outer crumple zone (AEGIS core principle).",
        },
        {
            "id": "PA-05",
            "name": "Slant 3D - The Ultimate 3D Printing Egg Drop Challenge",
            "source_type": "Engineering Competition Video (YouTube)",
            "local_source_file": "web_search (youtube.com)",
            "url": "https://www.youtube.com/results?search_query=Slant+3D+egg+drop+challenge",
            "competition_rules": "20 ft (6.1 m) drop onto hard concrete target; FDM 3D printed plus 1 mandated sheet of paper; egg must remain visible.",
            "winning_architecture": "Thin-walled sacrificial outer crush fins + internal printed compliant flexible fingers / cradle.",
            "material": "FDM polymer + 1 sheet paper",
            "printing_technology": "FDM/FFF",
            "cage_dimensions": "not reported",
            "cage_mass": "not reported",
            "max_sustained_load": "not applicable",
            "max_survived_drop_height_m": "6.1 m (20 ft)",
            "failure_mechanisms": "Stiff unyielding housings shattered egg against concrete.",
            "energy_absorption_mechanisms": "Predictable buckling of thin outer fins + compliant internal finger suspension prolonging deceleration impulse.",
            "cad_stl_available": "No",
            "evidence_quality": "Medium (public YouTube challenge documentation)",
            "compatibility_with_icamc_2027": "High for Prototype 2 impulse-lengthening compliant fingers + visible egg inspection concept.",
        },
        {
            "id": "PA-06",
            "name": "Thingiverse - Egg Drop Challenge Winner (NicoC7)",
            "source_type": "Community STL Repository (Thingiverse)",
            "local_source_file": "web_search (thingiverse.com)",
            "url": "https://www.thingiverse.com/search?q=NicoC7+egg+drop",
            "competition_rules": "University multi-meter organic-material egg drop challenge.",
            "winning_architecture": "Cartridge-in-tube pneumatic damper with spin-stabilizing exterior aerodynamic fins and low-infill TPU/Filaflex crush tip.",
            "material": "PLA outer tube + Filaflex/TPU low-infill bottom bumper",
            "printing_technology": "FDM/FFF",
            "cage_dimensions": "not reported",
            "cage_mass": "not reported",
            "max_sustained_load": "not applicable",
            "max_survived_drop_height_m": "multi-meter university drop (exact m not reported)",
            "failure_mechanisms": "Rigid landing without flexible tip breaks shell.",
            "energy_absorption_mechanisms": "Air damping through tight tube clearance + sacrificial low-infill elastomeric bottom bumper.",
            "cad_stl_available": "Yes (STL on Thingiverse)",
            "evidence_quality": "Medium (maker community report)",
            "compatibility_with_icamc_2027": "Low/Medium (fins/air-piston orientation-dependent; vulnerable if cage tumbles onto side vs isotropic AEGIS).",
        },
        {
            "id": "PA-07",
            "name": "Printables - Ultimate Egg Drop Capsule (Gizmo Gurus)",
            "source_type": "Community STL Repository (Printables)",
            "local_source_file": "web_search (printables.com)",
            "url": "https://www.printables.com/search/models?q=Ultimate+Egg+Drop+Capsule",
            "competition_rules": "Classroom/STEM egg drop capsule (screw-together two halves; optional cotton + small parachute).",
            "winning_architecture": "Threaded hollow egg-shaped thin-wall shell (0% infill, 3 perimeters).",
            "material": "TPU strongly recommended (or PLA)",
            "printing_technology": "FDM/FFF (0.2 mm layer, 3 perimeters, 0% infill, no supports)",
            "cage_dimensions": "Sized for standard/XL chicken egg (~60-75 mm OD inferred from fit description; exact not reported)",
            "cage_mass": "not reported",
            "max_sustained_load": "not applicable",
            "max_survived_drop_height_m": "4.5-10 m with optional padding/parachute (unverified without parachute)",
            "failure_mechanisms": "Hollow rigid PLA without TPU shell thickness transmits peak shock.",
            "energy_absorption_mechanisms": "0%-infill pneumatic bladder flexure of elastomeric TPU shell.",
            "cad_stl_available": "Yes (STL on Printables)",
            "evidence_quality": "Medium (community repository)",
            "compatibility_with_icamc_2027": "Incompatible if parachute/cotton padding used (banned in ICAMC); demonstrates 0%-infill hollow elastomeric shell concept.",
        },
        {
            "id": "PA-08",
            "name": "GitHub - CNCKitchen TamaDroppy Telemetry Egg",
            "source_type": "Open-Source Hardware Repository (GitHub)",
            "local_source_file": "web_search (github.com/CNCKitchen/TamaDroppy)",
            "url": "https://github.com/CNCKitchen/TamaDroppy",
            "competition_rules": "Digital instrumented egg proxy for quantitative G-force impact logging.",
            "winning_architecture": "ADXL375 high-G accelerometer + XIAO nRF52840 inside 3D-printed egg-profile shell.",
            "material": "Rigid plastic shell enclosing PCB/battery",
            "printing_technology": "FDM/FFF",
            "cage_dimensions": "Standard egg geometry proxy",
            "cage_mass": "Matches raw egg proxy (~50-60 g)",
            "max_sustained_load": "not applicable",
            "max_survived_drop_height_m": "Logs exact G-profile rather than sacrificial survivability",
            "failure_mechanisms": "Telemetry instrumentation tool.",
            "energy_absorption_mechanisms": "Diagnostic verification tool for measuring peak deceleration before sacrificing real eggs.",
            "cad_stl_available": "Yes (GitHub STL/firmware)",
            "evidence_quality": "High open-source engineering instrumentation project",
            "compatibility_with_icamc_2027": "Highly recommended experimental testbed tool before live Prototype 2 drops at IIT Guwahati!",
        },
        {
            "id": "PA-09",
            "name": "ACS Materials Au Porous Photopolymer Egg Drop (P02)",
            "source_type": "Peer-Reviewed Open-Access Full Text",
            "local_source_file": "research/papers/P02_ACS_Materials_Au_Porous_Egg.txt",
            "url": "https://doi.org/10.1021/acsmaterialsau.1c00017",
            "competition_rules": "1.5 m laboratory drop test comparing porous photopolymer lattice wrap vs solid resin control inside ABS shell.",
            "winning_architecture": "ABS rigid outer casing enclosing 63 vol% micro-porous cubic lattice inner buffer.",
            "material": "ABS shell + DIW cured flexible photopolymer elastomer (paraffin-leached 63 vol% open pores)",
            "printing_technology": "FDM (ABS) + DIW 3D printing (porous elastomer)",
            "cage_dimensions": "not reported numerically (two cubic lattices wrapping egg inside ABS sphere)",
            "cage_mass": "not reported",
            "max_sustained_load": "not reported (2 kg compressive cylinder demonstration)",
            "max_survived_drop_height_m": 1.5,
            "failure_mechanisms": "Pure cured resin control with macro holes transmitted high-G shock and shattered egg; open micro-porosity prevented shock transmission.",
            "energy_absorption_mechanisms": "Dual rigid outer shell + micro-porous compliant inner viscoelastic dissipation (Neo-Hookean/Ogden validated).",
            "cad_stl_available": "No",
            "evidence_quality": "Very high (ACS Materials Au peer-reviewed experiment)",
            "compatibility_with_icamc_2027": "Direct peer-reviewed proof of rigid-outer + porous-compliant-inner hybrid architecture (core inspiration for AEGIS).",
        },
    ]

    (RESEARCH_DIR / "prior_art_database.json").write_text(json.dumps(entries, indent=2), encoding="utf-8")
    with (RESEARCH_DIR / "prior_art_matrix.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ID", "Name", "Architecture", "Material", "Process", "Dimensions", "Mass", "MaxDrop_m", "FailureMode", "EnergyAbsorption", "CAD_Available", "EvidenceQuality", "ICAMC2027_Compatibility", "SourceURL"])
        for e in entries:
            w.writerow([
                e["id"], e["name"], e["winning_architecture"], e["material"], e["printing_technology"],
                e["cage_dimensions"], e.get("cage_mass") or e.get("cage_mass_g", "not reported"),
                e["max_survived_drop_height_m"], e["failure_mechanisms"], e["energy_absorption_mechanisms"],
                e["cad_stl_available"], e["evidence_quality"], e["compatibility_with_icamc_2027"], e["url"],
            ])
    print(f"Saved prior_art_database.json & prior_art_matrix.csv ({len(entries)} entries)")


def main() -> int:
    catalog = json.loads((PAPERS_DIR / "verified_master_catalog.json").read_text(encoding="utf-8"))
    build_literature_files(catalog)
    build_material_and_benchmark_csvs()
    build_prior_art_files()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
