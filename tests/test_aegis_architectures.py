"""Unit tests for Hollow-Strut, Geodesic Dome, and AEGIS CAD + FEA integration across Prototype 1 & Prototype 2."""

from __future__ import annotations

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.geometry_checks import evaluate_geometry_and_rules
from simulations.beam_fea import run_beam_compression_fea


def _base_cfg(aid: str, arch: str, **ov) -> dict:
    cfg = {
        "design_id": aid,
        "architecture": arch,
        "material_id": "PA12_MJF",
        "external_size_mm": [100.0, 100.0, 100.0],
        "n_cells": [4, 4, 4],
        "strut_diameter_mm": 2.2,
        "strut_segments": 10,
        "junction_node_scale": 1.20,
        "plate_style": "ribbed_ring",
        "top_plate_thickness_mm": 1.6,
        "bottom_plate_thickness_mm": 1.6,
        "bottom_hole_diameter_mm": 38.0,
        "inset_envelope": True,
        "outer_boundary_frame": True,
        "prune_dangling_struts": True,
        "min_printable_feature_mm": 1.15,
        "print_fill_factor": 0.99,
        "egg_cavity": {
            "shape": "sphere",
            "sphere_diameter_mm": 58.0,
            "center_mm": [50.0, 50.0, 50.0],
            "required_min_sphere_mm": 50.5,
            "egg_clearance_ellipsoid_mm": [44.0, 44.0, 57.0],
        },
        "egg_insertion_opening": {
            "mode": "top_access_shaft",
            "opening_diameter_mm": 51.0,
            "plug_flange_thickness_mm": 1.2,
            "plug_ledge_width_mm": 2.4,
            "plug_clearance_mm": 0.25,
        },
    }
    cfg.update(ov)
    return cfg


class TestAegisAndNewArchitectures(unittest.TestCase):
    def setUp(self) -> None:
        self.mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
        self.assertIn("PA12_SLS", self.mats)
        self.assertIn("PA12_MJF", self.mats)
        self.assertIn("TPU_SLS_MJF", self.mats)

    def test_hollow_geodesic_aegis_prototype1_and_prototype2(self) -> None:
        rho_pa12 = float(self.mats["PA12_MJF"]["density_g_cm3"]["nominal"])
        E_pa12 = float(self.mats["PA12_MJF"]["youngs_modulus_z_mpa"]["nominal"])
        cases = [
            ("TEST-HOLLOW", "hollow_strut", {"hollow_ratio": 0.50, "d_vert_mm": 3.3, "d_diag_mm": 2.35, "d_horiz_mm": 1.65, "radial_grade": 0.25, "add_vertical_columns": True}),
            ("TEST-GEODESIC", "geodesic", {"hollow_ratio": 0.0, "d_vert_mm": 2.85, "d_geo_inner_mm": 2.05, "d_geo_outer_mm": 2.15, "d_diag_mm": 2.10}),
            ("TEST-AEGIS", "aegis", {"hollow_ratio": 0.50, "d_vert_mm": 3.55, "d_geo_inner_mm": 2.10, "d_geo_outer_mm": 2.25, "d_diag_mm": 2.15}),
        ]
        for aid, arch, ov in cases:
            cfg = _base_cfg(aid, arch, **ov)
            body, plug, g = build_graph_solids(cfg)
            rep = evaluate_geometry_and_rules(body, cfg, rho_pa12, plug_solid=plug)
            chk = rep["checks"]
            self.assertTrue(chk["watertight"], f"{aid} P1 not watertight")
            self.assertEqual(rep["connected_components"], 1, f"{aid} P1 disconnected")
            self.assertTrue(chk["cavity_gt_50mm_sphere"], f"{aid} P1 sphere overlap")
            self.assertTrue(chk["cavity_fits_raw_egg"], f"{aid} P1 egg overlap")
            self.assertTrue(chk["envelope_le_100mm"], f"{aid} P1 outside 100 mm envelope")
            self.assertLess(rep["estimated_total_mass_g"], 200.0, f"{aid} P1 exceeds 200g")

            if arch in ("hollow_strut", "aegis"):
                self.assertIsNotNone(g.inner_radii)
                self.assertGreater(float(g.inner_radii.max()), 0.2)

            # Verify beam solver runs with hollow or solid cross-sections cleanly
            b_fea = run_beam_compression_fea(
                g, E_mpa=E_pa12, poisson=0.39, sigma_yield_comp_mpa=50.0,
                sigma_tensile_z_mpa=46.0, estimated_mass_g=rep["estimated_total_mass_g"],
            )
            self.assertGreater(b_fea["effective_stiffness_n_per_mm"], 200.0)
            self.assertGreater(b_fea["conservative_failure_onset_n"], 200.0)

            # Prototype 2 parity
            p2_cfg = dict(
                cfg,
                cage_outer_size_mm=164.0,
                p2_n_cells=4,
                p2_d_inner_mm=1.65,
                p2_d_outer_mm=1.05,
                p2_inner_cradle_outer_r_mm=45.0,
                p2_outer_truncation_r_mm=84.0,
            )
            c2, tpu2, g2, st2 = build_egg_drop_graph_cage(p2_cfg)
            self.assertEqual(c2.status().name, "NoError", f"{aid} P2 cage manifold error")
            self.assertEqual(tpu2.status().name, "NoError", f"{aid} P2 TPU manifold error")
            self.assertEqual(len(c2.decompose()), 1, f"{aid} P2 cage disconnected")
            self.assertGreater(st2["effective_crush_stroke_mm"], 20.0)

    def test_phase3_deliverables_and_validation_integrity(self) -> None:
        import json
        from pathlib import Path

        root = Path(__file__).resolve().parent.parent

        # 1. Research databases & full-text corpus (>=30 required, 44 domain full texts present)
        pa = json.loads((root / "research" / "prior_art_database.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(pa), 9)

        lit = json.loads((root / "research" / "literature_database.json").read_text(encoding="utf-8"))
        self.assertGreaterEqual(len(lit), 45)
        full_texts = [
            r for r in lit
            if r.get("access_status") == "FULL_TEXT_LOCAL"
            and r.get("local_full_text_file")
            and (root / "research" / "papers" / Path(r["local_full_text_file"]).name).exists()
        ]
        self.assertGreaterEqual(len(full_texts), 30)

        for doc in (
            root / "research" / "PRIOR_ART_REVIEW.md",
            root / "research" / "LITERATURE_REVIEW.md",
            root / "research" / "RESEARCH_GAPS.md",
            root / "research" / "DESIGN_RECOMMENDATIONS.md",
            root / "research" / "SIMULATION_VALIDATION_PLAN.md",
            root / "research" / "references.bib",
            root / "docs" / "AEGIS_RESEARCH_AND_DESIGN_REPORT.md",
        ):
            self.assertTrue(doc.exists() and doc.stat().st_size > 500, f"Missing or tiny doc: {doc}")

        # 2. Published computational benchmark validation (compression + impact)
        bm = json.loads((root / "simulations" / "validation" / "published_benchmark_validation.json").read_text(encoding="utf-8"))
        for key in ("benchmark_1_p12_impact_tpu95a", "benchmark_2a_p04_compression_316l", "benchmark_2b_p09_compression_tpu_tpms"):
            self.assertIn(key, bm)
            self.assertGreaterEqual(len(bm[key]["cases"]), 2)

        # 3. Extended materials DB preserves baseline 6 + adds PA12_SLS, PA12_MJF, TPU_SLS_MJF
        mats = json.loads((root / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
        for req_m in ("PLA_STD", "PLA_PLUS", "PETG", "CF_PETG", "CF_PA", "TPU_95A", "PA12_SLS", "PA12_MJF", "TPU_SLS_MJF"):
            self.assertIn(req_m, mats)

        # 4. Dual-stage AEGIS study & process coverage
        st = json.loads((root / "optimization" / "aegis_study_summary.json").read_text(encoding="utf-8"))["results"]
        by_id = {r["design_id"]: r for r in st}
        self.assertIn("CTRL-OCTET-UNIF", by_id)
        for arch_req in ("octet_graded", "gyroid_tpms", "bccz", "geodesic", "auxetic_reentrant", "hierarchical", "hollow_strut", "hybrid_truss_shell", "aegis"):
            self.assertTrue(any(r["architecture"] == arch_req for r in st), f"Missing arch {arch_req}")
        mjf = by_id["AEGIS-PA12-MJF"]
        sls = by_id["AEGIS-PA12-SLS"]
        self.assertTrue(mjf["stage2_top10_qualified"])
        self.assertTrue(sls["stage2_top10_qualified"])
        self.assertGreater(mjf["stage3_score_ft_per_g_single"], by_id["CTRL-OCTET-UNIF"]["stage3_score_ft_per_g_single"])


if __name__ == "__main__":
    unittest.main()
