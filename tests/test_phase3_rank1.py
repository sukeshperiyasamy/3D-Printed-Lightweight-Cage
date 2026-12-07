"""Unit and artifact verification tests for Phase 3 Mission Rank #1 deliverables."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


class TestPhase3Rank1Components(unittest.TestCase):
    def test_eggshell_fracture_model_calibration(self) -> None:
        from simulations.eggshell_model import EggshellFractureModel, monte_carlo_egg_survival

        mdl = EggshellFractureModel(egg_mass_g=50.0)
        lit = mdl.validate_against_literature()
        # P54 bare flat plate equatorial rupture ~24.6-29.3 N
        eq27 = lit["p54_flat_platen_equator_27N"]
        self.assertGreater(eq27["sigma_tensile_max_mpa"], 16.0)
        self.assertLess(eq27["sigma_tensile_max_mpa"], 24.0)
        # P53 pole dome at 49 N near threshold
        pole49 = lit["p53_flat_platen_dome_49N"]
        self.assertGreater(pole49["sigma_tensile_max_mpa"], 14.0)
        # Conforming TPU sleeve distributes force -> >95% survival at 44 N / 80 G
        cush44 = lit["distributed_tpu_sleeve_44N_80G"]
        self.assertGreater(cush44["p_intact"], 0.95)
        # Rigid rib contact (3.5 mm) at 95 N shatters egg (<5% intact)
        rib95 = lit["bottomed_out_rigid_rib_95N_180G"]
        self.assertLess(rib95["p_intact"], 0.05)

        mc = monte_carlo_egg_survival(44.0, 80.0, contact_patch_radius_mm=16.5, loading_rate_m_s=3.5, n_trials=60)
        self.assertGreater(mc["mean_survival_prob"], 0.90)

    def test_four_tpu_cushion_specimens_watertight(self) -> None:
        from cad.cushion_specimens import build_cushion_specimen

        for ctype in ("serpentine", "gyroid", "honeycomb", "tensegrity"):
            m, meta = build_cushion_specimen(ctype)
            self.assertTrue(meta["is_watertight"], f"{ctype} not watertight")
            self.assertEqual(meta["n_components"], 1, f"{ctype} multiple disconnected parts")
            self.assertGreater(meta["mass_tpu95a_g"], 3.0)
            self.assertLess(meta["mass_tpu95a_g"], 25.0)
            self.assertGreater(m.volume(), 2500.0)

    def test_explicit_audit_energy_and_bottomout_logic(self) -> None:
        from simulations.impact.explicit_audit import CUSHION_SPECS, evaluate_cushion_and_eggshell

        mock_ok = {
            "KE0_J": 1.2,
            "plastic_work_J": 0.45,
            "relative_cushion_stroke_mm": 12.0,
            "cage_crush_stroke_mm": 18.0,
            "peak_egg_G_filtered": 75.0,
            "v0_m_s": 5.9,
        }
        res_ok = evaluate_cushion_and_eggshell(mock_ok, bay_radial_clearance_mm=22.0, outer_shell_stroke_mm=50.0, cushion_spec=CUSHION_SPECS["serpentine"], n_mc=40)
        self.assertFalse(res_ok["cushion_bottomed_out"])
        self.assertGreater(res_ok["mc_P_intact_pct"], 95.0)

        mock_bot = dict(mock_ok, relative_cushion_stroke_mm=25.0, peak_egg_G_filtered=210.0)
        res_bot = evaluate_cushion_and_eggshell(mock_bot, bay_radial_clearance_mm=22.0, outer_shell_stroke_mm=50.0, cushion_spec=CUSHION_SPECS["serpentine"], n_mc=40)
        self.assertTrue(res_bot["cushion_bottomed_out"])
        self.assertLess(res_bot["effective_patch_radius_mm"], 10.0)

    def test_phase3_deliverables_present_and_populated(self) -> None:
        required_docs = [
            ROOT / "docs" / "SIMULATION_AUDIT.md",
            ROOT / "docs" / "MATERIAL_CALIBRATION_PLAN.md",
            ROOT / "docs" / "PHYSICAL_TEST_PLAN.md",
            ROOT / "docs" / "PROTOTYPE_MANUFACTURING_GUIDE.md",
            ROOT / "docs" / "PHASE3_REPORT.md",
        ]
        for p in required_docs:
            self.assertTrue(p.exists(), f"Missing doc: {p}")
            self.assertGreater(p.stat().st_size, 1500, f"Doc too short: {p}")

        common_csv = ROOT / "optimization" / "COMMON_ARCHITECTURE_RANKING.csv"
        impact_csv = ROOT / "optimization" / "IMPACT_OPTIMIZATION_RESULTS.csv"
        self.assertTrue(common_csv.exists(), "Missing COMMON_ARCHITECTURE_RANKING.csv")
        self.assertTrue(impact_csv.exists(), "Missing IMPACT_OPTIMIZATION_RESULTS.csv")

        with common_csv.open(encoding="utf-8") as fh:
            common_rows = list(csv.DictReader(fh))
        fams = {r["arch_family"] for r in common_rows}
        for req in ("FCC", "BCCZ", "TOPO_DUAL", "AEGIS_V2", "OCT-BASE-001"):
            self.assertIn(req, fams)

        with impact_csv.open(encoding="utf-8") as fh:
            imp_rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(imp_rows), 8)
        cushions_tested = {r["cushion_type"] for r in imp_rows}
        self.assertEqual(cushions_tested, {"serpentine", "gyroid", "honeycomb", "tensegrity"})


if __name__ == "__main__":
    unittest.main()
