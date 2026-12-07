"""Verification suite for Phase 4 Official Scoring, Credibility Audit, Persistent Optuna, and Calibration Coupons."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parent.parent


class TestPhase4OfficialVerification(unittest.TestCase):
    def test_persistent_optuna_db_and_jsonl_checkpoints(self) -> None:
        db_p = ROOT / "optimization" / "optuna_official_score.db"
        jsonl_p = ROOT / "optimization" / "official_score_trials.jsonl"
        sum_p = ROOT / "optimization" / "official_score_optimization_summary.json"
        self.assertTrue(db_p.exists(), "Missing persistent Optuna SQLite DB")
        self.assertTrue(jsonl_p.exists(), "Missing incremental JSONL trial log")
        self.assertTrue(sum_p.exists(), "Missing official_score_optimization_summary.json")

        conn = sqlite3.connect(str(db_p))
        try:
            cur = conn.execute("SELECT COUNT(*) FROM trials")
            n_db = int(cur.fetchone()[0])
        finally:
            conn.close()
        self.assertGreaterEqual(n_db, 20)

        data = json.loads(sum_p.read_text(encoding="utf-8"))
        fin = data["verified_finalists"]
        self.assertGreaterEqual(len(fin), 6)
        top = fin[0]
        self.assertIn("official_score_40g", top)
        self.assertIn("official_score_50g", top)
        self.assertIn("official_score_60g", top)
        self.assertIn("credibility_audit", top)
        self.assertIn("mesh_3x_vs_2x_beam_subdivision", top["credibility_audit"])
        self.assertGreater(top["official_score_50g"], 0.14)
        # Ensure official competition score is strictly less than cage-only diagnostic
        self.assertLess(top["official_score_50g"], top["cage_only_efficiency"])

    def test_eggshell_lockup_spike_rejection(self) -> None:
        from simulations.eggshell_model import EggshellFractureModel

        mdl = EggshellFractureModel(egg_mass_g=50.0)
        # Verify unphysical 223.5 G / 109.6 N lock-up spike no longer passes trivially on curved cellular pads
        spike = mdl.evaluate_peak_tensile_stress_mpa(
            109.6, 223.5, contact_patch_radius_mm=15.5, orientation="equator", loading_rate_m_s=5.0, cushion_distribution_factor=1.05
        )
        self.assertGreater(spike["sigma_tensile_max_mpa"], 21.0)
        self.assertLess(spike["p_intact"], 0.35)

    def test_corrected_leaderboard_csv_columns_and_order(self) -> None:
        csv_p = ROOT / "optimization" / "CORRECTED_CANDIDATE_LEADERBOARD.csv"
        self.assertTrue(csv_p.exists())
        with csv_p.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(rows), 40)
        scores = [float(r["official_competition_score"]) for r in rows]
        self.assertEqual(scores, sorted(scores, reverse=True))

    def test_material_calibration_coupons_watertight(self) -> None:
        from cad.calibration_coupons import generate_all_material_coupons

        with tempfile.TemporaryDirectory() as td:
            res = generate_all_material_coupons(Path(td))
        self.assertEqual(len(res), 3)
        for item in res:
            self.assertTrue(item["is_watertight"], f"Coupon {item['coupon_id']} not watertight")
            self.assertGreater(item["volume_mm3"], 2000.0)

    def test_final_design_freeze_reconciliation_and_quotation_bom(self) -> None:
        from cad.topo_opt import build_topo_dual_p2_shell
        from simulations.impact.explicit_audit import _polygon_section_factors

        fa20, fi20 = _polygon_section_factors(20)
        self.assertAlmostEqual(fa20, 0.98363, places=4)
        self.assertAlmostEqual(fi20, 0.96758, places=4)

        # Ensure intact inner cradle bay ring is NOT severed (volume >= 55,000 mm^3 for OPT4_01 SERP)
        dens = np.asarray(json.loads((ROOT / "optimization" / "_topo_dual_cache.json").read_text(encoding="utf-8"))["density_full"], dtype=np.float64)
        cfg_serp = {"architecture": "topo_dual", "cage_outer_size_mm": 290.6, "p2_n_cells": 4, "p2_inner_cradle_outer_r_mm": 75.3, "p2_outer_truncation_r_mm": 145.3, "p2_d_inner_mm": 2.35, "p2_d_outer_mm": 2.16, "p2_hollow_ratio": 0.0}
        m_s, _, gr_s, _ = build_topo_dual_p2_shell(dens, cfg_serp)
        self.assertEqual(m_s.status().name, "NoError")
        self.assertEqual(len(m_s.decompose()), 1)
        self.assertEqual(len(gr_s.edges), 186)
        self.assertGreater(m_s.volume(), 55000.0)

        # Verify VERIFIED_FINAL_LEADERBOARD.csv covers 40..60 g eggs with <0.25 g solver mass parity
        v_csv = ROOT / "optimization" / "VERIFIED_FINAL_LEADERBOARD.csv"
        self.assertTrue(v_csv.exists())
        with v_csv.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(rows), 20)
        for r in rows:
            self.assertLess(abs(float(r["mass_parity_err_g"])), 0.25)

        # Verify quotation package BOM is complete and 100% watertight
        q_bom = ROOT / "PRINTING_QUOTATION_PACKAGE" / "QUOTE_BOM_SUMMARY.csv"
        self.assertTrue(q_bom.exists())
        with q_bom.open(encoding="utf-8") as fh:
            brows = list(csv.DictReader(fh))
        self.assertGreaterEqual(len(brows), 13)
        for br in brows:
            self.assertEqual(br["watertight"], "True")
            stl_p = ROOT / "PRINTING_QUOTATION_PACKAGE" / br["folder"] / br["stl_filename"]
            self.assertTrue(stl_p.exists(), f"Missing quotation STL: {stl_p}")

        for req_doc in (
            ROOT / "docs" / "FINAL_DESIGN_FREEZE.md",
            ROOT / "docs" / "CAD_FEA_RECONCILIATION_REPORT.md",
            ROOT / "docs" / "EXPERIMENTAL_DATA_RECORDING_TEMPLATE.csv",
            ROOT / "docs" / "FINAL_PHYSICAL_TEST_CHECKLIST.md",
        ):
            self.assertTrue(req_doc.exists() and req_doc.stat().st_size > 1000, f"Missing/tiny {req_doc}")


if __name__ == "__main__":
    unittest.main()
