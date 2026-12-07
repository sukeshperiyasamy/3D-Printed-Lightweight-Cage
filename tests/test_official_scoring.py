"""Regression and invariant tests for ICAMC 2027 Official Competition Scoring."""

from __future__ import annotations

import unittest

from optimization.official_scoring import (
    compute_competition_metrics,
    evaluate_egg_mass_grid,
    rank_candidates_by_official_score,
)


class TestOfficialCompetitionScoring(unittest.TestCase):
    def test_known_benchmark_cases_and_rank_reversal(self) -> None:
        # Reference benchmark 1: TOPO_DUAL + tensegrity (25.82 g protector, 12 ft)
        topo = compute_competition_metrics(
            outer_cage_mass_g=21.40,
            cushion_mass_g=4.42,
            fittings_mass_g=0.0,
            adhesive_mass_g=0.0,
            egg_mass_g=50.0,
            survived_drop_height_ft=12.0,
        )
        self.assertAlmostEqual(topo["protector_mass_g"], 25.82, places=3)
        self.assertAlmostEqual(topo["total_assembly_mass_g"], 75.82, places=3)
        self.assertAlmostEqual(topo["cage_only_efficiency"], 0.4648, places=3)
        self.assertAlmostEqual(topo["official_competition_score"], 0.1583, places=4)

        # Reference benchmark 2: BCCZ + serpentine (42.53 g protector, 16 ft)
        bccz = compute_competition_metrics(
            outer_cage_mass_g=35.13,
            cushion_mass_g=7.40,
            fittings_mass_g=0.0,
            adhesive_mass_g=0.0,
            egg_mass_g=50.0,
            survived_drop_height_ft=16.0,
        )
        self.assertAlmostEqual(bccz["protector_mass_g"], 42.53, places=3)
        self.assertAlmostEqual(bccz["total_assembly_mass_g"], 92.53, places=3)
        self.assertAlmostEqual(bccz["cage_only_efficiency"], 0.3762, places=4)
        self.assertAlmostEqual(bccz["official_competition_score"], 0.1729, places=4)

        # Rank reversal check: higher cage_only_efficiency does NOT mean higher official score
        self.assertGreater(topo["cage_only_efficiency"], bccz["cage_only_efficiency"])
        self.assertGreater(bccz["official_competition_score"], topo["official_competition_score"])

        ranked = rank_candidates_by_official_score([
            {"id": "TOPO_DUAL+tensegrity", **topo},
            {"id": "BCCZ+serpentine", **bccz},
        ])
        self.assertEqual(ranked[0]["id"], "BCCZ+serpentine")
        self.assertEqual(ranked[0]["official_rank"], 1)
        self.assertEqual(ranked[1]["id"], "TOPO_DUAL+tensegrity")
        self.assertEqual(ranked[1]["official_rank"], 2)

    def test_fittings_adhesive_and_egg_mass_grid(self) -> None:
        m = compute_competition_metrics(
            outer_cage_mass_g=30.0,
            cushion_mass_g=8.0,
            fittings_mass_g=1.2,
            adhesive_mass_g=0.5,
            egg_mass_g=55.0,
            survived_drop_height_ft=14.0,
        )
        self.assertAlmostEqual(m["protector_mass_g"], 39.7, places=3)
        self.assertAlmostEqual(m["total_assembly_mass_g"], 94.7, places=3)
        self.assertAlmostEqual(m["official_competition_score"], 14.0 / 94.7, places=4)

        grid = evaluate_egg_mass_grid(
            outer_cage_mass_g=35.13,
            cushion_mass_g=7.40,
            fittings_mass_g=0.0,
            adhesive_mass_g=0.0,
            height_by_egg_mass_g={40.0: 16.0, 45.0: 16.0, 50.0: 16.0, 55.0: 14.0, 60.0: 12.0},
        )
        self.assertAlmostEqual(grid["official_score_40g"], 16.0 / 82.53, places=4)
        self.assertAlmostEqual(grid["official_score_50g"], 16.0 / 92.53, places=4)
        self.assertAlmostEqual(grid["official_score_60g"], 12.0 / 102.53, places=4)
        self.assertGreater(grid["official_score_40g"], grid["official_score_60g"])


if __name__ == "__main__":
    unittest.main()
