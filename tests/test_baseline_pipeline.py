"""Unit and regression checks for ICAMC 2027 Phase 1 baseline geometry and FEA."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import unittest
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.octet_truss import build_octet_graph, build_octet_solids
from cad.geometry_checks import evaluate_geometry_and_rules
from simulations.beam_fea import run_beam_compression_fea
from simulations.impact.egg_drop_analytical import analyze_egg_drop_case


class BaselinePipelineTests(unittest.TestCase):
    def test_egg_drop_physics_consistency(self) -> None:
        res_4 = analyze_egg_drop_case(4.0, cage_mass_g=60.0, cushion_mass_g=10.0, egg_mass_g=50.0)
        res_8 = analyze_egg_drop_case(8.0, cage_mass_g=60.0, cushion_mass_g=10.0, egg_mass_g=50.0)
        self.assertAlmostEqual(res_8["score_P_ft_per_g_incl_egg"], 8.0 / 120.0, places=4)
        self.assertAlmostEqual(res_8["total_impact_energy_J"], 2.0 * res_4["total_impact_energy_J"], places=2)

    def test_baseline_rules_and_equilibrium(self) -> None:
        cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
        mat = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"][
            cfg["material_id"]
        ]
        graph = build_octet_graph(cfg)
        body, plug, _ = build_octet_solids(cfg, graph=graph)
        summary = evaluate_geometry_and_rules(body, cfg, float(mat["density_g_cm3"]["nominal"]), plug_solid=plug)

        self.assertTrue(summary["all_checks_passed"], f"Rule check failed: {summary['checks']}")
        self.assertLess(summary["estimated_total_mass_g"], 200.0)
        self.assertEqual(summary["dimensions_mm"], [100.0, 100.0, 100.0])

        fea = run_beam_compression_fea(
            graph,
            E_mpa=float(mat["youngs_modulus_z_mpa"]["nominal"]),
            poisson=float(mat["poisson_ratio"]),
            sigma_yield_comp_mpa=float(mat["yield_strength_compression_mpa"]["nominal"]),
            sigma_tensile_z_mpa=float(mat["tensile_strength_z_mpa"]["nominal"]),
            estimated_mass_g=summary["estimated_total_mass_g"],
        )
        # Global vertical force equilibrium: sum(RF_top) + sum(RF_bot) ~ 0
        self.assertLess(fea["balance_error_n"], 1e-3)
        self.assertGreater(fea["ref_reaction_force_n"], 100.0)
        self.assertTrue(len(fea["global_buckling_multipliers"]) >= 1)


if __name__ == "__main__":
    unittest.main()
