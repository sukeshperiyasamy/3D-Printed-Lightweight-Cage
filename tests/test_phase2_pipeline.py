"""Phase 2 regression & physics verification tests for ICAMC 2027 modules."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import unittest
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.topology_graphs import build_architecture_graph, build_graph_solids
from cad.implicit_tpms import build_implicit_solids
from cad.egg_drop_cage import build_egg_drop_graph_cage
from cad.geometry_checks import evaluate_geometry_and_rules, manifold_to_trimesh
from simulations.beam_fea import run_beam_compression_fea
from simulations.impact.openradioss_impact import simulate_analytical_single_and_repeated_drop


def _phase2_base_cfg() -> dict:
    cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    cfg["inset_envelope"] = True
    cfg["plate_style"] = "ribbed_ring"
    cfg["egg_insertion_opening"] = {
        "mode": "top_access_shaft",
        "opening_diameter_mm": 51.0,
        "plug_flange_thickness_mm": 1.2,
        "plug_ledge_width_mm": 2.4,
        "plug_clearance_mm": 0.25,
    }
    return cfg


class Phase2PipelineTests(unittest.TestCase):
    def test_stepped_plug_has_seating_flange(self) -> None:
        """Audit Fix: Plug must include upper flange wider than top shaft radius so it cannot drop onto egg."""
        cfg = _phase2_base_cfg()
        cfg["architecture"] = "octet_graded"
        body, plug, _ = build_graph_solids(cfg)
        self.assertIsNotNone(plug)
        tm_plug = manifold_to_trimesh(plug)
        bmin, bmax = tm_plug.bounds
        max_r = float(np.max(np.hypot(tm_plug.vertices[:, 0] - 50.0, tm_plug.vertices[:, 1] - 50.0)))
        r_shaft = 0.5 * cfg["egg_insertion_opening"]["opening_diameter_mm"]
        self.assertGreater(max_r, r_shaft + 1.0)
        self.assertGreater(bmax[2], 99.5)

    def test_beam_subdivision_captures_single_column_buckling(self) -> None:
        """Audit Fix: Subdividing struts (n_sub=2) eliminates 1-elem DOF lock-out in global eigen-buckling."""
        cfg = _phase2_base_cfg()
        cfg["architecture"] = "bccz"
        g = build_architecture_graph(cfg)
        fea = run_beam_compression_fea(g, E_mpa=2600.0, poisson=0.35, sigma_yield_comp_mpa=58.0, sigma_tensile_z_mpa=30.0, estimated_mass_g=90.0, subdivide_per_strut=2)
        self.assertIsNotNone(fea["load_global_eigen_buckle_n"])
        self.assertGreater(fea["load_global_eigen_buckle_n"], 500.0)
        self.assertLess(fea["balance_error_n"], 1e-2)

    def test_watertight_tpms_and_graph_architectures(self) -> None:
        """Competing architectures generate valid watertight <200g geometries with >50.5mm cavity."""
        cfg = _phase2_base_cfg()
        for arch in ("bccz", "kagome", "gyroid_tpms"):
            c = dict(cfg)
            c["architecture"] = arch
            if arch == "gyroid_tpms":
                c["tpms_cell_size_mm"] = 33.33
                c["wall_thickness_mm"] = 1.45
                body, plug, _ = build_implicit_solids(c, grid_n=75)
            else:
                body, plug, _ = build_graph_solids(c)
            geom = evaluate_geometry_and_rules(body, c, 1.24, plug_solid=plug)
            self.assertTrue(geom["is_watertight"], f"{arch} not watertight")
            self.assertTrue(geom["all_checks_passed"], f"{arch} failed checks: {geom['checks']}")

    def test_egg_drop_cage_and_lightweight_cradle(self) -> None:
        """Prototype 2 shares architecture, builds lightweight (~8-13g) TPU cradle, and predicts 4ft survival for soft suspension."""
        spec = {
            "design_id": "TEST-P2-BCCZ",
            "architecture": "bccz",
            "cage_outer_size_mm": 168.0,
            "p2_n_cells": 4,
            "p2_d_inner_mm": 1.60,
            "p2_d_outer_mm": 1.02,
            "p2_inner_cradle_outer_r_mm": 47.0,
            "p2_outer_truncation_r_mm": 88.0,
        }
        cage, tpu, graph, stats = build_egg_drop_graph_cage(spec)
        self.assertGreater(len(graph.edges), 100)
        tpu_mass_est = stats["tpu_cradle_volume_mm3"] * 1e-3 * 1.21 * 0.97
        self.assertLess(tpu_mass_est, 16.0)
        ana = simulate_analytical_single_and_repeated_drop(
            cage_mass_g=40.0, cushion_mass_g=tpu_mass_est, egg_mass_g=50.0,
            nominal_stroke_mm=45.0, plateau_force_n=130.0, stiffness_n_per_mm=48.0,
            tpu_stiffness_n_per_mm=2.1, drop_heights_ft=(4.0, 6.0), n_random_orientations=10, egg_g_limit=88.0,
        )
        self.assertGreaterEqual(ana["max_single_drop_90pct_all_orient_ft"], 4.0)


if __name__ == "__main__":
    unittest.main()
