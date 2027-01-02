"""Corrected re-run of the P1 TOPO_DUAL sweep (fixes a grid-extent bug in the original).

Bug: scripts/p1_topo_dual_sweep.py (and scripts/audit_cad_fea_reconciliation.py) pass a QUARTER grid
(x, y in 0..50 mm) as `precomputed_sdf`, but run_solid_linear_and_nonlinear_fea samples that array as if it
spanned the FULL 0..100 mm cube. The solver therefore read only x, y < 25 mm and stretched it to 50 mm, so the
solved shape was not the candidate geometry (voxel IoU ~0.35 for P1-TD-012).

Fix here: expand the quarter occupancy to a full-extent array whose samples fall exactly on the solver's voxel
centres, then check that the meshed volume equals the true voxel volume. Candidates, materials and solver
settings are unchanged. The original log is left untouched; results go to
optimization/p1_topo_dual_sweep_corrected.jsonl (resumable, failures kept).

Data class: SOLID FEA, uncalibrated PA12_MJF datasheet values. Not a measured load.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import scripts.p1_topo_dual_sweep as sweep  # noqa: E402

_solve = sweep.run_solid_linear_and_nonlinear_fea


def expand_quarter_to_full(q: np.ndarray) -> np.ndarray:
    """Full 0..100 mm array with spacing = pitch/2, so solver voxel centres hit odd indices exactly."""
    nx, ny, nz = q.shape
    full = np.concatenate([q, q[::-1]], axis=0)
    full = np.concatenate([full, full[:, ::-1]], axis=1)
    out = np.full((4 * nx + 1, 4 * ny + 1, 2 * nz + 1), -1.0)
    out[1::2, 1::2, 1::2] = full
    return out


def solve_corrected(cfg, *, precomputed_sdf: np.ndarray, pitch_mm: float, **kw):
    q = precomputed_sdf
    res = _solve(cfg, precomputed_sdf=expand_quarter_to_full(q), pitch_mm=pitch_mm, **kw)
    voxel_mm3 = (50.0 / q.shape[0]) * (50.0 / q.shape[1]) * (100.0 / q.shape[2])
    expected = 4.0 * int((q >= 0).sum()) * voxel_mm3
    # The mesher drops isolated surface voxels (largest 6-connected component only), typically < 0.9 %.
    if abs(res["meshed_full_volume_mm3"] - expected) > 1e-2 * expected:
        raise RuntimeError(f"meshed volume {res['meshed_full_volume_mm3']} != true voxel volume {expected:.1f}")
    return res


if __name__ == "__main__":
    sweep.run_solid_linear_and_nonlinear_fea = solve_corrected
    sweep.LOG = ROOT / "optimization" / "p1_topo_dual_sweep_corrected.jsonl"
    sweep.WORK = ROOT / "simulations" / "p1_redesign" / "runs_corrected"
    lead = ["P1-TD-012", "P1-TD-012A", "P1-TD-001", "P1-TD-012B"]
    sweep.CANDIDATES.sort(key=lambda c: lead.index(c[0]) if c[0] in lead else len(lead))
    raise SystemExit(sweep.main())
