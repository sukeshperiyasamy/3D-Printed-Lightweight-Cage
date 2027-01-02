"""Solid FEA of the FDM cube STL (PARETO-150G-BCCZ) in PLA.

Uses the exact STL, the corrected grid mapping (see p1_topo_dual_sweep_corrected.py) and nominal PLA_STD values.
Data class: SOLID FEA, uncalibrated. Does not model layer cracking, creep, egg contact or print defects.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.p1_topo_dual_sweep_corrected import solve_corrected  # noqa: E402

PKG = ROOT / "PRINTING_QUOTATION_PACKAGE/05_BACKUP_BCCZ_PA11_AND_PLA"
PARTS = {"PARETO-150G-BCCZ": (PKG / "PARETO-150G-BCCZ.stl", PKG / "PARETO-150G-BCCZ_plug.stl")}
RUNS = [("PARETO-150G-BCCZ", 1.25), ("PARETO-150G-BCCZ", 1.0), ("PARETO-150G-BCCZ", 0.8)]
LOG = ROOT / "optimization/p1_fdm_cube_fea.jsonl"


def voxelise_quarter(mesh: trimesh.Trimesh, pitch: float) -> np.ndarray:
    """+1/-1 occupancy at voxel centres of x, y in 0..50, z in 0..100 (slice stencil; robust for dense lattices)."""
    import pyvista as pv
    import vtk

    surf = pv.PolyData(mesh.vertices, np.hstack([np.full((len(mesh.faces), 1), 3), mesh.faces]).ravel())
    n = [int(round(v / pitch)) for v in (50, 50, 100)]
    sp = [v / k for v, k in zip((50, 50, 100), n)]
    img = pv.ImageData(dimensions=n, spacing=sp, origin=[0.5 * v for v in sp])
    img.point_data["v"] = np.ones(img.n_points, np.uint8)
    img.set_active_scalars("v")
    st = vtk.vtkPolyDataToImageStencil()
    st.SetInputData(surf)
    st.SetTolerance(0)
    st.SetOutputOrigin(img.GetOrigin())
    st.SetOutputSpacing(img.GetSpacing())
    st.SetOutputWholeExtent(img.GetExtent())
    im = vtk.vtkImageStencil()
    im.SetInputData(img)
    im.SetStencilConnection(st.GetOutputPort())
    im.ReverseStencilOff()
    im.SetBackgroundValue(0)
    im.Update()
    occ = np.asarray(pv.wrap(im.GetOutput()).point_data["v"]).reshape(n, order="F") > 0
    vol = 4.0 * occ.sum() * float(np.prod(sp))
    if abs(vol - mesh.volume) > 0.08 * mesh.volume:
        raise RuntimeError(f"voxel volume {vol:.0f} vs STL {mesh.volume:.0f} mm3")
    return np.where(occ, 1.0, -1.0)


def main() -> None:
    pla = json.loads((ROOT / "materials/materials_db.json").read_text(encoding="utf-8"))["materials"]["PLA_STD"]
    cfg = json.loads((ROOT / "configs/baseline_octet.json").read_text(encoding="utf-8"))
    for name, pitch in RUNS:
        body, lid = (trimesh.load(p) for p in PARTS[name])
        mass = (body.volume + lid.volume) * pla["density_g_cm3"]["nominal"] * 0.97e-3
        q = voxelise_quarter(body, pitch)
        r = solve_corrected(cfg, precomputed_sdf=q, pitch_mm=pitch, work_dir=ROOT / "simulations/p1_redesign/runs_corrected" / f"PLA_{name}_{pitch}",
                            job_name=f"PLA_{name}_{pitch}".replace("-", "_").replace(".", "p"), E_mpa=pla["youngs_modulus_z_mpa"]["nominal"],
                            poisson=pla["poisson_ratio"], sigma_yield_comp_mpa=pla["yield_strength_compression_mpa"]["nominal"],
                            sigma_tensile_z_mpa=pla["tensile_strength_z_mpa"]["nominal"], estimated_mass_g=mass, run_nonlinear=True,
                            max_comp_disp_mm=4.0, imperfection_amp_mm=0.20, n_threads=12, nl_timeout_s=1800.0)
        nl = r["nonlinear"]
        rec = {"candidate_id": name, "material": "PLA_STD", "pitch_mm": pitch, "mass_g": round(mass, 1), "element": r["element_type"],
               "n_hex": r["n_hex_elements"], "fea_volume_ratio": round(r["meshed_full_volume_mm3"] / body.volume, 3), "stiffness_N_mm": r["lin_stiffness_N_per_mm"],
               "collapse_N": nl.get("peak_nonlinear_load_N"), "layer_crack_onset_N": r["lin_load_interlayer_tens_N"], "p99_yield_N": r["lin_load_p99_yield_N"],
               "cavity_inward_mm": nl.get("max_cavity_inward_disp_mm"), "error": nl.get("error"), "curve": nl.get("load_disp_curve")}
        with LOG.open("a", encoding="utf-8") as f:
            f.write(json.dumps(rec) + "\n")
        print(json.dumps(rec), flush=True)


if __name__ == "__main__":
    main()
