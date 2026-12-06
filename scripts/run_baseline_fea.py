"""Run Phase 1 baseline analytical, beam FEA, and CalculiX 3D C3D8I solid FEA on OCT-BASE-001."""

from __future__ import annotations

import json
import math
from pathlib import Path
import sys
import numpy as np
import pyvista as pv

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.octet_truss import LatticeGraph
from simulations.beam_fea import run_beam_compression_fea
from simulations.calculix_fea import run_calculix_beam_fea, run_calculix_quarter_hex_fea


def analytical_octet_estimate(
    rel_density: float,
    E_s_mpa: float,
    sigma_y_mpa: float,
    cube_area_mm2: float,
    cavity_diameter_mm: float,
    mass_g: float,
) -> dict[str, float]:
    """Deshpande-Fleck (2001) octet-truss effective stiffness and yield estimate, adjusted for central cavity."""
    cavity_area = math.pi * (0.5 * cavity_diameter_mm) ** 2
    area_factor = max(0.2, 1.0 - cavity_area / cube_area_mm2)
    E_eff_uncut = (1.0 / 9.0) * rel_density * E_s_mpa
    E_eff_cav = E_eff_uncut * area_factor
    K_eff = E_eff_cav * cube_area_mm2 / 100.0
    sigma_eff = (1.0 / 3.0) * rel_density * sigma_y_mpa * area_factor
    F_yield_est = sigma_eff * cube_area_mm2
    return {
        "area_retention_factor": round(area_factor, 4),
        "analytical_E_eff_mpa": round(E_eff_cav, 2),
        "analytical_stiffness_n_per_mm": round(K_eff, 2),
        "analytical_plastic_collapse_n": round(F_yield_est, 2),
        "analytical_plastic_collapse_kgf": round(F_yield_est / 9.80665, 2),
        "analytical_specific_load_n_per_g": round(F_yield_est / mass_g, 2),
    }


def render_stress_and_deformed_plots(vtu_path: Path, png_stress: Path, png_deformed: Path, max_vm_clip: float) -> None:
    """Render 3D von Mises stress contour and amplified deformed shape from CalculiX VTU."""
    if not vtu_path.exists():
        return
    grid = pv.read(str(vtu_path))
    surface = grid.extract_surface()

    png_stress.parent.mkdir(parents=True, exist_ok=True)
    pl = pv.Plotter(off_screen=True, window_size=(1400, 1000))
    pl.set_background("white")
    pl.add_mesh(
        surface,
        scalars="von_mises_mpa",
        cmap="turbo",
        clim=[0.0, max_vm_clip],
        scalar_bar_args={"title": "von Mises Stress (MPa @ 1 mm comp.)"},
    )
    pl.add_axes()
    pl.add_title("OCT-BASE-001 (1/4 Symmetry) von Mises Stress (C3D8I @ 1.0 mm)", font_size=12)
    pl.camera_position = [(-110.0, -110.0, 145.0), (25.0, 25.0, 50.0), (0.0, 0.0, 1.0)]
    pl.screenshot(str(png_stress))
    pl.close()

    # Amplified deformed shape (5x displacement scale) vs undeformed wireframe
    warped = surface.warp_by_vector("displacement_mm", factor=5.0)
    pl2 = pv.Plotter(off_screen=True, window_size=(1400, 1000))
    pl2.set_background("white")
    pl2.add_mesh(surface, style="wireframe", color="#B0BEC5", opacity=0.35, label="Undeformed")
    pl2.add_mesh(
        warped,
        scalars="displacement_mm",
        component=2,
        cmap="viridis",
        scalar_bar_args={"title": "Axial Displacement Uz (mm)"},
    )
    pl2.add_axes()
    pl2.add_title("OCT-BASE-001 Deformed Shape (5x Scale, 1/4 Symmetry)", font_size=12)
    pl2.camera_position = [(-110.0, -110.0, 145.0), (25.0, 25.0, 50.0), (0.0, 0.0, 1.0)]
    pl2.screenshot(str(png_deformed))
    pl2.close()


def main() -> int:
    cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    mat_db = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    mat = mat_db[cfg["material_id"]]
    geom_sum = json.loads((PROJECT_ROOT / "geometry" / f"{cfg['design_id']}_summary.json").read_text(encoding="utf-8"))

    npz = np.load(PROJECT_ROOT / "geometry" / f"{cfg['design_id']}_graph.npz", allow_pickle=False)
    graph = LatticeGraph(
        nodes=npz["nodes"],
        edges=npz["edges"],
        radii=npz["radii"],
        node_tags=npz["node_tags"].tolist(),
    )

    mass_g = float(geom_sum["estimated_total_mass_g"])
    rel_rho = float(geom_sum["relative_density"])
    E_xy = float(mat["youngs_modulus_xy_mpa"]["nominal"])
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sigma_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sigma_tz = float(mat["tensile_strength_z_mpa"]["nominal"])

    print("[1/5] Computing analytical Deshpande-Fleck octet-truss benchmark...")
    analytical = analytical_octet_estimate(
        rel_density=rel_rho,
        E_s_mpa=E_z,
        sigma_y_mpa=sigma_c,
        cube_area_mm2=10000.0,
        cavity_diameter_mm=float(cfg["egg_cavity"]["sphere_diameter_mm"]),
        mass_g=mass_g,
    )

    print("[2/5] Running Python 3D space-frame static & buckling FEA...")
    beam_ez_fric = run_beam_compression_fea(
        graph, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sigma_c, sigma_tensile_z_mpa=sigma_tz,
        platen_friction="frictionless", estimated_mass_g=mass_g,
    )
    beam_ez_bond = run_beam_compression_fea(
        graph, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sigma_c, sigma_tensile_z_mpa=sigma_tz,
        platen_friction="bonded", estimated_mass_g=mass_g,
    )
    beam_exy_fric = run_beam_compression_fea(
        graph, E_mpa=E_xy, poisson=nu, sigma_yield_comp_mpa=sigma_c, sigma_tensile_z_mpa=sigma_tz,
        platen_friction="frictionless", estimated_mass_g=mass_g,
    )

    print("[3/5] Running CalculiX B32 3D beam verification...")
    ccx_dir = PROJECT_ROOT / "simulations" / "compression"
    ccx_beam = run_calculix_beam_fea(
        graph, work_dir=ccx_dir, job_name="OCT_BASE_001_beam", E_mpa=E_z, poisson=nu
    )

    print("[4/5] Running 3D CalculiX quarter-symmetry solid FEA (mesh convergence: 1.00 mm C3D8I, 0.80 mm C3D8I, 0.625 mm C3D8)...")
    ccx_hex_coarse = run_calculix_quarter_hex_fea(
        graph=graph,
        cfg=cfg,
        work_dir=ccx_dir,
        mesh_out_path=PROJECT_ROOT / "meshes" / f"{cfg['design_id']}_quarter_hex_100.vtu",
        job_name="OCT_BASE_001_hex_100",
        E_mpa=E_z,
        poisson=nu,
        sigma_yield_comp_mpa=sigma_c,
        pitch_mm=1.00,
        estimated_mass_g=mass_g,
        element_type="C3D8I",
    )
    print(
        f"  Coarse 1.00mm C3D8I ({ccx_hex_coarse['n_hex_elements_quarter']} hexes): "
        f"F={ccx_hex_coarse['full_cube_reaction_force_n']} N, p99_VM={ccx_hex_coarse['p99_von_mises_mpa']} MPa "
        f"({ccx_hex_coarse['solve_time_s']} s)"
    )

    ccx_hex_med = run_calculix_quarter_hex_fea(
        graph=graph,
        cfg=cfg,
        work_dir=ccx_dir,
        mesh_out_path=PROJECT_ROOT / "meshes" / f"{cfg['design_id']}_quarter_hex_080.vtu",
        job_name="OCT_BASE_001_hex_080",
        E_mpa=E_z,
        poisson=nu,
        sigma_yield_comp_mpa=sigma_c,
        pitch_mm=0.80,
        estimated_mass_g=mass_g,
        element_type="C3D8I",
    )
    print(
        f"  Medium 0.80mm C3D8I ({ccx_hex_med['n_hex_elements_quarter']} hexes): "
        f"F={ccx_hex_med['full_cube_reaction_force_n']} N, p99_VM={ccx_hex_med['p99_von_mises_mpa']} MPa "
        f"({ccx_hex_med['solve_time_s']} s)"
    )

    ccx_hex_fine = run_calculix_quarter_hex_fea(
        graph=graph,
        cfg=cfg,
        work_dir=ccx_dir,
        mesh_out_path=PROJECT_ROOT / "meshes" / f"{cfg['design_id']}_quarter_hex_0625.vtu",
        job_name="OCT_BASE_001_hex_0625",
        E_mpa=E_z,
        poisson=nu,
        sigma_yield_comp_mpa=sigma_c,
        pitch_mm=0.625,
        estimated_mass_g=mass_g,
        element_type="C3D8",
    )
    print(
        f"  Fine 0.625mm C3D8 ({ccx_hex_fine['n_hex_elements_quarter']} hexes): "
        f"F={ccx_hex_fine['full_cube_reaction_force_n']} N, p99_VM={ccx_hex_fine['p99_von_mises_mpa']} MPa "
        f"({ccx_hex_fine['solve_time_s']} s)"
    )

    print("[5/5] Rendering stress & deformed plots and saving summary...")
    vtu_vis = ccx_hex_med.get("vtu_path") or ccx_hex_fine.get("vtu_path")
    vm_clip = float(ccx_hex_med.get("p99_von_mises_mpa") or 25.0)
    if vtu_vis:
        render_stress_and_deformed_plots(
            Path(vtu_vis),
            PROJECT_ROOT / "outputs" / "plots" / f"{cfg['design_id']}_stress_contour.png",
            PROJECT_ROOT / "outputs" / "plots" / f"{cfg['design_id']}_deformed.png",
            max_vm_clip=vm_clip,
        )

    out_summary = {
        "design_id": cfg["design_id"],
        "material_id": cfg["material_id"],
        "mass_g": mass_g,
        "analytical_benchmark": analytical,
        "beam_fea_Ez_frictionless": beam_ez_fric,
        "beam_fea_Ez_bonded": beam_ez_bond,
        "beam_fea_Exy_frictionless": beam_exy_fric,
        "calculix_B32_verification": ccx_beam,
        "calculix_C3D8I_coarse_100": ccx_hex_coarse,
        "calculix_C3D8I_med_080": ccx_hex_med,
        "calculix_C3D8_fine_0625": ccx_hex_fine,
    }
    summary_path = ccx_dir / f"{cfg['design_id']}_fea_summary.json"
    summary_path.write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
    print(json.dumps(out_summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
