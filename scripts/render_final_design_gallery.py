"""Generate high-resolution studio 3D CAD & engineering summary renders of all finalized ICAMC 2027 designs."""

from __future__ import annotations

import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np
import pyvista as pv


ROOT = Path(__file__).resolve().parent.parent
PKG_DIR = ROOT / "outputs" / "manufacturing_packages"
OUT_DIR = ROOT / "outputs" / "plots" / "final_designs"


def _center_of(mesh: pv.DataSet) -> np.ndarray:
    b = np.array(mesh.bounds, dtype=np.float64).reshape(3, 2)
    return b.mean(axis=1)


def _render_single_panel(
    meshes: list[tuple[pv.DataSet, dict]],
    title: str,
    subtitle: str,
    camera_mode: str = "iso",
    center: np.ndarray | None = None,
    cam_dist_mult: float = 2.55,
    window_size: tuple[int, int] = (1400, 1100),
) -> np.ndarray:
    """Render meshes cleanly offscreen to an RGB numpy array."""
    pl = pv.Plotter(off_screen=True, window_size=window_size)
    pl.set_background("#F7F9FB")
    pl.enable_anti_aliasing("msaa")

    for m, kw in meshes:
        pl.add_mesh(m, **kw)

    if center is None:
        all_b = np.array(meshes[0][0].bounds, dtype=np.float64).reshape(3, 2)
        center = all_b.mean(axis=1)
        span = float(np.linalg.norm(all_b[:, 1] - all_b[:, 0]))
    else:
        b = np.array(meshes[0][0].bounds, dtype=np.float64).reshape(3, 2)
        span = float(np.linalg.norm(b[:, 1] - b[:, 0]))

    if camera_mode == "iso":
        v = np.array([1.0, -1.05, 0.72])
        v /= np.linalg.norm(v)
        pos = center + v * (span * cam_dist_mult * 0.58)
        pl.camera_position = [pos.tolist(), center.tolist(), [0.0, 0.0, 1.0]]
    elif camera_mode == "cutaway_front":
        v = np.array([0.22, -1.0, 0.25])
        v /= np.linalg.norm(v)
        pos = center + v * (span * cam_dist_mult * 0.55)
        pl.camera_position = [pos.tolist(), center.tolist(), [0.0, 0.0, 1.0]]
    elif camera_mode == "top_iso":
        v = np.array([0.85, -0.90, 0.95])
        v /= np.linalg.norm(v)
        pos = center + v * (span * cam_dist_mult * 0.58)
        pl.camera_position = [pos.tolist(), center.tolist(), [0.0, 0.0, 1.0]]

    pl.add_axes(line_width=2)
    img = pl.screenshot(return_img=True)
    pl.close()

    # Compose crisp banner/header on top via matplotlib so text never overlaps 3D model
    h, w, _ = img.shape
    fig = plt.figure(figsize=(w / 180.0, (h + 150) / 180.0), dpi=180, facecolor="#FFFFFF")
    ax = fig.add_axes([0.0, 0.0, 1.0, h / (h + 150.0)])
    ax.imshow(img)
    ax.axis("off")
    fig.text(0.5, 1.0 - 52 / (h + 150.0), title, ha="center", va="center", fontsize=13.0, fontweight="bold", color="#14213D")
    fig.text(0.5, 1.0 - 108 / (h + 150.0), subtitle, ha="center", va="center", fontsize=8.8, color="#3A506B")
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
    plt.close(fig)
    return buf


def _make_grid_board(panels: list[np.ndarray], out_path: Path, ncols: int, suptitle: str, footnote: str) -> None:
    """Assemble rendered RGB panels into a clean high-res comparison plate."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    nrows = (len(panels) + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(7.6 * ncols, 6.4 * nrows + 1.0), dpi=180, facecolor="#FFFFFF")
    if nrows == 1 and ncols == 1:
        axes_arr = np.array([[axes]])
    elif nrows == 1:
        axes_arr = np.array([axes])
    elif ncols == 1:
        axes_arr = np.array([[a] for a in axes])
    else:
        axes_arr = np.asarray(axes)

    for idx, ax in enumerate(axes_arr.ravel()):
        if idx < len(panels):
            ax.imshow(panels[idx])
            for sp in ax.spines.values():
                sp.set_edgecolor("#D9E2EC")
                sp.set_linewidth(1.1)
            ax.set_xticks([])
            ax.set_yticks([])
        else:
            ax.axis("off")

    fig.suptitle(suptitle, fontsize=16, fontweight="bold", color="#0B132B", y=0.985)
    fig.text(0.5, 0.012, footnote, ha="center", va="bottom", fontsize=9.2, color="#486581")
    plt.tight_layout(rect=[0.01, 0.03, 0.99, 0.955])
    fig.savefig(str(out_path), dpi=180, bbox_inches="tight", facecolor="#FFFFFF")
    plt.close(fig)
    print(f"Saved gallery image: {out_path}")


def _build_p1_pair_meshes(pkg_name: str, cage_color: str) -> tuple[list, list, np.ndarray]:
    body = pv.read(str(PKG_DIR / pkg_name / f"{pkg_name}.stl"))
    plug = pv.read(str(PKG_DIR / pkg_name / f"{pkg_name}_plug.stl"))
    ctr = np.array([50.0, 50.0, 50.0])
    egg = pv.ParametricEllipsoid(22.0, 22.0, 28.5, center=ctr)

    iso_meshes = [
        (body, {"color": cage_color, "smooth_shading": True, "specular": 0.22}),
        (plug, {"color": "#E09F3E", "smooth_shading": True, "specular": 0.30}),
        (egg, {"color": "#F3D5A5", "opacity": 0.78, "smooth_shading": True}),
    ]
    body_clip = body.clip(normal="y", origin=ctr, invert=False)
    plug_clip = plug.clip(normal="y", origin=ctr, invert=False)
    cut_meshes = [
        (body_clip, {"color": cage_color, "smooth_shading": True, "specular": 0.22}),
        (plug_clip, {"color": "#E09F3E", "smooth_shading": True, "specular": 0.30}),
        (egg, {"color": "#F3D5A5", "opacity": 0.96, "smooth_shading": True}),
    ]
    return iso_meshes, cut_meshes, ctr


def _build_p2_assembly_meshes(pkg_name: str, cushion_file: str, cage_color: str) -> tuple[list, list, np.ndarray]:
    cage = pv.read(str(PKG_DIR / pkg_name / f"{pkg_name}_cage.stl"))
    ctr = _center_of(cage)
    cush = pv.read(str(PKG_DIR / "TPU_CUSHIONS" / cushion_file)).copy()
    c_ctr = _center_of(cush)
    cush.translate(ctr - c_ctr, inplace=True)
    egg = pv.ParametricEllipsoid(22.0, 22.0, 28.5, center=ctr)

    iso_meshes = [
        (cage, {"color": cage_color, "smooth_shading": True, "specular": 0.22}),
        (cush, {"color": "#E07A5F", "smooth_shading": True, "specular": 0.18}),
        (egg, {"color": "#F3D5A5", "opacity": 0.92, "smooth_shading": True}),
    ]
    cage_clip = cage.clip(normal="y", origin=ctr, invert=False)
    cush_clip = cush.clip(normal="y", origin=ctr, invert=False)
    cut_meshes = [
        (cage_clip, {"color": cage_color, "smooth_shading": True, "specular": 0.22}),
        (cush_clip, {"color": "#E07A5F", "smooth_shading": True, "specular": 0.22}),
        (egg, {"color": "#F3D5A5", "opacity": 0.98, "smooth_shading": True}),
    ]
    return iso_meshes, cut_meshes, ctr


def _save_raw_png(arr: np.ndarray, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    mpimg.imsave(str(out_path), arr)
    print(f"Saved individual hero image: {out_path}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Render final ICAMC 2027 CAD design gallery.")
    parser.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Primary Paired #1 Competition Track (TOPO_DUAL PA12_MJF: P1 Cube + P2 Serpentine)
    p1_iso, p1_cut, p1_ctr = _build_p1_pair_meshes("P1_TOPO_DUAL_PA12", "#335C67")
    p2s_iso, p2s_cut, p2s_ctr = _build_p2_assembly_meshes("P2_TOPO_DUAL_SERP_FINAL", "tpu_cushion_serpentine_tuned.stl", "#2B4C59")

    pan_p1_iso = _render_single_panel(
        p1_iso,
        "P1_TOPO_DUAL_PA12 — Prototype 1 Compression Cube",
        "100x100x100 mm | PA12 MJF | 71.36 g CAD | K = 6,035.8 N/mm | P99_lin = 10,395.9 N",
        camera_mode="top_iso",
        center=p1_ctr,
    )
    pan_p1_cut = _render_single_panel(
        p1_cut,
        "P1_TOPO_DUAL_PA12 — Cross-Section & Plug Seating",
        "Removable Top Crown Plug (Amber) | 58 mm Cavity (0.905 mm Defl @ 1 mm) | Egg Safe",
        camera_mode="cutaway_front",
        center=p1_ctr,
    )
    pan_p2s_iso = _render_single_panel(
        p2s_iso,
        "P2_TOPO_DUAL_SERP_FINAL — #1 Nominal 50 g Winner",
        "292.8 mm OD | PA12 45.65 g + Tuned Serp 8.19 g + Hw 1.0 g = 104.84 g Total | 20 ft (0.1908 ft/g)",
        camera_mode="iso",
        center=p2s_ctr,
    )
    pan_p2s_cut = _render_single_panel(
        p2s_cut,
        "P2_TOPO_DUAL_SERP_FINAL — Bay Cutaway & Serpentine Cradle",
        "Dual-Stage Absorption: Outer Rib Buckling (~58 mm) + Inner TPU Serpentine Stroke (~27 mm)",
        camera_mode="cutaway_front",
        center=p2s_ctr,
        cam_dist_mult=2.35,
    )
    _save_raw_png(pan_p1_iso, OUT_DIR / "hero_P1_TOPO_DUAL_PA12.png")
    _save_raw_png(pan_p2s_cut, OUT_DIR / "hero_P2_TOPO_DUAL_SERP_FINAL_cutaway.png")
    _make_grid_board(
        [pan_p1_iso, pan_p1_cut, pan_p2s_iso, pan_p2s_cut],
        OUT_DIR / "01_primary_paired_topo_dual_pair.png",
        ncols=2,
        suptitle="ICAMC 2027 Rank #1 Paired Architecture — TOPO_DUAL (PA12 MJF) P1 + P2 Nominal 50 g Winner",
        footnote="Watertight CAD STL assemblies (orange = TPU/PEBA tuned cushion, gold = P1 removable plug, cream = 44x57 mm raw egg). Computational predictions pending physical validation.",
    )

    # 2. All-Weight #1 Variant (TOPO_DUAL + Tuned Tensegrity) + Tuned TPU Cushions
    p2t_iso, p2t_cut, p2t_ctr = _build_p2_assembly_meshes("P2_TOPO_DUAL_TENS_FINAL", "tpu_cushion_tensegrity_tuned.stl", "#2B4C59")
    pan_p2t_iso = _render_single_panel(
        p2t_iso,
        "P2_TOPO_DUAL_TENS_FINAL — #1 All-Weight (40-60 g) Winner",
        "297.1 mm OD | PA12 50.96 g + Tens 4.84 g + Hw 1 g = 106.80 g | 20 ft (0.1900 mean)",
        camera_mode="iso",
        center=p2t_ctr,
    )
    pan_p2t_cut = _render_single_panel(
        p2t_cut,
        "P2_TOPO_DUAL_TENS_FINAL — Cutaway w/ Tuned Tensegrity Cradle",
        "CAD-Reconciled 50 g Score: 0.1873 ft/g (20.0 ft) | Holds 20.0 ft Even on 60 g Heavy Eggs",
        camera_mode="cutaway_front",
        center=p2t_ctr,
        cam_dist_mult=2.35,
    )
    c_serp = pv.read(str(PKG_DIR / "TPU_CUSHIONS" / "tpu_cushion_serpentine_tuned.stl"))
    c_tens = pv.read(str(PKG_DIR / "TPU_CUSHIONS" / "tpu_cushion_tensegrity_tuned.stl"))
    egg_c = pv.ParametricEllipsoid(22.0, 22.0, 28.5, center=_center_of(c_serp))
    pan_c_serp = _render_single_panel(
        [(c_serp, {"color": "#E07A5F", "smooth_shading": True}), (egg_c, {"color": "#F3D5A5", "opacity": 0.90, "smooth_shading": True})],
        "TPU_CUSHION_SERPENTINE_TUNED (arm_scale = 1.092)",
        "76.4 mm OD | 8.98 g TPU 95A / 7.65 g PEBA SLS | Paired w/ OPT4_01 (20 ft)",
        camera_mode="top_iso",
        center=_center_of(c_serp),
        cam_dist_mult=2.4,
    )
    egg_ct = pv.ParametricEllipsoid(22.0, 22.0, 28.5, center=_center_of(c_tens))
    pan_c_tens = _render_single_panel(
        [(c_tens, {"color": "#E07A5F", "smooth_shading": True}), (egg_ct, {"color": "#F3D5A5", "opacity": 0.90, "smooth_shading": True})],
        "TPU_CUSHION_TENSEGRITY_TUNED (arm_scale = 1.083)",
        "53.3 mm OD | 5.31 g TPU 95A / 4.52 g PEBA SLS | Paired w/ OPT4_02 (20 ft on 40-60 g)",
        camera_mode="top_iso",
        center=_center_of(c_tens),
        cam_dist_mult=2.7,
    )
    _save_raw_png(pan_p2t_cut, OUT_DIR / "hero_P2_TOPO_DUAL_TENS_FINAL_cutaway.png")
    _make_grid_board(
        [pan_p2t_iso, pan_p2t_cut, pan_c_serp, pan_c_tens],
        OUT_DIR / "02_p2_tensegrity_winner_and_tuned_cushions.png",
        ncols=2,
        suptitle="All-Weight Champion (OPT4_02 TOPO_DUAL + Tuned Tensegrity) & Elastomer Cushion Inserts",
        footnote="Tuned TPU 95A / PEBA SLS internal cradles isolate the raw chicken egg inside the central spherical bay without adding brittle adhesives.",
    )

    # 3. Alternative Paired Tracks (AEGIS_V2 PA12_MJF & BCCZ PA11_SLS / PLA_STD)
    a1_iso, _, a1_ctr = _build_p1_pair_meshes("P1_PAIR_AEGIS_V2", "#457B9D")
    a2_iso, a2_cut, a2_ctr = _build_p2_assembly_meshes("P2_AEGIS_V2_ALT", "tpu_cushion_tensegrity_tuned.stl", "#457B9D")
    b1_iso, _, b1_ctr = _build_p1_pair_meshes("PARETO-150G-BCCZ", "#52796F")
    b2_iso, b2_cut, b2_ctr = _build_p2_assembly_meshes("P2_BCCZ_SERP_FINAL", "tpu_cushion_serpentine_tuned.stl", "#3D6A66")

    pan_a1 = _render_single_panel(
        a1_iso,
        "P1_PAIR_AEGIS_V2 — Geodesic Alternative Cube",
        "100x100x100 mm | PA12 MJF 92.70 g CAD | P99_lin = 13,023.2 N | beam_onset = 779.4 N",
        camera_mode="top_iso",
        center=a1_ctr,
    )
    pan_a2 = _render_single_panel(
        a2_cut,
        "P2_AEGIS_V2_ALT — Lowest Egg Acceleration (90.7 G)",
        "259.9 mm OD | PA12 35.24 g + Tens 4.60 g + 1 g = 90.84 g Total | 14 ft (0.1541 ft/g) | 99.3% 3x MC",
        camera_mode="cutaway_front",
        center=a2_ctr,
        cam_dist_mult=2.35,
    )
    pan_b1 = _render_single_panel(
        b1_iso,
        "PARETO-150G-BCCZ — High-Load FDM Reference Cube",
        "100x100x100 mm | PLA_STD 132.75 g CAD | NL Peak 25,391 N (14,219 N Audited 15 s Hold)",
        camera_mode="top_iso",
        center=b1_ctr,
    )
    pan_b2 = _render_single_panel(
        b2_cut,
        "P2_BCCZ_SERP_FINAL — Ductile PA11 SLS Reference",
        "271.4 mm OD | PA11 34.28 g CAD (-2.4% vs Sim) + Serp 8.06 g + 1 g = 93.34 g | 12 ft (0.1286 ft/g)",
        camera_mode="cutaway_front",
        center=b2_ctr,
        cam_dist_mult=2.35,
    )
    _make_grid_board(
        [pan_a1, pan_a2, pan_b1, pan_b2],
        OUT_DIR / "03_alternative_paired_aegis_v2_and_bccz.png",
        ncols=2,
        suptitle="Secondary & Benchmark Paired Tracks — AEGIS_V2 (Low-G) and BCCZ (High-Load FDM / PA11 SLS)",
        footnote="Note: Desktop PLA control (PARETO-150G-BCCZ) pairs with OCT-BASE-001 on P1 UTM testing; AEGIS_V2 provides lowest 90.7 G shock backup.",
    )

    # 4. Material Calibration Witness Batch (C1, C2, C5)
    c1 = pv.read(str(PKG_DIR / "CALIBRATION_COUPONS" / "C1_ASTM_D638_TypeIV_tensile.stl"))
    c2 = pv.read(str(PKG_DIR / "CALIBRATION_COUPONS" / "C2_ASTM_D695_compression_cyl.stl"))
    c5 = pv.read(str(PKG_DIR / "CALIBRATION_COUPONS" / "C5_BCCZ_2x2x2_40mm_block.stl"))
    pan_c1 = _render_single_panel(
        [(c1, {"color": "#2B4C59", "smooth_shading": True})],
        "Coupon C1 — ASTM D638 Type IV Tensile Bar",
        "115.0 x 19.0 x 3.2 mm | 3,995.7 mm^3 | Print 5x XY + 5x Z Build Orientation",
        camera_mode="top_iso",
        center=_center_of(c1),
        cam_dist_mult=3.1,
    )
    pan_c2 = _render_single_panel(
        [(c2, {"color": "#2B4C59", "smooth_shading": True})],
        "Coupon C2 — ASTM D695 Uniaxial Compression",
        "12.7 mm Dia x 25.4 mm Height | 3,216.3 mm^3 | Asymmetric Yield Calibration",
        camera_mode="top_iso",
        center=_center_of(c2),
        cam_dist_mult=3.3,
    )
    pan_c5 = _render_single_panel(
        [(c5, {"color": "#3D6A66", "smooth_shading": True})],
        "Coupon C5 — 2x2x2 BCCZ Sub-Lattice Block",
        "40 x 40 x 40 mm (d = 2.0 mm Struts) | 7,484.8 mm^3 | Calibrates Imperfection & Buckling",
        camera_mode="top_iso",
        center=_center_of(c5),
        cam_dist_mult=3.2,
    )
    _make_grid_board(
        [pan_c1, pan_c2, pan_c5],
        OUT_DIR / "04_material_calibration_witness_coupons.png",
        ncols=3,
        suptitle="Material & Process Calibration Witness Specimens (Print in Same PA12 MJF / PA11 SLS Batch)",
        footnote="Measure C1 XY/Z anisotropy, C2 compressive plateau, and C5 strut imperfection factor prior to locking final IIT Guwahati prints.",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
