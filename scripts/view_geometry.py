"""Local 3D STL/mesh viewer and multi-view PNG renderer using PyVista."""

from __future__ import annotations

import argparse
from pathlib import Path
import pyvista as pv


def _add_cavity_references(plotter: pv.Plotter) -> None:
    sphere = pv.Sphere(radius=25.25, center=(50.0, 50.0, 50.0))
    plotter.add_mesh(sphere, color="#E07A5F", opacity=0.35, label="50.5 mm Gauge Sphere")
    egg = pv.ParametricEllipsoid(22.0, 22.0, 28.5, center=(50.0, 50.0, 50.0))
    plotter.add_mesh(egg, color="#F2CC8F", opacity=0.45, label="44x57 mm Nominal Egg")


def main() -> int:
    parser = argparse.ArgumentParser(description="View STL/VTK geometry locally and export verification renders.")
    parser.add_argument("mesh_path", type=Path, help="Path to STL or VTK/VTU mesh file")
    parser.add_argument("--screenshot", type=Path, default=None, help="Output PNG screenshot path")
    parser.add_argument("--section-screenshot", type=Path, default=None, help="Output clipped cross-section PNG")
    parser.add_argument("--show-egg", action="store_true", help="Overlay 50.5 mm sphere and nominal egg")
    parser.add_argument("--no-gui", action="store_true", help="Off-screen render only")
    args = parser.parse_args()

    mesh = pv.read(str(args.mesh_path))

    if args.screenshot is not None:
        args.screenshot.parent.mkdir(parents=True, exist_ok=True)
        pl = pv.Plotter(off_screen=True, window_size=(1400, 1000))
        pl.set_background("white")
        pl.add_mesh(mesh, color="#4A7C9B", smooth_shading=True, show_edges=False)
        if args.show_egg:
            _add_cavity_references(pl)
        pl.add_axes()
        pl.add_title(f"ICAMC 2027 Baseline: {args.mesh_path.name}", font_size=12)
        pl.camera_position = "iso"
        pl.screenshot(str(args.screenshot))
        pl.close()
        print(f"Saved render: {args.screenshot}")

    if args.section_screenshot is not None:
        args.section_screenshot.parent.mkdir(parents=True, exist_ok=True)
        clipped = mesh.clip(normal="y", origin=(50.0, 50.0, 50.0), invert=False)
        pl = pv.Plotter(off_screen=True, window_size=(1400, 1000))
        pl.set_background("white")
        pl.add_mesh(clipped, color="#4A7C9B", smooth_shading=True, show_edges=False)
        if args.show_egg:
            _add_cavity_references(pl)
        pl.add_axes()
        pl.add_title(f"Y=50 mm Cross-Section (Egg Cavity Check): {args.mesh_path.name}", font_size=12)
        pl.camera_position = [(50.0, -210.0, 85.0), (50.0, 50.0, 50.0), (0.0, 0.0, 1.0)]
        pl.screenshot(str(args.section_screenshot))
        pl.close()
        print(f"Saved section render: {args.section_screenshot}")

    if not args.no_gui:
        pl = pv.Plotter(window_size=(1200, 900))
        pl.set_background("#F5F7FA")
        pl.add_mesh(mesh, color="#3A6B88", smooth_shading=True)
        if args.show_egg:
            _add_cavity_references(pl)
        pl.add_axes()
        pl.add_text(f"ICAMC 2027 3D Viewer: {args.mesh_path.name}", position="upper_left", font_size=11)
        pl.show()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
