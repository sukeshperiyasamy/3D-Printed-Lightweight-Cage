"""Smoke tests for Phase 1 CAD, meshing, FEA, and visualization dependencies."""

import importlib
import shutil
import subprocess
import sys


REQUIRED_MODULES = [
    "numpy",
    "scipy",
    "matplotlib",
    "pandas",
    "trimesh",
    "manifold3d",
    "gmsh",
    "meshio",
    "pyvista",
]


def main() -> int:
    print(f"Python: {sys.version.split()[0]} ({sys.executable})")
    failed = []

    for mod in REQUIRED_MODULES:
        try:
            m = importlib.import_module(mod)
            ver = getattr(m, "__version__", "ok")
            print(f"  [OK] {mod}: {ver}")
        except Exception as exc:
            print(f"  [FAIL] {mod}: {exc}")
            failed.append(mod)

    # Verify CalculiX ccx binary
    ccx_path = shutil.which("ccx")
    if ccx_path is None:
        # Check inside conda env Library/bin on Windows
        import pathlib

        candidate = pathlib.Path(sys.executable).parent / "Library" / "bin" / "ccx.exe"
        if candidate.exists():
            ccx_path = str(candidate)

    if ccx_path:
        try:
            proc = subprocess.run(
                [ccx_path, "-v"],
                capture_output=True,
                text=True,
                timeout=15,
            )
            out = (proc.stdout or proc.stderr).strip().splitlines()[0] if (proc.stdout or proc.stderr) else "ok"
            print(f"  [OK] ccx ({ccx_path}): {out}")
        except Exception as exc:
            print(f"  [FAIL] ccx execution error: {exc}")
            failed.append("ccx")
    else:
        print("  [FAIL] ccx binary not found")
        failed.append("ccx")

    # Quick manifold3d + gmsh functional sanity check
    if "manifold3d" not in failed and "trimesh" not in failed:
        import manifold3d
        import trimesh

        cube = manifold3d.Manifold.cube([10.0, 10.0, 10.0], center=True)
        hole = manifold3d.Manifold.cylinder(12.0, 2.5, 2.5, 24, center=True)
        part = cube - hole
        mesh_data = part.to_mesh()
        tm = trimesh.Trimesh(vertices=mesh_data.vert_properties[:, :3], faces=mesh_data.tri_verts)
        assert tm.is_watertight, "Expected watertight boolean mesh"
        print(f"  [OK] manifold3d+trimesh CSG check: volume={tm.volume:.2f} mm^3, watertight={tm.is_watertight}")

    if "gmsh" not in failed:
        import gmsh

        gmsh.initialize()
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("smoke")
        gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
        gmsh.model.occ.synchronize()
        gmsh.model.mesh.generate(3)
        _, node_coords, _ = gmsh.model.mesh.getNodes()
        n_nodes = len(node_coords) // 3
        gmsh.finalize()
        assert n_nodes > 0
        print(f"  [OK] gmsh 3D tetrahedral mesh check: {n_nodes} nodes")

    if failed:
        print(f"SMOKE TEST FAILED: {failed}")
        return 1
    print("ALL PHASE 1 SMOKE TESTS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
