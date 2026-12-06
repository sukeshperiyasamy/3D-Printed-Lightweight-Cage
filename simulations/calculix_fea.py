"""Gmsh 3D meshing and CalculiX (ccx) beam + 3D solid FEA pipeline."""

from __future__ import annotations

from pathlib import Path
from typing import Any
import math
import os
import re
import shutil
import subprocess
import sys
import time
import gmsh
import meshio
import numpy as np

from cad.octet_truss import LatticeGraph


def find_ccx_executable() -> str:
    """Locate CalculiX ccx binary on PATH or inside current conda env."""
    found = shutil.which("ccx")
    if found:
        return found
    cand = Path(sys.executable).parent / "Library" / "bin" / "ccx.exe"
    if cand.exists():
        return str(cand)
    raise FileNotFoundError("CalculiX 'ccx' executable not found.")


def _parse_ccx_dat_reaction(dat_path: Path, nset_name: str = "TOP") -> tuple[float, float]:
    """Parse total vertical reaction force (RF3) and max stress from CalculiX .dat file."""
    if not dat_path.exists():
        raise FileNotFoundError(f"CalculiX .dat output not found: {dat_path}")
    text = dat_path.read_text(encoding="utf-8", errors="replace")

    # Find total reaction force block for TOP or forces printout
    rf3_total = 0.0
    in_total = False
    in_rf = False
    rf_sum = 0.0
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("total force"):
            in_total = True
            continue
        if in_total:
            parts = s.split()
            if len(parts) >= 3:
                try:
                    rf3_total = float(parts[2])
                    in_total = False
                except ValueError:
                    pass
        if s.startswith("forces (fx,fy,fz)"):
            in_rf = True
            rf_sum = 0.0
            continue
        if in_rf:
            if not s:
                in_rf = False
                continue
            parts = s.split()
            if len(parts) == 4:
                try:
                    int(parts[0])
                    rf_sum += float(parts[3])
                except ValueError:
                    pass

    return (rf3_total if abs(rf3_total) > 0 else rf_sum), 0.0


def _parse_frd_nodal_disp_and_stress(frd_path: Path) -> dict[str, Any]:
    """Parse nodal displacements (DISP) and nodal stresses (STRESS) from CalculiX ASCII .frd."""
    if not frd_path.exists():
        return {}
    lines = frd_path.read_text(encoding="utf-8", errors="replace").splitlines()
    node_coords: dict[int, tuple[float, float, float]] = {}
    disp: dict[int, tuple[float, float, float]] = {}
    stress: dict[int, tuple[float, float, float, float, float, float]] = {}

    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i]
        if ln.startswith("    2C"):  # Node block
            i += 1
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    nid = int(rec[3:13])
                    x = float(rec[13:25])
                    y = float(rec[25:37])
                    z = float(rec[37:49])
                    node_coords[nid] = (x, y, z)
                i += 1
        elif ln.startswith(" -4  DISP"):
            i += 1
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    nid = int(rec[3:13])
                    dx = float(rec[13:25])
                    dy = float(rec[25:37])
                    dz = float(rec[37:49])
                    disp[nid] = (dx, dy, dz)
                i += 1
        elif ln.startswith(" -4  STRESS"):
            i += 1
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    nid = int(rec[3:13])
                    sxx = float(rec[13:25])
                    syy = float(rec[25:37])
                    szz = float(rec[37:49])
                    sxy = float(rec[49:61])
                    syz = float(rec[61:73])
                    szx = float(rec[73:85])
                    stress[nid] = (sxx, syy, szz, sxy, syz, szx)
                i += 1
        i += 1

    vm_vals = []
    p1_vals = []
    for nid, (sxx, syy, szz, sxy, syz, szx) in stress.items():
        vm = math.sqrt(
            0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
            + 3.0 * (sxy**2 + syz**2 + szx**2)
        )
        vm_vals.append(vm)
        # Approximate principal stresses via eigenvalues of 3x3 tensor
        mat = np.array([[sxx, sxy, szx], [sxy, syy, syz], [szx, syz, szz]], dtype=np.float64)
        eigs = np.linalg.eigvalsh(mat)
        p1_vals.append(float(eigs[-1]))

    disp_mags = [math.sqrt(dx * dx + dy * dy + dz * dz) for dx, dy, dz in disp.values()]
    return {
        "n_frd_nodes": len(node_coords),
        "max_disp_mag_mm": round(max(disp_mags), 5) if disp_mags else None,
        "max_von_mises_mpa": round(max(vm_vals), 3) if vm_vals else None,
        "p99_von_mises_mpa": round(float(np.percentile(vm_vals, 99)), 3) if vm_vals else None,
        "max_principal_tensile_mpa": round(max(p1_vals), 3) if p1_vals else None,
        "node_coords": node_coords,
        "disp": disp,
        "stress": stress,
    }


def _parse_ccx_buckle_factors(dat_path: Path) -> list[float]:
    if not dat_path.exists():
        return []
    text = dat_path.read_text(encoding="utf-8", errors="replace")
    factors: list[float] = []
    in_blk = False
    for line in text.splitlines():
        if "B U C K L I N G   F A C T O R" in line.upper():
            in_blk = True
            continue
        if in_blk:
            s = line.strip()
            if not s or s.startswith("MODE"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                try:
                    int(parts[0])
                    factors.append(round(float(parts[1]), 4))
                except ValueError:
                    if factors:
                        break
    return factors


def run_calculix_beam_fea(
    graph: LatticeGraph,
    work_dir: Path,
    job_name: str,
    E_mpa: float,
    poisson: float,
    cube_size_mm: tuple[float, float, float] = (100.0, 100.0, 100.0),
    applied_disp_mm: float = -1.0,
    n_threads: int = 8,
) -> dict[str, Any]:
    """Build and execute CalculiX B31 3D beam static compression verification model."""
    work_dir.mkdir(parents=True, exist_ok=True)
    inp_path = work_dir / f"{job_name}.inp"
    ccx_exe = find_ccx_executable()
    Lx, Ly, Lz = cube_size_mm

    bot_nodes = [i + 1 for i, p in enumerate(graph.nodes) if p[2] <= 1e-4]
    top_nodes = [i + 1 for i, p in enumerate(graph.nodes) if abs(p[2] - Lz) <= 1e-4]

    # Split beams into non-vertical (normal=(0,0,1)) and near-vertical (normal=(1,0,0))
    el_nonvert = []
    el_vert = []
    for e_idx, (u, v) in enumerate(graph.edges):
        vec = graph.nodes[v] - graph.nodes[u]
        vec /= np.linalg.norm(vec)
        if abs(vec[2]) > 0.92:
            el_vert.append(e_idx + 1)
        else:
            el_nonvert.append(e_idx + 1)

    d_nom = 2.0 * float(np.mean(graph.radii))

    # CalculiX requires quadratic B32 beam elements (3 nodes: u, mid, v) for SECTION=CIRC
    # Note: CalculiX *BEAM SECTION, SECTION=CIRC expects full outer dimensions (diameter, diameter), NOT radius.
    all_coords = list(graph.nodes)
    mid_nodes_map: dict[int, int] = {}
    for eid in range(1, len(graph.edges) + 1):
        u, v = graph.edges[eid - 1]
        mid_pt = 0.5 * (graph.nodes[u] + graph.nodes[v])
        mid_nid = len(all_coords) + 1
        all_coords.append(mid_pt)
        mid_nodes_map[eid] = mid_nid

    lines: list[str] = ["*HEADING", f"ICAMC 2027 CalculiX B32 Beam Verification: {job_name}"]
    lines.append("*NODE")
    for idx, pt in enumerate(all_coords, start=1):
        lines.append(f"{idx}, {pt[0]:.6f}, {pt[1]:.6f}, {pt[2]:.6f}")

    if el_nonvert:
        lines.append("*ELEMENT, TYPE=B32, ELSET=E_DIAG")
        for eid in el_nonvert:
            u, v = graph.edges[eid - 1]
            lines.append(f"{eid}, {u + 1}, {mid_nodes_map[eid]}, {v + 1}")
    if el_vert:
        lines.append("*ELEMENT, TYPE=B32, ELSET=E_VERT")
        for eid in el_vert:
            u, v = graph.edges[eid - 1]
            lines.append(f"{eid}, {u + 1}, {mid_nodes_map[eid]}, {v + 1}")

    lines.append("*NSET, NSET=BOT")
    for k in range(0, len(bot_nodes), 12):
        lines.append(", ".join(str(n) for n in bot_nodes[k : k + 12]))
    lines.append("*NSET, NSET=TOP")
    for k in range(0, len(top_nodes), 12):
        lines.append(", ".join(str(n) for n in top_nodes[k : k + 12]))

    b0 = bot_nodes[0]
    b1 = max(bot_nodes, key=lambda nid: abs(graph.nodes[nid - 1, 0] - graph.nodes[b0 - 1, 0]))

    lines.append("*MATERIAL, NAME=POLYMER")
    lines.append("*ELASTIC")
    lines.append(f"{E_mpa:.3f}, {poisson:.4f}")

    if el_nonvert:
        lines.append("*BEAM SECTION, ELSET=E_DIAG, MATERIAL=POLYMER, SECTION=CIRC")
        lines.append(f"{d_nom:.5f}, {d_nom:.5f}")
        lines.append("0.0, 0.0, 1.0")
    if el_vert:
        lines.append("*BEAM SECTION, ELSET=E_VERT, MATERIAL=POLYMER, SECTION=CIRC")
        lines.append(f"{d_nom:.5f}, {d_nom:.5f}")
        lines.append("1.0, 0.0, 0.0")

    lines.extend(
        [
            "*STEP",
            "*STATIC",
            "*BOUNDARY",
            "BOT, 3, 3, 0.0",
            f"{b0}, 1, 2, 0.0",
            f"{b1}, 2, 2, 0.0",
            f"TOP, 3, 3, {applied_disp_mm:.6f}",
            "*NODE PRINT, NSET=TOP, TOTALS=ONLY",
            "RF",
            "*NODE FILE",
            "U, RF",
            "*EL FILE",
            "S",
            "*END STEP",
        ]
    )
    inp_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(n_threads)
    py_dir = Path(sys.executable).parent
    extra_paths = [
        str(py_dir),
        str(py_dir / "Library" / "mingw-w64" / "bin"),
        str(py_dir / "Library" / "usr" / "bin"),
        str(py_dir / "Library" / "bin"),
        str(py_dir / "Scripts"),
    ]
    env["PATH"] = os.pathsep.join(extra_paths) + os.pathsep + env.get("PATH", "")
    t0 = time.perf_counter()
    proc = subprocess.run(
        [ccx_exe, "-i", job_name],
        cwd=str(work_dir),
        env=env,
        capture_output=True,
        text=True,
        timeout=180,
    )
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"CalculiX B31 failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}")

    rf3, _ = _parse_ccx_dat_reaction(work_dir / f"{job_name}.dat")
    frd_info = _parse_frd_nodal_disp_and_stress(work_dir / f"{job_name}.frd")
    reaction_n = abs(rf3)

    return {
        "solver": "calculix_ccx_B32_beam",
        "solve_time_s": round(elapsed, 2),
        "n_nodes": len(graph.nodes),
        "n_elements": len(graph.edges),
        "applied_disp_mm": applied_disp_mm,
        "ref_reaction_force_n": round(reaction_n, 3),
        "effective_stiffness_n_per_mm": round(reaction_n / abs(applied_disp_mm), 2),
        "max_disp_mag_mm": frd_info.get("max_disp_mag_mm"),
        "max_von_mises_mpa": frd_info.get("max_von_mises_mpa"),
        "inp_path": str(inp_path),
    }


def generate_3d_tetrahedral_mesh_from_stl(
    stl_path: Path,
    msh_path: Path,
    mesh_size_min: float = 1.2,
    mesh_size_max: float = 3.5,
) -> dict[str, Any]:
    """Create a 3D tetrahedral volume mesh from a watertight STL using Gmsh."""
    msh_path.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("solid_lattice")
    try:
        gmsh.merge(str(stl_path))
        # Preserve original watertight STL facets without risky CAD reparametrization
        gmsh.model.mesh.createTopology()
        surfaces = gmsh.model.getEntities(2)
        if not surfaces:
            raise RuntimeError("No 2D surfaces found after merging STL into Gmsh.")
        surf_tags = [s[1] for s in surfaces]
        sl = gmsh.model.geo.addSurfaceLoop(surf_tags)
        gmsh.model.geo.addVolume([sl])
        gmsh.model.geo.synchronize()

        gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size_min)
        gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size_max)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)  # Delaunay
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.model.mesh.generate(3)

        node_tags, node_coords, _ = gmsh.model.mesh.getNodes()
        elem_types, elem_tags, elem_nodes = gmsh.model.mesh.getElements(dim=3)
        n_tets = sum(len(et) for et in elem_tags)

        gmsh.write(str(msh_path))
    finally:
        gmsh.finalize()

    return {
        "msh_path": str(msh_path),
        "n_nodes": int(len(node_tags)),
        "n_tet_elements": int(n_tets),
        "mesh_time_s": round(time.perf_counter() - t0, 2),
    }


def run_calculix_solid_fea(
    msh_path: Path,
    work_dir: Path,
    job_name: str,
    E_mpa: float,
    poisson: float,
    sigma_yield_comp_mpa: float,
    cube_size_mm: tuple[float, float, float] = (100.0, 100.0, 100.0),
    applied_disp_mm: float = -1.0,
    estimated_mass_g: float | None = None,
    n_threads: int = 12,
) -> dict[str, Any]:
    """Convert Gmsh 3D tetrahedral mesh to CalculiX C3D4 .inp, solve static compression, parse results."""
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()
    Lx, Ly, Lz = cube_size_mm

    mesh = meshio.read(str(msh_path))
    points = np.asarray(mesh.points, dtype=np.float64)
    tet_cells = None
    for cell_block in mesh.cells:
        if cell_block.type == "tetra":
            tet_cells = np.asarray(cell_block.data, dtype=np.int64)
            break
    if tet_cells is None or len(tet_cells) == 0:
        raise RuntimeError(f"No 3D tetrahedral cells found in {msh_path}")

    # Only keep nodes actually referenced by tetrahedral cells
    used = np.unique(tet_cells.ravel())
    remap = np.full(len(points), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    pts_used = points[used]
    tets_used = remap[tet_cells] + 1  # 1-indexed for CalculiX

    z_vals = pts_used[:, 2]
    bot_nodes = (np.where(z_vals <= 0.15)[0] + 1).tolist()
    top_nodes = (np.where(z_vals >= Lz - 0.15)[0] + 1).tolist()
    if not bot_nodes or not top_nodes:
        raise RuntimeError("Could not find bottom/top platen nodes in 3D tetrahedral mesh.")

    b0 = bot_nodes[0]
    b1 = max(bot_nodes, key=lambda nid: abs(pts_used[nid - 1, 0] - pts_used[b0 - 1, 0]))

    inp_path = work_dir / f"{job_name}.inp"
    with inp_path.open("w", encoding="utf-8") as f:
        f.write(f"*HEADING\nICAMC 2027 CalculiX 3D Solid C3D4 FEA: {job_name}\n")
        f.write("*NODE\n")
        for idx, pt in enumerate(pts_used, start=1):
            f.write(f"{idx}, {pt[0]:.5f}, {pt[1]:.5f}, {pt[2]:.5f}\n")
        f.write("*ELEMENT, TYPE=C3D4, ELSET=EALL\n")
        for eid, tet in enumerate(tets_used, start=1):
            f.write(f"{eid}, {tet[0]}, {tet[1]}, {tet[2]}, {tet[3]}\n")
        f.write("*NSET, NSET=BOT\n")
        for k in range(0, len(bot_nodes), 12):
            f.write(", ".join(str(n) for n in bot_nodes[k : k + 12]) + "\n")
        f.write("*NSET, NSET=TOP\n")
        for k in range(0, len(top_nodes), 12):
            f.write(", ".join(str(n) for n in top_nodes[k : k + 12]) + "\n")
        f.write("*MATERIAL, NAME=POLYMER\n*ELASTIC\n")
        f.write(f"{E_mpa:.3f}, {poisson:.4f}\n")
        f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=POLYMER\n")
        static_card = "*STATIC, SOLVER=ITERATIVE SCALING\n" if use_iterative_solver else "*STATIC\n"
        f.write(f"*STEP\n{static_card}*BOUNDARY\n")
        f.write("BOT, 3, 3, 0.0\n")
        f.write(f"{b0}, 1, 2, 0.0\n")
        f.write(f"{b1}, 2, 2, 0.0\n")
        f.write(f"TOP, 3, 3, {applied_disp_mm:.6f}\n")
        f.write("*NODE PRINT, NSET=TOP, TOTALS=ONLY\nRF\n")
        f.write("*NODE FILE\nU, RF\n")
        f.write("*EL FILE\nS\n")
        f.write("*END STEP\n")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(n_threads)
    py_dir = Path(sys.executable).parent
    extra_paths = [
        str(py_dir),
        str(py_dir / "Library" / "mingw-w64" / "bin"),
        str(py_dir / "Library" / "usr" / "bin"),
        str(py_dir / "Library" / "bin"),
        str(py_dir / "Scripts"),
    ]
    env["PATH"] = os.pathsep.join(extra_paths) + os.pathsep + env.get("PATH", "")
    t0 = time.perf_counter()
    proc = subprocess.run(
        [ccx_exe, "-i", job_name],
        cwd=str(work_dir),
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    elapsed = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"CalculiX solid failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}")

    rf3, _ = _parse_ccx_dat_reaction(work_dir / f"{job_name}.dat")
    frd_info = _parse_frd_nodal_disp_and_stress(work_dir / f"{job_name}.frd")
    reaction_n = abs(rf3)

    # Export VTU stress field for PyVista visualization
    vtu_path = work_dir / f"{job_name}.vtu"
    node_coords = frd_info.get("node_coords", {})
    disp_map = frd_info.get("disp", {})
    stress_map = frd_info.get("stress", {})
    if node_coords and stress_map:
        disp_arr = np.zeros_like(pts_used)
        vm_arr = np.zeros(len(pts_used), dtype=np.float64)
        for nid in range(1, len(pts_used) + 1):
            if nid in disp_map:
                disp_arr[nid - 1] = disp_map[nid]
            if nid in stress_map:
                sxx, syy, szz, sxy, syz, szx = stress_map[nid]
                vm_arr[nid - 1] = math.sqrt(
                    0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                    + 3.0 * (sxy**2 + syz**2 + szx**2)
                )
        out_mesh = meshio.Mesh(
            points=pts_used,
            cells=[("tetra", tets_used - 1)],
            point_data={"displacement_mm": disp_arr, "von_mises_mpa": vm_arr},
        )
        meshio.write(str(vtu_path), out_mesh)

    max_vm = frd_info.get("max_von_mises_mpa") or 0.0
    p99_vm = frd_info.get("p99_von_mises_mpa") or 0.0
    sf_p99 = sigma_yield_comp_mpa / p99_vm if p99_vm > 0 else None
    sf_max = sigma_yield_comp_mpa / max_vm if max_vm > 0 else None

    result: dict[str, Any] = {
        "solver": "calculix_ccx_C3D4_solid",
        "solve_time_s": round(elapsed, 2),
        "n_nodes": int(len(pts_used)),
        "n_tet_elements": int(len(tets_used)),
        "applied_disp_mm": applied_disp_mm,
        "ref_reaction_force_n": round(reaction_n, 3),
        "effective_stiffness_n_per_mm": round(reaction_n / abs(applied_disp_mm), 2),
        "effective_modulus_mpa": round((reaction_n / (Lx * Ly)) / (abs(applied_disp_mm) / Lz), 3),
        "max_disp_mag_mm": frd_info.get("max_disp_mag_mm"),
        "max_von_mises_mpa": max_vm,
        "p99_von_mises_mpa": p99_vm,
        "max_principal_tensile_mpa": frd_info.get("max_principal_tensile_mpa"),
        "load_at_max_vm_yield_n": round(reaction_n * sf_max, 2) if sf_max else None,
        "load_at_p99_vm_yield_n": round(reaction_n * sf_p99, 2) if sf_p99 else None,
        "vtu_path": str(vtu_path) if vtu_path.exists() else None,
        "inp_path": str(inp_path),
    }
    if estimated_mass_g and estimated_mass_g > 0 and sf_p99:
        result["specific_p99_yield_n_per_g"] = round((reaction_n * sf_p99) / estimated_mass_g, 2)
    return result


def run_calculix_quarter_hex_fea(
    graph: LatticeGraph,
    cfg: dict[str, Any],
    work_dir: Path,
    mesh_out_path: Path,
    job_name: str,
    E_mpa: float,
    poisson: float,
    sigma_yield_comp_mpa: float,
    pitch_mm: float = 0.625,
    applied_disp_mm: float = -1.0,
    estimated_mass_g: float | None = None,
    n_threads: int = 12,
    use_iterative_solver: bool = False,
    element_type: str = "C3D8I",
) -> dict[str, Any]:
    """Generate 1/4-symmetry C3D8I hexahedral mesh from exact lattice SDF and solve in CalculiX."""
    from scipy import ndimage

    work_dir.mkdir(parents=True, exist_ok=True)
    mesh_out_path.parent.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()

    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    hx, hy = 0.5 * Lx, 0.5 * Ly
    nx = int(round(hx / pitch_mm))
    ny = int(round(hy / pitch_mm))
    nz = int(round(Lz / pitch_mm))
    dx, dy, dz = hx / nx, hy / ny, Lz / nz

    t0 = time.perf_counter()
    xs = (np.arange(nx) + 0.5) * dx
    ys = (np.arange(ny) + 0.5) * dy
    zs = (np.arange(nz) + 0.5) * dz
    GX, GY = np.meshgrid(xs, ys, indexing="ij")

    q_edges = [
        (u, v, float(r))
        for (u, v), r in zip(graph.edges, graph.radii)
        if min(graph.nodes[u, 0], graph.nodes[v, 0]) <= hx + 2.0
        and min(graph.nodes[u, 1], graph.nodes[v, 1]) <= hy + 2.0
    ]
    node_r = 0.5 * float(cfg["strut_diameter_mm"]) * float(cfg.get("junction_node_scale", 1.18))
    q_nodes = [p for p in graph.nodes if p[0] <= hx + 2.0 and p[1] <= hy + 2.0]

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav2 = (0.5 * float(cav["sphere_diameter_mm"])) ** 2
    opening = cfg.get("egg_insertion_opening", {})
    has_shaft = opening.get("mode") == "top_access_shaft"
    r_open2 = (0.5 * float(opening.get("opening_diameter_mm", 0.0))) ** 2
    bot_t = float(cfg.get("bottom_plate_thickness_mm", 0.0))
    top_t = float(cfg.get("top_plate_thickness_mm", 0.0))
    hole_d = float(cfg.get("plate_inner_hole_diameter_mm", 52.0))
    bot_hole_r2 = (0.5 * min(38.0, hole_d)) ** 2
    top_hole_r2 = (0.5 * hole_d) ** 2

    occ = np.zeros((nx, ny, nz), dtype=bool)
    r_xy2 = (GX - cx) ** 2 + (GY - cy) ** 2

    for k, z in enumerate(zs):
        sl = np.zeros((nx, ny), dtype=bool)
        if bot_t > 0.0 and z <= bot_t:
            sl |= r_xy2 >= bot_hole_r2
        if top_t > 0.0 and z >= Lz - top_t:
            sl |= r_xy2 >= top_hole_r2

        for u, v, r in q_edges:
            p1, p2 = graph.nodes[u], graph.nodes[v]
            if z < min(p1[2], p2[2]) - r - 0.5 or z > max(p1[2], p2[2]) + r + 0.5:
                continue
            ab = p2 - p1
            ab2 = float(np.dot(ab, ab))
            if ab2 < 1e-12:
                continue
            t = np.clip(((GX - p1[0]) * ab[0] + (GY - p1[1]) * ab[1] + (z - p1[2]) * ab[2]) / ab2, 0.0, 1.0)
            dd2 = (GX - (p1[0] + t * ab[0])) ** 2 + (GY - (p1[1] + t * ab[1])) ** 2 + (z - (p1[2] + t * ab[2])) ** 2
            sl |= dd2 <= (r * r)

        for pt in q_nodes:
            if abs(z - pt[2]) <= node_r + 0.1:
                sl |= ((GX - pt[0]) ** 2 + (GY - pt[1]) ** 2 + (z - pt[2]) ** 2) <= (node_r * node_r)

        sl &= (r_xy2 + (z - cz) ** 2) >= r_cav2
        if has_shaft and z >= cz:
            sl &= r_xy2 >= r_open2
        occ[:, :, k] = sl

    # Keep only 6-connected largest solid component (eliminates any isolated edge voxels)
    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        occ = labeled == int(np.argmax(sizes))

    ii, jj, kk = np.nonzero(occ)
    n_hex = len(ii)

    # Structured corner node numbering on (nx+1, ny+1, nz+1) grid
    def corner_id(ix: np.ndarray, iy: np.ndarray, iz: np.ndarray) -> np.ndarray:
        return ix * ((ny + 1) * (nz + 1)) + iy * (nz + 1) + iz

    # CalculiX C3D8 node ordering: bottom face CCW looking from top (000,100,110,010), top face (001,101,111,011)
    c000 = corner_id(ii, jj, kk)
    c100 = corner_id(ii + 1, jj, kk)
    c110 = corner_id(ii + 1, jj + 1, kk)
    c010 = corner_id(ii, jj + 1, kk)
    c001 = corner_id(ii, jj, kk + 1)
    c101 = corner_id(ii + 1, jj, kk + 1)
    c111 = corner_id(ii + 1, jj + 1, kk + 1)
    c011 = corner_id(ii, jj + 1, kk + 1)
    hex_raw = np.stack([c000, c100, c110, c010, c001, c101, c111, c011], axis=1)

    used_nodes = np.unique(hex_raw.ravel())
    remap = np.full((nx + 1) * (ny + 1) * (nz + 1), -1, dtype=np.int64)
    remap[used_nodes] = np.arange(len(used_nodes), dtype=np.int64)
    hex_conn = remap[hex_raw] + 1  # 1-indexed

    nix = used_nodes // ((ny + 1) * (nz + 1))
    rem = used_nodes % ((ny + 1) * (nz + 1))
    niy = rem // (nz + 1)
    niz = rem % (nz + 1)
    coords = np.column_stack([nix * dx, niy * dy, niz * dz])
    mesh_time = time.perf_counter() - t0

    # Save mesh to meshes/ for reproducibility
    meshio.write(
        str(mesh_out_path),
        meshio.Mesh(points=coords, cells=[("hexahedron", hex_conn - 1)]),
    )

    sym_x_nodes = (np.where(nix == nx)[0] + 1).tolist()
    sym_y_nodes = (np.where(niy == ny)[0] + 1).tolist()
    bot_nodes = (np.where(niz == 0)[0] + 1).tolist()
    top_nodes = (np.where(niz == nz)[0] + 1).tolist()

    inp_path = work_dir / f"{job_name}.inp"
    with inp_path.open("w", encoding="utf-8") as f:
        f.write(f"*HEADING\nICAMC 2027 Quarter-Symmetry C3D8I Hex FEA: {job_name}\n")
        f.write("*NODE\n")
        for idx, pt in enumerate(coords, start=1):
            f.write(f"{idx}, {pt[0]:.4f}, {pt[1]:.4f}, {pt[2]:.4f}\n")
        f.write(f"*ELEMENT, TYPE={element_type}, ELSET=EALL\n")
        for eid, h in enumerate(hex_conn, start=1):
            f.write(f"{eid}, {h[0]}, {h[1]}, {h[2]}, {h[3]}, {h[4]}, {h[5]}, {h[6]}, {h[7]}\n")
        for name, nlist in [("SYMX", sym_x_nodes), ("SYMY", sym_y_nodes), ("BOT", bot_nodes), ("TOP", top_nodes)]:
            f.write(f"*NSET, NSET={name}\n")
            for k in range(0, len(nlist), 12):
                f.write(", ".join(str(n) for n in nlist[k : k + 12]) + "\n")
        f.write("*MATERIAL, NAME=POLYMER\n*ELASTIC\n")
        f.write(f"{E_mpa:.3f}, {poisson:.4f}\n")
        f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=POLYMER\n")
        static_card = "*STATIC, SOLVER=ITERATIVE SCALING\n" if use_iterative_solver else "*STATIC\n"
        f.write(f"*STEP\n{static_card}*BOUNDARY\n")
        f.write("SYMX, 1, 1, 0.0\n")
        f.write("SYMY, 2, 2, 0.0\n")
        f.write("BOT, 3, 3, 0.0\n")
        f.write(f"TOP, 3, 3, {applied_disp_mm:.6f}\n")
        f.write("*NODE PRINT, NSET=TOP, TOTALS=ONLY\nRF\n")
        f.write("*NODE FILE\nU, RF\n")
        f.write("*EL FILE\nS\n")
        f.write("*END STEP\n")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(n_threads)
    py_dir = Path(sys.executable).parent
    extra_paths = [
        str(py_dir),
        str(py_dir / "Library" / "mingw-w64" / "bin"),
        str(py_dir / "Library" / "usr" / "bin"),
        str(py_dir / "Library" / "bin"),
        str(py_dir / "Scripts"),
    ]
    env["PATH"] = os.pathsep.join(extra_paths) + os.pathsep + env.get("PATH", "")

    t_solve = time.perf_counter()
    proc = subprocess.run(
        [ccx_exe, "-i", job_name],
        cwd=str(work_dir),
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )
    solve_time = time.perf_counter() - t_solve
    if proc.returncode != 0:
        raise RuntimeError(f"CalculiX quarter hex failed (rc={proc.returncode}): {proc.stdout}\n{proc.stderr}")

    rf3_quarter, _ = _parse_ccx_dat_reaction(work_dir / f"{job_name}.dat")
    reaction_full_n = 4.0 * abs(rf3_quarter)
    frd_info = _parse_frd_nodal_disp_and_stress(work_dir / f"{job_name}.frd")

    vtu_path = work_dir / f"{job_name}.vtu"
    disp_map = frd_info.get("disp", {})
    stress_map = frd_info.get("stress", {})
    if disp_map and stress_map:
        disp_arr = np.zeros_like(coords)
        vm_arr = np.zeros(len(coords), dtype=np.float64)
        for nid in range(1, len(coords) + 1):
            if nid in disp_map:
                disp_arr[nid - 1] = disp_map[nid]
            if nid in stress_map:
                sxx, syy, szz, sxy, syz, szx = stress_map[nid]
                vm_arr[nid - 1] = math.sqrt(
                    0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
                    + 3.0 * (sxy**2 + syz**2 + szx**2)
                )
        meshio.write(
            str(vtu_path),
            meshio.Mesh(
                points=coords,
                cells=[("hexahedron", hex_conn - 1)],
                point_data={"displacement_mm": disp_arr, "von_mises_mpa": vm_arr},
            ),
        )

    max_vm = frd_info.get("max_von_mises_mpa") or 0.0
    p99_vm = frd_info.get("p99_von_mises_mpa") or 0.0
    sf_p99 = sigma_yield_comp_mpa / p99_vm if p99_vm > 0 else None
    sf_max = sigma_yield_comp_mpa / max_vm if max_vm > 0 else None
    vol_full_mm3 = 4.0 * n_hex * dx * dy * dz

    result: dict[str, Any] = {
        "solver": f"calculix_ccx_{element_type}_quarter_symmetry",
        "pitch_mm": round(dx, 4),
        "mesh_time_s": round(mesh_time, 2),
        "solve_time_s": round(solve_time, 2),
        "n_nodes_quarter": int(len(coords)),
        "n_hex_elements_quarter": int(n_hex),
        "meshed_full_volume_mm3": round(vol_full_mm3, 1),
        "applied_disp_mm": applied_disp_mm,
        "quarter_reaction_force_n": round(abs(rf3_quarter), 3),
        "full_cube_reaction_force_n": round(reaction_full_n, 3),
        "effective_stiffness_n_per_mm": round(reaction_full_n / abs(applied_disp_mm), 2),
        "effective_modulus_mpa": round((reaction_full_n / (Lx * Ly)) / (abs(applied_disp_mm) / Lz), 3),
        "max_disp_mag_mm": frd_info.get("max_disp_mag_mm"),
        "max_von_mises_mpa": max_vm,
        "p99_von_mises_mpa": p99_vm,
        "max_principal_tensile_mpa": frd_info.get("max_principal_tensile_mpa"),
        "load_at_max_vm_yield_n": round(reaction_full_n * sf_max, 2) if sf_max else None,
        "load_at_p99_vm_yield_n": round(reaction_full_n * sf_p99, 2) if sf_p99 else None,
        "mesh_path": str(mesh_out_path),
        "vtu_path": str(vtu_path) if vtu_path.exists() else None,
        "inp_path": str(inp_path),
    }
    if estimated_mass_g and estimated_mass_g > 0 and sf_p99:
        result["specific_p99_yield_n_per_g"] = round((reaction_full_n * sf_p99) / estimated_mass_g, 2)
    return result
