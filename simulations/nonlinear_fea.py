"""Universal 3D CalculiX linear, buckling, imperfection-seeded nonlinear (*NLGEOM + *PLASTIC),
and load-displacement curve extractor for both strut-graph and implicit TPMS/Topo-Opt solids.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import math
import os
import subprocess
import sys
import time
import meshio
import numpy as np
from scipy import ndimage

from cad.octet_truss import LatticeGraph
from cad.implicit_tpms import evaluate_implicit_sdf_grid
from simulations.calculix_fea import (
    find_ccx_executable,
    _parse_frd_nodal_disp_and_stress,
)


def _ccx_env(n_threads: int = 12) -> dict[str, str]:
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
    return env


def _build_occ_from_graph(
    graph: LatticeGraph,
    cfg: dict[str, Any],
    nx: int,
    ny: int,
    nz: int,
    x_max: float,
    y_max: float,
    z_max: float,
) -> tuple[np.ndarray, float, float, float]:
    dx, dy, dz = x_max / nx, y_max / ny, z_max / nz
    xs = (np.arange(nx) + 0.5) * dx
    ys = (np.arange(ny) + 0.5) * dy
    zs = (np.arange(nz) + 0.5) * dz
    GX, GY = np.meshgrid(xs, ys, indexing="ij")

    has_hollow = graph.inner_radii is not None
    q_edges = [
        (u, v, float(r), float(graph.inner_radii[idx]) if has_hollow else 0.0)
        for idx, ((u, v), r) in enumerate(zip(graph.edges, graph.radii))
        if min(graph.nodes[u, 0], graph.nodes[v, 0]) <= x_max + 2.5
        and min(graph.nodes[u, 1], graph.nodes[v, 1]) <= y_max + 2.5
    ]
    base_node_scale = float(cfg.get("junction_node_scale", 1.20))
    node_max_r = np.zeros(len(graph.nodes), dtype=np.float64)
    for (u, v), r in zip(graph.edges, graph.radii):
        node_max_r[u] = max(node_max_r[u], float(r))
        node_max_r[v] = max(node_max_r[v], float(r))
    q_nodes = [
        (p, float(nr * base_node_scale))
        for p, nr in zip(graph.nodes, node_max_r)
        if p[0] <= x_max + 2.5 and p[1] <= y_max + 2.5 and nr > 0.1
    ]

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav2 = (0.5 * float(cav["sphere_diameter_mm"])) ** 2
    opening = cfg.get("egg_insertion_opening", {})
    has_shaft = opening.get("mode") == "top_access_shaft"
    r_open2 = (0.5 * float(opening.get("opening_diameter_mm", 51.0))) ** 2
    bot_t = float(cfg.get("bottom_plate_thickness_mm", 1.6))
    top_t = float(cfg.get("top_plate_thickness_mm", 1.6))
    bot_hole_r2 = (0.5 * float(cfg.get("bottom_hole_diameter_mm", 38.0))) ** 2
    plate_style = cfg.get("plate_style", "annular")

    occ = np.zeros((nx, ny, nz), dtype=bool)
    r_xy2 = (GX - cx) ** 2 + (GY - cy) ** 2

    # Precompute ribbed plate XY mask if needed
    if plate_style == "ribbed_ring":
        in_border = (GX <= 7.0) | (GX >= 93.0) | (GY <= 7.0) | (GY >= 93.0)
        in_diag = (np.abs((GX - cx) - (GY - cy)) <= 3.6) | (np.abs((GX - cx) + (GY - cy)) <= 3.6)
        bot_plate_mask = (in_border | in_diag | (r_xy2 <= (math.sqrt(bot_hole_r2) + 8.0) ** 2)) & (r_xy2 >= bot_hole_r2)
        top_plate_mask = (in_border | in_diag | (r_xy2 <= (math.sqrt(r_open2) + 8.4) ** 2)) & (r_xy2 >= r_open2)
    else:
        bot_plate_mask = r_xy2 >= bot_hole_r2
        top_plate_mask = r_xy2 >= r_open2

    for k, z in enumerate(zs):
        sl = np.zeros((nx, ny), dtype=bool)
        if bot_t > 0.0 and z <= bot_t:
            sl |= bot_plate_mask
        if top_t > 0.0 and z >= z_max - top_t:
            sl |= top_plate_mask

        for u, v, r, ri in q_edges:
            p1, p2 = graph.nodes[u], graph.nodes[v]
            if z < min(p1[2], p2[2]) - r - 0.5 or z > max(p1[2], p2[2]) + r + 0.5:
                continue
            ab = p2 - p1
            ab2 = float(np.dot(ab, ab))
            if ab2 < 1e-12:
                continue
            t = np.clip(((GX - p1[0]) * ab[0] + (GY - p1[1]) * ab[1] + (z - p1[2]) * ab[2]) / ab2, 0.0, 1.0)
            dd2 = (GX - (p1[0] + t * ab[0])) ** 2 + (GY - (p1[1] + t * ab[1])) ** 2 + (z - (p1[2] + t * ab[2])) ** 2
            if ri > 0.15:
                L_seg = math.sqrt(ab2)
                in_mid_bore = (t * L_seg > 0.75 * r) & ((1.0 - t) * L_seg > 0.75 * r)
                sl |= (dd2 <= (r * r)) & (~(in_mid_bore & (dd2 < (ri * ri))))
            else:
                sl |= dd2 <= (r * r)

        for pt, nr in q_nodes:
            if abs(z - pt[2]) <= nr + 0.1:
                sl |= ((GX - pt[0]) ** 2 + (GY - pt[1]) ** 2 + (z - pt[2]) ** 2) <= (nr * nr)

        sl &= (r_xy2 + (z - cz) ** 2) >= r_cav2
        if has_shaft and z >= cz:
            sl &= r_xy2 >= r_open2
        occ[:, :, k] = sl

    return occ, dx, dy, dz


def _hex_mesh_from_occ(
    occ: np.ndarray,
    dx: float,
    dy: float,
    dz: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Filter largest 6-connected component and build C3D8 node coords and connectivity."""
    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        occ = labeled == int(np.argmax(sizes))

    nx, ny, nz = occ.shape
    ii, jj, kk = np.nonzero(occ)

    def cid(ix: np.ndarray, iy: np.ndarray, iz: np.ndarray) -> np.ndarray:
        return ix * ((ny + 1) * (nz + 1)) + iy * (nz + 1) + iz

    hex_raw = np.stack(
        [
            cid(ii, jj, kk), cid(ii + 1, jj, kk), cid(ii + 1, jj + 1, kk), cid(ii, jj + 1, kk),
            cid(ii, jj, kk + 1), cid(ii + 1, jj, kk + 1), cid(ii + 1, jj + 1, kk + 1), cid(ii, jj + 1, kk + 1),
        ],
        axis=1,
    )
    used = np.unique(hex_raw.ravel())
    remap = np.full((nx + 1) * (ny + 1) * (nz + 1), -1, dtype=np.int64)
    remap[used] = np.arange(len(used), dtype=np.int64)
    hex_conn = remap[hex_raw] + 1
    nix = used // ((ny + 1) * (nz + 1))
    rem = used % ((ny + 1) * (nz + 1))
    niy = rem // (nz + 1)
    niz = rem % (nz + 1)
    coords = np.column_stack([nix * dx, niy * dy, niz * dz])
    return coords, hex_conn, nix, niy, niz


def _parse_nonlinear_step_reactions(dat_path: Path) -> list[tuple[float, float]]:
    """Extract (time_fraction, total_RF3_N) pairs for each *STATIC/*NLGEOM increment in .dat."""
    if not dat_path.exists():
        return []
    lines = dat_path.read_text(encoding="utf-8", errors="replace").splitlines()
    pairs: list[tuple[float, float]] = []
    cur_t = None
    expect_val = False
    for ln in lines:
        s = ln.strip()
        if s.startswith("total force") and "time" in s:
            try:
                cur_t = float(s.split("time")[-1].strip())
                expect_val = True
            except ValueError:
                cur_t = None
                expect_val = False
            continue
        if expect_val and s:
            parts = s.split()
            if len(parts) >= 3:
                try:
                    rf3 = float(parts[2])
                    if cur_t is not None:
                        pairs.append((cur_t, abs(rf3)))
                except ValueError:
                    pass
                expect_val = False
    return pairs


def run_solid_linear_and_nonlinear_fea(
    cfg: dict[str, Any],
    work_dir: Path,
    job_name: str,
    E_mpa: float,
    poisson: float,
    sigma_yield_comp_mpa: float,
    sigma_tensile_z_mpa: float,
    estimated_mass_g: float,
    graph: LatticeGraph | None = None,
    precomputed_sdf: np.ndarray | None = None,
    use_quarter_symmetry: bool = True,
    pitch_mm: float = 0.8065,
    run_nonlinear: bool = True,
    max_comp_disp_mm: float = 4.0,
    imperfection_amp_mm: float = 0.18,
    n_threads: int = 12,
    nl_timeout_s: float = 360.0,
) -> dict[str, Any]:
    """Run 3D CalculiX linear elastic + imperfection-seeded *NLGEOM + *PLASTIC compression FEA."""
    work_dir.mkdir(parents=True, exist_ok=True)
    ccx_exe = find_ccx_executable()
    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    x_max = 0.5 * Lx if use_quarter_symmetry else Lx
    y_max = 0.5 * Ly if use_quarter_symmetry else Ly
    scale_sym = 4.0 if use_quarter_symmetry else 1.0

    nx = max(16, int(round(x_max / pitch_mm)))
    ny = max(16, int(round(y_max / pitch_mm)))
    nz = max(32, int(round(Lz / pitch_mm)))

    t_mesh0 = time.perf_counter()
    if graph is not None:
        occ, dx, dy, dz = _build_occ_from_graph(graph, cfg, nx, ny, nz, x_max, y_max, Lz)
    elif precomputed_sdf is not None:
        # Interpolate SDF onto (nx, ny, nz) voxel centers
        zoom_f = (
            (nx / precomputed_sdf.shape[0]) * (x_max / Lx),
            (ny / precomputed_sdf.shape[1]) * (y_max / Ly),
            nz / precomputed_sdf.shape[2],
        )
        # Direct trilinear sampling at exact voxel center coordinates
        xs = (np.arange(nx) + 0.5) * (x_max / nx)
        ys = (np.arange(ny) + 0.5) * (y_max / ny)
        zs = (np.arange(nz) + 0.5) * (Lz / nz)
        GX, GY, GZ = np.meshgrid(xs, ys, zs, indexing="ij")
        sx = (precomputed_sdf.shape[0] - 1) / Lx
        sy = (precomputed_sdf.shape[1] - 1) / Ly
        sz = (precomputed_sdf.shape[2] - 1) / Lz
        sampled = ndimage.map_coordinates(precomputed_sdf, [GX * sx, GY * sy, GZ * sz], order=1, mode="nearest")
        occ = sampled >= 0.0
        dx, dy, dz = x_max / nx, y_max / ny, Lz / nz
    else:
        sdf, _ = evaluate_implicit_sdf_grid(cfg, nx=nx, ny=ny, nz=nz, x_range=(0.5 * x_max / nx, x_max - 0.5 * x_max / nx), y_range=(0.5 * y_max / ny, y_max - 0.5 * y_max / ny), z_range=(0.5 * Lz / nz, Lz - 0.5 * Lz / nz))
        occ = sdf >= 0.0
        dx, dy, dz = x_max / nx, y_max / ny, Lz / nz

    coords, hex_conn, nix, niy, niz = _hex_mesh_from_occ(occ, dx, dy, dz)
    mesh_time = time.perf_counter() - t_mesh0
    n_hex = len(hex_conn)
    vol_full_mm3 = scale_sym * n_hex * dx * dy * dz

    # Ensure C3D8I fits comfortably under Windows Spooles node limit (~280k internal nodes -> ~55k C3D8I hexes)
    etype = "C3D8I" if n_hex <= 54000 else "C3D8"

    # Optional geometric imperfection: smooth lateral bow delta_x, delta_y = amp * sin(pi*z/Lz)
    # Kept zero on symmetry planes & top/bottom platens to preserve flat platen contact!
    coords_imp = coords.copy()
    if imperfection_amp_mm > 0.0:
        z_shape = np.sin(math.pi * coords[:, 2] / Lz)
        x_scale = 1.0 - (coords[:, 0] / 50.0 if use_quarter_symmetry else 0.0)
        coords_imp[:, 0] += imperfection_amp_mm * z_shape * np.clip(x_scale, 0.0, 1.0)

    bot_nodes = (np.where(niz == 0)[0] + 1).tolist()
    top_nodes = (np.where(niz == nz)[0] + 1).tolist()
    if not bot_nodes or not top_nodes:
        raise RuntimeError(
            f"Mesh {job_name} (pitch={dx:.3f}mm, {n_hex} hexes) disconnected between top and bottom platens "
            f"(bot={len(bot_nodes)}, top={len(top_nodes)}). Decrease pitch_mm below wall thickness."
        )
    sym_x_nodes = (np.where(nix == nx)[0] + 1).tolist() if use_quarter_symmetry else []
    sym_y_nodes = (np.where(niy == ny)[0] + 1).tolist() if use_quarter_symmetry else []

    def write_common_mesh(f, pts: np.ndarray) -> None:
        f.write("*NODE\n")
        for idx, pt in enumerate(pts, start=1):
            f.write(f"{idx}, {pt[0]:.4f}, {pt[1]:.4f}, {pt[2]:.4f}\n")
        f.write(f"*ELEMENT, TYPE={etype}, ELSET=EALL\n")
        for eid, h in enumerate(hex_conn, start=1):
            f.write(f"{eid}, {h[0]}, {h[1]}, {h[2]}, {h[3]}, {h[4]}, {h[5]}, {h[6]}, {h[7]}\n")
        for name, nlist in [("BOT", bot_nodes), ("TOP", top_nodes), ("SYMX", sym_x_nodes), ("SYMY", sym_y_nodes)]:
            if nlist:
                f.write(f"*NSET, NSET={name}\n")
                for k in range(0, len(nlist), 12):
                    f.write(", ".join(str(n) for n in nlist[k : k + 12]) + "\n")

    # 1. Linear static elastic run (perfect geometry, 1.0 mm compression)
    lin_job = f"{job_name}_lin"
    with (work_dir / f"{lin_job}.inp").open("w", encoding="utf-8") as f:
        f.write(f"*HEADING\n{lin_job}\n")
        write_common_mesh(f, coords)
        f.write(f"*MATERIAL, NAME=POLY\n*ELASTIC\n{E_mpa:.3f}, {poisson:.4f}\n")
        f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=POLY\n")
        f.write("*STEP\n*STATIC\n*BOUNDARY\nBOT, 3, 3, 0.0\n")
        if use_quarter_symmetry:
            f.write("SYMX, 1, 1, 0.0\nSYMY, 2, 2, 0.0\n")
        else:
            b0 = bot_nodes[0]
            b1 = max(bot_nodes, key=lambda n: abs(coords[n - 1, 0] - coords[b0 - 1, 0]))
            f.write(f"{b0}, 1, 2, 0.0\n{b1}, 2, 2, 0.0\n")
        f.write("TOP, 3, 3, -1.0\n")
        f.write("*NODE PRINT, NSET=TOP, TOTALS=ONLY\nRF\n*NODE FILE\nU, RF\n*EL FILE\nS\n*END STEP\n")

    t0 = time.perf_counter()
    proc_lin = subprocess.run([ccx_exe, "-i", lin_job], cwd=str(work_dir), env=_ccx_env(n_threads), capture_output=True, text=True, timeout=240)
    lin_time = time.perf_counter() - t0
    if proc_lin.returncode != 0:
        raise RuntimeError(f"Linear CCX failed ({lin_job}): {proc_lin.stdout[-500:]}")

    lin_pairs = _parse_nonlinear_step_reactions(work_dir / f"{lin_job}.dat")
    rf_lin_full = scale_sym * lin_pairs[-1][1]
    frd_lin = _parse_frd_nodal_disp_and_stress(work_dir / f"{lin_job}.frd")

    # Compute deformed cavity radius at 1.0 mm linear compression
    cav = cfg["egg_cavity"]
    center = np.array(cav["center_mm"], dtype=np.float64)
    disp_map = frd_lin.get("disp", {})
    r_before = np.linalg.norm(coords - center, axis=1)
    near_cav = r_before < 40.0
    max_cav_inward_1mm = 0.0
    if np.any(near_cav) and disp_map:
        d_arr = np.array([disp_map.get(i + 1, (0.0, 0.0, 0.0)) for i in np.where(near_cav)[0]])
        r_after = np.linalg.norm((coords[near_cav] + d_arr) - center, axis=1)
        max_cav_inward_1mm = float(np.max(r_before[near_cav] - r_after))

    p99_vm = float(frd_lin.get("p99_von_mises_mpa") or 1.0)
    max_vm = float(frd_lin.get("max_von_mises_mpa") or 1.0)
    max_p1 = float(frd_lin.get("max_principal_tensile_mpa") or 1.0)

    out: dict[str, Any] = {
        "job_name": job_name,
        "symmetry_mode": "quarter_1_4" if use_quarter_symmetry else "full_cube",
        "element_type": etype,
        "pitch_mm": round(dx, 4),
        "n_hex_elements": int(n_hex),
        "meshed_full_volume_mm3": round(vol_full_mm3, 1),
        "mesh_time_s": round(mesh_time, 2),
        "lin_solve_time_s": round(lin_time, 2),
        "lin_stiffness_N_per_mm": round(rf_lin_full, 2),
        "lin_p99_vm_mpa": round(p99_vm, 3),
        "lin_max_vm_mpa": round(max_vm, 3),
        "lin_scf": round(max_vm / p99_vm, 2) if p99_vm > 0 else None,
        "lin_max_principal_tensile_mpa": round(max_p1, 3),
        "lin_load_p99_yield_N": round(rf_lin_full * sigma_yield_comp_mpa / p99_vm, 1),
        "lin_load_interlayer_tens_N": round(rf_lin_full * sigma_tensile_z_mpa / max(1e-3, max_p1), 1),
        "cavity_inward_disp_at_1mm_mm": round(max_cav_inward_1mm, 4),
    }

    # 2. Nonlinear *NLGEOM + *PLASTIC + geometric imperfection compression run
    if run_nonlinear:
        nl_job = f"{job_name}_nl"
        # Elastic-perfectly-plastic with slight tangent modulus (1% E) to aid numerical stability past yield
        sig_y0 = 0.82 * sigma_yield_comp_mpa
        sig_y1 = sigma_yield_comp_mpa
        with (work_dir / f"{nl_job}.inp").open("w", encoding="utf-8") as f:
            f.write(f"*HEADING\n{nl_job} Nonlinear NLGEOM+Plastic+Imperfection\n")
            write_common_mesh(f, coords_imp)
            f.write(f"*MATERIAL, NAME=POLY\n*ELASTIC\n{E_mpa:.3f}, {poisson:.4f}\n")
            f.write(f"*PLASTIC\n{sig_y0:.2f}, 0.0\n{sig_y1:.2f}, 0.015\n{sig_y1 * 1.03:.2f}, 0.10\n")
            f.write("*SOLID SECTION, ELSET=EALL, MATERIAL=POLY\n")
            f.write("*STEP, NLGEOM, INC=40\n*STATIC\n0.1, 1.0, 1e-4, 0.15\n*BOUNDARY\nBOT, 3, 3, 0.0\n")
            if use_quarter_symmetry:
                f.write("SYMX, 1, 1, 0.0\nSYMY, 2, 2, 0.0\n")
            else:
                b0 = bot_nodes[0]
                b1 = max(bot_nodes, key=lambda n: abs(coords_imp[n - 1, 0] - coords_imp[b0 - 1, 0]))
                f.write(f"{b0}, 1, 2, 0.0\n{b1}, 2, 2, 0.0\n")
            f.write(f"TOP, 3, 3, {-max_comp_disp_mm:.4f}\n")
            f.write("*NODE PRINT, NSET=TOP, TOTALS=ONLY\nRF\n*NODE FILE\nU, RF\n*EL FILE\nS\n*END STEP\n")

        t1 = time.perf_counter()
        try:
            proc_nl = subprocess.run([ccx_exe, "-i", nl_job], cwd=str(work_dir), env=_ccx_env(n_threads), capture_output=True, text=True, timeout=nl_timeout_s)
            nl_time = time.perf_counter() - t1
            nl_pairs = _parse_nonlinear_step_reactions(work_dir / f"{nl_job}.dat")
            if nl_pairs:
                curve = [
                    {"disp_mm": round(t * max_comp_disp_mm, 3), "load_N": round(scale_sym * f_q, 1)}
                    for t, f_q in nl_pairs
                ]
                peak_load = max(pt["load_N"] for pt in curve)
                # Compute work / energy absorption up to max solved displacement via trapezoidal integration
                disps = np.array([pt["disp_mm"] for pt in curve], dtype=np.float64)
                loads = np.array([pt["load_N"] for pt in curve], dtype=np.float64)
                energy_j = float(np.trapezoid(loads, disps) / 1000.0) if len(curve) > 1 else 0.0

                frd_nl = _parse_frd_nodal_disp_and_stress(work_dir / f"{nl_job}.frd")
                nl_disp = frd_nl.get("disp", {})
                nl_cav_inward = 0.0
                if np.any(near_cav) and nl_disp:
                    d_arr_nl = np.array([nl_disp.get(i + 1, (0.0, 0.0, 0.0)) for i in np.where(near_cav)[0]])
                    r_after_nl = np.linalg.norm((coords_imp[near_cav] + d_arr_nl) - center, axis=1)
                    nl_cav_inward = float(np.max(r_before[near_cav] - r_after_nl))

                out["nonlinear"] = {
                    "converged_rc": int(proc_nl.returncode),
                    "solve_time_s": round(nl_time, 2),
                    "imperfection_amp_mm": imperfection_amp_mm,
                    "max_disp_reached_mm": curve[-1]["disp_mm"],
                    "peak_nonlinear_load_N": round(peak_load, 1),
                    "peak_nonlinear_load_kgf": round(peak_load / 9.80665, 1),
                    "specific_peak_load_N_per_g": round(peak_load / estimated_mass_g, 2),
                    "specific_peak_load_kgf_per_g": round((peak_load / 9.80665) / estimated_mass_g, 3),
                    "energy_absorbed_J": round(energy_j, 2),
                    "max_cavity_inward_disp_mm": round(nl_cav_inward, 3),
                    "load_disp_curve": curve,
                    "vtu_note": f"{nl_job}.frd",
                }
            else:
                out["nonlinear"] = {"error": f"No converged increments (rc={proc_nl.returncode})"}
        except Exception as exc:
            out["nonlinear"] = {"error": str(exc)}

    return out
