"""3D SIMP Topology Optimization Engine for ICAMC 2027 Prototype 1 (1/4 Symmetry).

Optimizes 3D material density rho(x, y, z) inside [0, 100]^3 cube around the >50 mm spherical
egg cavity & top shaft using Optimality Criteria + sensitivity filtering + multi-load stabilization
(axial platen compression + lateral shear load) for printable arch/ribbed lattice structures.
"""

from __future__ import annotations

from typing import Any
import math
import time
import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import spsolve
import manifold3d
import pyvista as pv
import trimesh

from cad.topology_graphs import build_bearing_plates_and_plug


def _hex8_stiffness_matrix(E: float = 1.0, nu: float = 0.35, dx: float = 1.0) -> np.ndarray:
    """Compute exact 24x24 8-node hexahedral linear elastic element stiffness matrix (2x2x2 Gauss)."""
    gp = [-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0)]
    c = E / ((1.0 + nu) * (1.0 - 2.0 * nu))
    C = c * np.array(
        [
            [1 - nu, nu, nu, 0, 0, 0],
            [nu, 1 - nu, nu, 0, 0, 0],
            [nu, nu, 1 - nu, 0, 0, 0],
            [0, 0, 0, (1 - 2 * nu) / 2, 0, 0],
            [0, 0, 0, 0, (1 - 2 * nu) / 2, 0],
            [0, 0, 0, 0, 0, (1 - 2 * nu) / 2],
        ],
        dtype=np.float64,
    )
    # Local node coords in [-1, 1]^3 matching standard FEM order
    nat = np.array(
        [
            [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
            [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
        ],
        dtype=np.float64,
    )
    Ke = np.zeros((24, 24), dtype=np.float64)
    jac_inv = 2.0 / dx
    det_j = (dx / 2.0) ** 3

    for xi in gp:
        for eta in gp:
            for zeta in gp:
                dN_nat = np.zeros((3, 8), dtype=np.float64)
                for a in range(8):
                    sx, sy, sz = nat[a]
                    dN_nat[0, a] = 0.125 * sx * (1.0 + sy * eta) * (1.0 + sz * zeta)
                    dN_nat[1, a] = 0.125 * sy * (1.0 + sx * xi) * (1.0 + sz * zeta)
                    dN_nat[2, a] = 0.125 * sz * (1.0 + sx * xi) * (1.0 + sy * eta)
                dN = dN_nat * jac_inv
                B = np.zeros((6, 24), dtype=np.float64)
                for a in range(8):
                    B[0, 3 * a] = dN[0, a]
                    B[1, 3 * a + 1] = dN[1, a]
                    B[2, 3 * a + 2] = dN[2, a]
                    B[3, 3 * a] = dN[1, a]; B[3, 3 * a + 1] = dN[0, a]
                    B[4, 3 * a + 1] = dN[2, a]; B[4, 3 * a + 2] = dN[1, a]
                    B[5, 3 * a] = dN[2, a]; B[5, 3 * a + 2] = dN[0, a]
                Ke += (B.T @ C @ B) * det_j
    return Ke


def run_quarter_simp_topology_opt(
    cfg: dict[str, Any],
    vol_frac_target: float = 0.135,
    nx: int = 14,
    ny: int = 14,
    nz: int = 28,
    n_iters: int = 22,
    penal: float = 3.0,
    filter_radius_elems: float = 1.35,
) -> tuple[np.ndarray, dict[str, Any]]:
    """Run 1/4-symmetry 3D SIMP topology optimization around central egg cavity."""
    t0 = time.perf_counter()
    hx, hy, Lz = 50.0, 50.0, 100.0
    dx = hx / nx
    Ke0 = _hex8_stiffness_matrix(E=1.0, nu=0.35, dx=dx)

    # Element centers in [0, 50] x [0, 50] x [0, 100]
    xc = (np.arange(nx) + 0.5) * (hx / nx)
    yc = (np.arange(ny) + 0.5) * (hy / ny)
    zc = (np.arange(nz) + 0.5) * (Lz / nz)
    XC, YC, ZC = np.meshgrid(xc, yc, zc, indexing="ij")

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav = 0.5 * float(cav["sphere_diameter_mm"]) + 0.6
    r_open = 0.5 * float(cfg.get("egg_insertion_opening", {}).get("opening_diameter_mm", 51.0)) + 0.6

    r_sph = np.sqrt((XC - cx) ** 2 + (YC - cy) ** 2 + (ZC - cz) ** 2)
    r_xy = np.hypot(XC - cx, YC - cy)

    passive_void = (r_sph < r_cav) | ((ZC >= cz) & (r_xy < r_open))
    # Fix bottom and top outer load-bearing rings as solid
    passive_solid = ((ZC <= 3.0) & (r_xy >= 19.0)) | ((ZC >= 97.0) & (r_xy >= r_open))
    design_mask = (~passive_void) & (~passive_solid)

    # Element connectivity (n_elems, 8)
    n_elems = nx * ny * nz
    n_nodes = (nx + 1) * (ny + 1) * (nz + 1)
    n_dof = 3 * n_nodes

    def nid(ix, iy, iz):
        return ix * ((ny + 1) * (nz + 1)) + iy * (nz + 1) + iz

    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ii, jj, kk = ii.ravel(), jj.ravel(), kk.ravel()
    elem_nodes = np.stack(
        [
            nid(ii, jj, kk), nid(ii + 1, jj, kk), nid(ii + 1, jj + 1, kk), nid(ii, jj + 1, kk),
            nid(ii, jj, kk + 1), nid(ii + 1, jj, kk + 1), nid(ii + 1, jj + 1, kk + 1), nid(ii, jj + 1, kk + 1),
        ],
        axis=1,
    )
    edof = np.empty((n_elems, 24), dtype=np.int64)
    for a in range(8):
        edof[:, 3 * a] = 3 * elem_nodes[:, a]
        edof[:, 3 * a + 1] = 3 * elem_nodes[:, a] + 1
        edof[:, 3 * a + 2] = 3 * elem_nodes[:, a] + 2

    iK = np.repeat(edof, 24, axis=1).ravel()
    jK = np.tile(edof, (1, 24)).ravel()

    # Node coordinates for BCs
    nix, niy, niz = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), np.arange(nz + 1), indexing="ij")
    nix, niy, niz = nix.ravel(), niy.ravel(), niz.ravel()
    nx_coords = nix * (hx / nx)
    ny_coords = niy * (hy / ny)
    nz_coords = niz * (Lz / nz)

    # Boundary conditions: 1/4 symmetry + bottom fixed Z + Load Case 1 (axial compression) & Load Case 2 (diagonal lateral bracing)
    sym_x = np.where(nix == nx)[0]
    sym_y = np.where(niy == ny)[0]
    bot = np.where(niz == 0)[0]
    top_ring = np.where((niz == nz) & (np.hypot(nx_coords - cx, ny_coords - cy) >= r_open))[0]

    fixed = np.unique(
        np.concatenate([3 * sym_x, 3 * sym_y + 1, 3 * bot + 2])
    )
    free_mask = np.ones(n_dof, dtype=bool)
    free_mask[fixed] = False
    free = np.where(free_mask)[0]

    F1 = np.zeros(n_dof, dtype=np.float64)
    F1[3 * top_ring + 2] = -1.0 / max(1, len(top_ring))

    # Load Case 2: small lateral shear stabilization at mid-outer rim to induce triangulated diagonal ribs
    F2 = np.zeros(n_dof, dtype=np.float64)
    mid_outer = np.where((np.abs(nz_coords - 50.0) <= 3.0) & (nx_coords <= 3.0))[0]
    if len(mid_outer) > 0:
        F2[3 * mid_outer] = 0.25 / len(mid_outer)

    rho = np.full((nx, ny, nz), vol_frac_target, dtype=np.float64)
    rho[passive_void] = 1e-3
    rho[passive_solid] = 1.0

    Emin = 1e-4
    comp_history = []
    ke_flat = Ke0.ravel()

    for it in range(n_iters):
        rho_flat = rho.ravel()
        E_elem = Emin + (rho_flat**penal) * (1.0 - Emin)
        sK = (E_elem[:, None] * ke_flat[None, :]).ravel()
        K = sparse.coo_matrix((sK, (iK, jK)), shape=(n_dof, n_dof)).tocsc()
        K_ff = K[free, :][:, free]

        lu = sparse.linalg.splu(K_ff)
        U_mat = lu.solve(np.column_stack([F1[free], F2[free]]))
        U1 = np.zeros(n_dof, dtype=np.float64)
        U1[free] = U_mat[:, 0]
        U2 = np.zeros(n_dof, dtype=np.float64)
        U2[free] = U_mat[:, 1]

        Ue1 = U1[edof]
        ce1 = np.sum((Ue1 @ Ke0) * Ue1, axis=1)
        Ue2 = U2[edof]
        ce2 = np.sum((Ue2 @ Ke0) * Ue2, axis=1)

        c_total = float(np.sum(E_elem * (0.85 * ce1 + 0.15 * ce2)))
        comp_history.append(round(c_total, 4))

        dc = (-penal * (rho_flat ** (penal - 1.0)) * (1.0 - Emin) * (0.85 * ce1 + 0.15 * ce2)).reshape((nx, ny, nz))
        # Gaussian sensitivity filter (ensures printable minimum member thickness!)
        dc_filt = ndimage.gaussian_filter(dc * rho, sigma=filter_radius_elems * 0.65) / np.maximum(1e-4, rho)
        dc_filt[passive_void] = 0.0
        dc_filt[passive_solid] = 0.0

        # Optimality Criteria (OC) update targeting vol_frac_target over active non-void domain
        l1, l2, move = 0.0, 1e6, 0.15
        for _ in range(35):
            lmid = 0.5 * (l1 + l2)
            rho_new = rho.copy()
            cand = np.clip(rho * np.sqrt(np.maximum(1e-12, -dc_filt / lmid)), 1e-3, 1.0)
            rho_new[design_mask] = np.clip(cand[design_mask], np.maximum(1e-3, rho[design_mask] - move), np.minimum(1.0, rho[design_mask] + move))
            rho_new[passive_void] = 1e-3
            rho_new[passive_solid] = 1.0
            if float(np.mean(rho_new)) > vol_frac_target:
                l1 = lmid
            else:
                l2 = lmid
        change = float(np.max(np.abs(rho_new - rho)))
        rho = rho_new
        if it >= 12 and change < 0.015:
            break

    # Mirror 1/4 symmetry density field cleanly into full [0, 100]^3 grid
    rho_full_q = rho
    rho_x = np.concatenate([rho_full_q, rho_full_q[::-1, :, :]], axis=0)
    rho_full = np.concatenate([rho_x, rho_x[:, ::-1, :]], axis=1)
    meta = {
        "grid": [2 * nx, 2 * ny, nz],
        "iterations": it + 1,
        "final_vol_frac": round(float(np.mean(rho_full)), 4),
        "compliance_history": comp_history,
        "opt_time_s": round(time.perf_counter() - t0, 2),
    }
    return rho_full, meta


def build_topo_opt_solids(
    cfg: dict[str, Any],
    vol_frac_target: float = 0.135,
    out_grid_n: int = 81,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None, np.ndarray, dict[str, Any]]:
    """Run SIMP topology optimization and extract smooth watertight STL + stepped plug."""
    rho_full, meta = run_quarter_simp_topology_opt(cfg, vol_frac_target=vol_frac_target)

    # Upsample smooth density field onto out_grid_n^3 grid & threshold at 0.5
    zoom_factors = (out_grid_n / rho_full.shape[0], out_grid_n / rho_full.shape[1], out_grid_n / rho_full.shape[2])
    rho_hi = ndimage.zoom(rho_full, zoom_factors, order=1)
    rho_hi = ndimage.gaussian_filter(rho_hi, sigma=0.75)

    # Adjust threshold to match target volume fraction cleanly
    thresh = float(np.quantile(rho_hi, 1.0 - min(0.95, vol_frac_target * 1.05)))
    thresh = float(np.clip(thresh, 0.28, 0.58))
    sdf = rho_hi - thresh

    # Keep only main connected body
    occ = sdf >= 0.0
    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel())
        sizes[0] = 0
        sdf = np.where(labeled == int(np.argmax(sizes)), sdf, -0.2)

    sdf_closed = sdf.copy()
    sdf_closed[0, :, :] = -0.2; sdf_closed[-1, :, :] = -0.2
    sdf_closed[:, 0, :] = -0.2; sdf_closed[:, -1, :] = -0.2
    sdf_closed[:, :, 0] = -0.2; sdf_closed[:, :, -1] = -0.2

    sp = 100.0 / (out_grid_n - 1)
    grid = pv.ImageData(dimensions=(out_grid_n, out_grid_n, out_grid_n), spacing=(sp, sp, sp), origin=(0.0, 0.0, 0.0))
    grid.point_data["sdf"] = sdf_closed.ravel(order="F")
    surf = grid.contour([0.0], scalars="sdf").triangulate()
    verts = np.asarray(surf.points, dtype=np.float64)
    faces = np.asarray(surf.faces, dtype=np.int64).reshape(-1, 4)[:, 1:4]
    tm = trimesh.Trimesh(vertices=verts, faces=faces, process=True)
    tm.fix_normals()
    m_core = manifold3d.Manifold(
        manifold3d.Mesh(
            vert_properties=np.asarray(tm.vertices, dtype=np.float32),
            tri_verts=np.asarray(tm.faces, dtype=np.uint32),
        )
    )

    plate_parts, plug = build_bearing_plates_and_plug(cfg)
    body = manifold3d.Manifold.batch_boolean([m_core] + plate_parts, manifold3d.OpType.Add)
    body = body ^ manifold3d.Manifold.cube([100.0, 100.0, 100.0], center=False)

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    void = manifold3d.Manifold.sphere(0.5 * float(cav["sphere_diameter_mm"]), 48).translate([cx, cy, cz])
    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening.get("opening_diameter_mm", 51.0))
        void = void + manifold3d.Manifold.cylinder(102.0 - cz, r_open, r_open, 48, center=False).translate([cx, cy, cz])
    body = body - void
    comps = body.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        body = comps[0]

    meta["threshold_used"] = round(thresh, 4)
    return body, plug, sdf, meta


def run_dual_stage_overhang_simp(
    cfg: dict[str, Any],
    vol_frac_target: float = 0.082,
    nx: int = 14,
    ny: int = 14,
    nz: int = 28,
    n_iters: int = 18,
    penal: float = 3.0,
    beta_schedule: tuple[float, ...] = (1.5, 3.0, 5.0),
) -> tuple[np.ndarray, dict[str, Any]]:
    """Overhang-aware Heaviside-projected multi-load 3D SIMP topology optimization (70-100 g target)."""
    t0 = time.perf_counter()
    hx, hy, Lz = 50.0, 50.0, 100.0
    dx = hx / nx
    Ke0 = _hex8_stiffness_matrix(E=1.0, nu=0.35, dx=dx)

    xc = (np.arange(nx) + 0.5) * (hx / nx)
    yc = (np.arange(ny) + 0.5) * (hy / ny)
    zc = (np.arange(nz) + 0.5) * (Lz / nz)
    XC, YC, ZC = np.meshgrid(xc, yc, zc, indexing="ij")

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav = 0.5 * float(cav["sphere_diameter_mm"]) + 0.6
    r_open = 0.5 * float(cfg.get("egg_insertion_opening", {}).get("opening_diameter_mm", 51.0)) + 0.6

    r_sph = np.sqrt((XC - cx) ** 2 + (YC - cy) ** 2 + (ZC - cz) ** 2)
    r_xy = np.hypot(XC - cx, YC - cy)
    passive_void = (r_sph < r_cav) | ((ZC >= cz) & (r_xy < r_open))
    passive_solid = ((ZC <= 2.8) & (r_xy >= 19.0)) | ((ZC >= 97.2) & (r_xy >= r_open))
    design_mask = (~passive_void) & (~passive_solid)

    n_elems = nx * ny * nz
    n_nodes = (nx + 1) * (ny + 1) * (nz + 1)
    n_dof = 3 * n_nodes

    def nid(ix, iy, iz):
        return ix * ((ny + 1) * (nz + 1)) + iy * (nz + 1) + iz

    ii, jj, kk = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    ii, jj, kk = ii.ravel(), jj.ravel(), kk.ravel()
    elem_nodes = np.stack(
        [
            nid(ii, jj, kk), nid(ii + 1, jj, kk), nid(ii + 1, jj + 1, kk), nid(ii, jj + 1, kk),
            nid(ii, jj, kk + 1), nid(ii + 1, jj, kk + 1), nid(ii + 1, jj + 1, kk + 1), nid(ii, jj + 1, kk + 1),
        ],
        axis=1,
    )
    edof = np.empty((n_elems, 24), dtype=np.int64)
    for a in range(8):
        edof[:, 3 * a] = 3 * elem_nodes[:, a]
        edof[:, 3 * a + 1] = 3 * elem_nodes[:, a] + 1
        edof[:, 3 * a + 2] = 3 * elem_nodes[:, a] + 2
    iK = np.repeat(edof, 24, axis=1).ravel()
    jK = np.tile(edof, (1, 24)).ravel()

    nix, niy, niz = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1), np.arange(nz + 1), indexing="ij")
    nix, niy, niz = nix.ravel(), niy.ravel(), niz.ravel()
    nx_c = nix * (hx / nx)
    ny_c = niy * (hy / ny)
    nz_c = niz * (Lz / nz)

    sym_x = np.where(nix == nx)[0]
    sym_y = np.where(niy == ny)[0]
    bot = np.where(niz == 0)[0]
    top_ring = np.where((niz == nz) & (np.hypot(nx_c - cx, ny_c - cy) >= r_open))[0]
    fixed = np.unique(np.concatenate([3 * sym_x, 3 * sym_y + 1, 3 * bot + 2]))
    free = np.where(~np.isin(np.arange(n_dof), fixed))[0]

    F1 = np.zeros(n_dof, dtype=np.float64)
    F1[3 * top_ring + 2] = -1.0 / max(1, len(top_ring))
    F2 = np.zeros(n_dof, dtype=np.float64)
    mid_outer = np.where((np.abs(nz_c - 50.0) <= 3.0) & (nx_c <= 3.5))[0]
    if len(mid_outer) > 0:
        F2[3 * mid_outer] = 0.28 / len(mid_outer)
    # Load case 3: platen corner torsional shear stabilizes off-axis impacts & diagonal ribs
    F3 = np.zeros(n_dof, dtype=np.float64)
    corner_mid = np.where((np.abs(nz_c - 50.0) <= 4.0) & (nx_c <= 5.0) & (ny_c <= 5.0))[0]
    if len(corner_mid) > 0:
        F3[3 * corner_mid] = 0.18 / len(corner_mid)
        F3[3 * corner_mid + 1] = 0.18 / len(corner_mid)

    rho = np.full((nx, ny, nz), vol_frac_target, dtype=np.float64)
    rho[passive_void] = 1e-3
    rho[passive_solid] = 1.0
    Emin = 1e-4
    ke_flat = Ke0.ravel()
    comp_history = []
    iters_per_stage = max(6, n_iters // len(beta_schedule))

    for beta in beta_schedule:
        for _it in range(iters_per_stage):
            # Heaviside smooth binary projection
            rho_p = (math.tanh(0.5 * beta) + np.tanh(beta * (rho - 0.5))) / (2.0 * math.tanh(0.5 * beta))
            # Stricter self-supporting downward overhang regularizer (penalizes unsupported flat roofs)
            sup = np.ones_like(rho_p)
            sup[:, :, 1:] = ndimage.maximum_filter(rho_p[:, :, :-1], size=(3, 3, 1))
            rho_print = np.minimum(rho_p, 0.12 + 0.88 * sup)
            rho_print[passive_void] = 1e-3
            rho_print[passive_solid] = 1.0

            rho_flat = rho_print.ravel()
            E_elem = Emin + (rho_flat**penal) * (1.0 - Emin)
            sK = (E_elem[:, None] * ke_flat[None, :]).ravel()
            K = sparse.coo_matrix((sK, (iK, jK)), shape=(n_dof, n_dof)).tocsc()
            lu = sparse.linalg.splu(K[free, :][:, free])
            rhs = np.column_stack([F1[free], F2[free], F3[free]])
            U_mat = lu.solve(rhs)

            ce_sum = np.zeros(n_elems, dtype=np.float64)
            for col_i, w_i in enumerate((0.76, 0.14, 0.10)):
                U = np.zeros(n_dof, dtype=np.float64)
                U[free] = U_mat[:, col_i]
                Ue = U[edof]
                ce_sum += w_i * np.sum((Ue @ Ke0) * Ue, axis=1)

            comp_history.append(round(float(np.sum(E_elem * ce_sum)), 4))
            dc = (-penal * (rho_flat ** (penal - 1.0)) * (1.0 - Emin) * ce_sum).reshape((nx, ny, nz))
            dc_filt = ndimage.gaussian_filter(dc * rho, sigma=0.95) / np.maximum(1e-4, rho)
            dc_filt[passive_void] = 0.0
            dc_filt[passive_solid] = 0.0

            l1, l2, move = 0.0, 1e6, 0.14
            for _ in range(32):
                lmid = 0.5 * (l1 + l2)
                rho_new = rho.copy()
                cand = np.clip(rho * np.sqrt(np.maximum(1e-12, -dc_filt / lmid)), 1e-3, 1.0)
                rho_new[design_mask] = np.clip(cand[design_mask], np.maximum(1e-3, rho[design_mask] - move), np.minimum(1.0, rho[design_mask] + move))
                rho_new[passive_void] = 1e-3
                rho_new[passive_solid] = 1.0
                if float(np.mean(rho_new)) > vol_frac_target:
                    l1 = lmid
                else:
                    l2 = lmid
            rho = rho_new

    rho_x = np.concatenate([rho, rho[::-1, :, :]], axis=0)
    rho_full = np.concatenate([rho_x, rho_x[:, ::-1, :]], axis=1)
    meta = {
        "grid": [2 * nx, 2 * ny, nz],
        "final_vol_frac": round(float(np.mean(rho_full)), 4),
        "compliance_history": comp_history,
        "opt_time_s": round(time.perf_counter() - t0, 2),
    }
    return rho_full, meta


def build_topo_dual_solids(
    cfg: dict[str, Any],
    vol_frac_target: float = 0.082,
    out_grid_n: int = 91,
    rho_full: np.ndarray | None = None,
    min_layer_fill_ratio: float | None = None,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None, np.ndarray, dict[str, Any]]:
    """Build Prototype 1 overhang-aware SIMP dual-stage topology-optimized cube + plug.

    ``min_layer_fill_ratio`` (Phase 5, opt-in): z-graded threshold. Any horizontal layer whose
    solid fill falls below ``ratio * median interior layer fill`` gets a locally lowered threshold,
    thickening the *existing* features of that layer (same density field / topology) so the
    compressive load path has no necked slice. ``None`` keeps the frozen uniform-threshold behaviour.
    """
    if rho_full is None:
        rho_full, meta = run_dual_stage_overhang_simp(cfg, vol_frac_target=vol_frac_target)
    else:
        meta = {"grid": list(rho_full.shape), "reused_rho": True}
    zoom_f = (out_grid_n / rho_full.shape[0], out_grid_n / rho_full.shape[1], out_grid_n / rho_full.shape[2])
    rho_hi = ndimage.gaussian_filter(ndimage.zoom(rho_full, zoom_f, order=1), sigma=0.72)
    thresh = float(np.clip(np.quantile(rho_hi, 1.0 - min(0.95, vol_frac_target * 1.08)), 0.25, 0.60))
    sdf = rho_hi - thresh
    if min_layer_fill_ratio is not None:
        nzh = rho_hi.shape[2]
        fill = (rho_hi >= thresh).mean(axis=(0, 1))
        k_lo, k_hi = int(0.05 * nzh), int(0.95 * nzh)
        f_target = float(min_layer_fill_ratio) * float(np.median(fill[k_lo:k_hi]))
        t_z = np.full(nzh, thresh)
        for k in range(k_lo, k_hi):
            if fill[k] < f_target:
                t_z[k] = max(0.08, min(thresh, float(np.quantile(rho_hi[:, :, k], 1.0 - f_target))))
        t_z = np.minimum(thresh, ndimage.gaussian_filter1d(t_z, sigma=1.5, mode="nearest"))
        sdf = rho_hi - t_z[None, None, :]
        meta["graded_threshold"] = {"ratio": float(min_layer_fill_ratio), "f_target": round(f_target, 4),
                                    "min_thresh": round(float(t_z.min()), 4), "n_layers_lowered": int((t_z < thresh - 1e-6).sum())}

    occ = sdf >= 0.0
    labeled, n_comp = ndimage.label(occ)
    if n_comp > 1:
        sizes = np.bincount(labeled.ravel()); sizes[0] = 0
        sdf = np.where(labeled == int(np.argmax(sizes)), sdf, -0.2)

    sdf_c = sdf.copy()
    sdf_c[0, :, :] = -0.2; sdf_c[-1, :, :] = -0.2
    sdf_c[:, 0, :] = -0.2; sdf_c[:, -1, :] = -0.2
    sdf_c[:, :, 0] = -0.2; sdf_c[:, :, -1] = -0.2

    sp = 100.0 / (out_grid_n - 1)
    grid = pv.ImageData(dimensions=(out_grid_n, out_grid_n, out_grid_n), spacing=(sp, sp, sp), origin=(0.0, 0.0, 0.0))
    grid.point_data["sdf"] = sdf_c.ravel(order="F")
    surf = grid.contour([0.0], scalars="sdf").triangulate()
    tm = trimesh.Trimesh(vertices=np.asarray(surf.points, dtype=np.float64), faces=np.asarray(surf.faces, dtype=np.int64).reshape(-1, 4)[:, 1:4], process=True)
    tm.fix_normals()
    m_core = manifold3d.Manifold(manifold3d.Mesh(vert_properties=np.asarray(tm.vertices, dtype=np.float32), tri_verts=np.asarray(tm.faces, dtype=np.uint32)))

    plate_parts, plug = build_bearing_plates_and_plug(cfg)
    body = manifold3d.Manifold.batch_boolean([m_core] + plate_parts, manifold3d.OpType.Add)
    body = body ^ manifold3d.Manifold.cube([100.0, 100.0, 100.0], center=False)

    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    void = manifold3d.Manifold.sphere(0.5 * float(cav["sphere_diameter_mm"]), 48).translate([cx, cy, cz])
    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening.get("opening_diameter_mm", 51.0))
        void = void + manifold3d.Manifold.cylinder(102.0 - cz, r_open, r_open, 48, center=False).translate([cx, cy, cz])
    body = body - void
    comps = body.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        body = comps[0]
    meta["threshold_used"] = round(thresh, 4)
    return body, plug, sdf, meta


def build_topo_dual_p2_shell(
    rho_full: np.ndarray,
    cfg: dict[str, Any],
) -> tuple[manifold3d.Manifold, manifold3d.Manifold, Any, dict[str, Any]]:
    """Project P1 SIMP arch density field onto a sparse lightweight (~24-36 g) spherical P2 truss graph."""
    from cad.generative_architectures import _canonical_edge_merge, build_ultralight_serpentine_cradle
    from cad.topology_graphs import _strut_manifold, build_geodesic_icosahedral_freq2

    outer_d = float(cfg.get("cage_outer_size_mm", 216.0))
    half = 0.5 * outer_d
    center = np.array([half, half, half], dtype=np.float64)
    r_cradle = float(cfg.get("p2_inner_cradle_outer_r_mm", 55.0))
    r_outer = float(cfg.get("p2_outer_truncation_r_mm", 0.50 * outer_d))

    pts_out, ed_out = build_geodesic_icosahedral_freq2(center, r_outer)
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    ico = np.array([
        [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
        [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
        [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
    ], dtype=np.float64)
    ico /= np.linalg.norm(ico, axis=1, keepdims=True)

    # Sample P1 SIMP density ridge field along unit radial direction -> size each P2 strut proportionally!
    def _sample_simp_rho(pt: np.ndarray) -> float:
        dvec = pt - center
        rn = max(1e-6, float(np.linalg.norm(dvec)))
        rx = np.clip((50.0 + 40.0 * dvec[0] / rn) / 100.0 * (rho_full.shape[0] - 1), 0.0, rho_full.shape[0] - 1)
        ry = np.clip((50.0 + 40.0 * dvec[1] / rn) / 100.0 * (rho_full.shape[1] - 1), 0.0, rho_full.shape[1] - 1)
        rz = np.clip((50.0 + 40.0 * dvec[2] / rn) / 100.0 * (rho_full.shape[2] - 1), 0.0, rho_full.shape[2] - 1)
        return float(ndimage.map_coordinates(rho_full, [[rx], [ry], [rz]], order=1, mode="nearest")[0])

    d_scale = float(cfg.get("p2_d_outer_mm", 1.45)) / 1.45
    d_in_s = float(cfg.get("p2_d_inner_mm", 1.84)) / 1.84
    p2_hollow = float(cfg.get("p2_hollow_ratio", 0.0))

    nodes: list[np.ndarray] = []
    edges: list[tuple[int, int, float, float]] = []
    out_ids = []
    for p in pts_out:
        nodes.append(p)
        out_ids.append(len(nodes) - 1)
    for u, v in ed_out:
        mid = 0.5 * (pts_out[u] + pts_out[v])
        w_rho = np.clip(_sample_simp_rho(mid), 0.0, 1.0)
        d_e = (1.45 + 0.65 * w_rho) * d_scale
        ro = 0.5 * d_e
        ri = max(0.0, min(ro - 0.52, p2_hollow * ro)) if (p2_hollow > 0.1 and ro >= 0.90) else 0.0
        edges.append((out_ids[u], out_ids[v], ro, ri))

    in_ids = []
    for dvec in ico:
        nodes.append(center + r_cradle * dvec)
        in_ids.append(len(nodes) - 1)
    for i in range(12):
        for j in range(i + 1, 12):
            if float(np.dot(ico[i], ico[j])) > 0.40:
                ro_in = 0.92 * d_in_s
                ri_in = max(0.0, min(ro_in - 0.52, p2_hollow * ro_in)) if (p2_hollow > 0.1 and ro_in >= 0.90) else 0.0
                edges.append((in_ids[i], in_ids[j], ro_in, ri_in))

    pts_out_arr = np.asarray(pts_out)
    for idx_i, dvec in enumerate(ico):
        target = center + r_outer * dvec
        nn = np.argsort(np.sum((pts_out_arr - target[None, :]) ** 2, axis=1))[:3]
        for k_out in nn:
            p0 = nodes[in_ids[idx_i]]
            p1 = nodes[out_ids[int(k_out)]]
            w_rho = np.clip(_sample_simp_rho(0.5 * (p0 + p1)), 0.0, 1.0)
            d_sp = (1.38 + 0.52 * w_rho) * d_scale
            ro_sp = 0.5 * d_sp
            ri_sp = max(0.0, min(ro_sp - 0.52, p2_hollow * ro_sp)) if (p2_hollow > 0.1 and ro_sp >= 0.90) else 0.0
            edges.append((in_ids[idx_i], out_ids[int(k_out)], ro_sp, ri_sp))

    graph = _canonical_edge_merge(nodes, edges, merge_tol_mm=0.55)
    from cad.topology_graphs import _hollow_strut_manifold
    seg = int(cfg.get("p2_strut_segments", 20))
    parts = []
    bore_cutters = []
    ir = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)
    for (u, v), ro, ri in zip(graph.edges, graph.radii, ir):
        if ri > 0.15:
            om, bm = _hollow_strut_manifold(graph.nodes[u], graph.nodes[v], float(ro), float(ri), segments=seg)
            parts.append(om)
            if bm is not None:
                bore_cutters.append(bm)
        else:
            parts.append(_strut_manifold(graph.nodes[u], graph.nodes[v], float(ro), segments=seg))
    node_r = np.zeros(len(graph.nodes), dtype=np.float64)
    for (u, v), ro in zip(graph.edges, graph.radii):
        node_r[u] = max(node_r[u], float(ro))
        node_r[v] = max(node_r[v], float(ro))
    sph_u = manifold3d.Manifold.sphere(1.0, 16)
    for pt, nr in zip(graph.nodes, node_r * 1.06):
        if nr > 0.1:
            parts.append(sph_u.scale([float(nr), float(nr), float(nr)]).translate(pt.tolist()))

    cage = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)
    if bore_cutters:
        cage = cage - manifold3d.Manifold.batch_boolean(bore_cutters, manifold3d.OpType.Add)
    # Clear only the innermost egg zone inside chord midpoints (r_mid ~ 0.8506*r_cradle) so all 30 inner bay struts remain 100% intact!
    r_inner_clear = max(32.0, min(r_cradle - 1.2, 0.835 * r_cradle - 2.0 * d_in_s))
    cage = cage - manifold3d.Manifold.sphere(r_inner_clear, 36).translate(center.tolist())
    comps = cage.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        cage = comps[0]

    tpu_cradle = build_ultralight_serpentine_cradle(
        center=center,
        r_cradle=r_cradle,
        d_arm_mm=float(cfg.get("cradle_arm_d_mm", 1.45)),
        wall_mm=float(cfg.get("cradle_wall_mm", 1.55)),
    )
    stats = {
        "outer_envelope_mm": outer_d,
        "cage_volume_mm3": round(float(cage.volume()), 1),
        "tpu_cradle_volume_mm3": round(float(tpu_cradle.volume()), 1),
        "n_struts": int(len(graph.edges)),
        "effective_crush_stroke_mm": round(r_outer - r_cradle, 1),
    }
    return cage, tpu_cradle, graph, stats
