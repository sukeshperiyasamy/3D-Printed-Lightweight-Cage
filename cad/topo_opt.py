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
