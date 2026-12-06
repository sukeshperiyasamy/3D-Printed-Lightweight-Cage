"""3D Euler-Bernoulli space-frame static and linear buckling FEA + analytical checks."""

from __future__ import annotations

from typing import Any
import math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve, eigsh

from cad.octet_truss import LatticeGraph


def _beam_local_matrices(
    E: float, G: float, A: float, Iy: float, Iz: float, J: float, L: float, N_axial: float = 0.0
) -> tuple[np.ndarray, np.ndarray]:
    """Return 12x12 local stiffness matrix K and geometric stiffness matrix Kg for 3D beam."""
    k = np.zeros((12, 12), dtype=np.float64)
    ea_l = E * A / L
    gj_l = G * J / L

    # Axial (DOFs 0, 6)
    k[0, 0] = k[6, 6] = ea_l
    k[0, 6] = k[6, 0] = -ea_l

    # Torsion (DOFs 3, 9)
    k[3, 3] = k[9, 9] = gj_l
    k[3, 9] = k[9, 3] = -gj_l

    # Bending about local z (in local x-y plane: v1=1, rz1=5, v2=7, rz2=11)
    c1z = 12.0 * E * Iz / (L**3)
    c2z = 6.0 * E * Iz / (L**2)
    c3z = 4.0 * E * Iz / L
    c4z = 2.0 * E * Iz / L
    idx_z = [1, 5, 7, 11]
    kz = np.array(
        [
            [c1z, c2z, -c1z, c2z],
            [c2z, c3z, -c2z, c4z],
            [-c1z, -c2z, c1z, -c2z],
            [c2z, c4z, -c2z, c3z],
        ],
        dtype=np.float64,
    )
    k[np.ix_(idx_z, idx_z)] += kz

    # Bending about local y (in local x-z plane: w1=2, ry1=4, w2=8, ry2=10)
    # Note sign convention: positive ry rotates +z toward +x, so dw/dx = -theta_y
    c1y = 12.0 * E * Iy / (L**3)
    c2y = 6.0 * E * Iy / (L**2)
    c3y = 4.0 * E * Iy / L
    c4y = 2.0 * E * Iy / L
    idx_y = [2, 4, 8, 10]
    ky = np.array(
        [
            [c1y, -c2y, -c1y, -c2y],
            [-c2y, c3y, c2y, c4y],
            [-c1y, c2y, c1y, c2y],
            [-c2y, c4y, c2y, c3y],
        ],
        dtype=np.float64,
    )
    k[np.ix_(idx_y, idx_y)] += ky

    # Geometric stiffness Kg for axial force N_axial (N_axial < 0 in compression)
    kg = np.zeros((12, 12), dtype=np.float64)
    if abs(N_axial) > 0.0:
        fac = N_axial / L
        g_z = fac * np.array(
            [
                [6.0 / 5.0, L / 10.0, -6.0 / 5.0, L / 10.0],
                [L / 10.0, 2.0 * L * L / 15.0, -L / 10.0, -L * L / 30.0],
                [-6.0 / 5.0, -L / 10.0, 6.0 / 5.0, -L / 10.0],
                [L / 10.0, -L * L / 30.0, -L / 10.0, 2.0 * L * L / 15.0],
            ],
            dtype=np.float64,
        )
        kg[np.ix_(idx_z, idx_z)] += g_z

        g_y = fac * np.array(
            [
                [6.0 / 5.0, -L / 10.0, -6.0 / 5.0, -L / 10.0],
                [-L / 10.0, 2.0 * L * L / 15.0, L / 10.0, -L * L / 30.0],
                [-6.0 / 5.0, L / 10.0, 6.0 / 5.0, L / 10.0],
                [-L / 10.0, -L * L / 30.0, L / 10.0, 2.0 * L * L / 15.0],
            ],
            dtype=np.float64,
        )
        kg[np.ix_(idx_y, idx_y)] += g_y

    return k, kg


def _element_rotation_3x3(p1: np.ndarray, p2: np.ndarray) -> tuple[np.ndarray, float]:
    """Return 3x3 orthogonal rotation matrix R (global->local rows) and length L."""
    d = p2 - p1
    L = float(np.linalg.norm(d))
    ex = d / L
    # Pick reference vector not parallel to ex
    ref = np.array([0.0, 0.0, 1.0]) if abs(ex[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    ey = np.cross(ref, ex)
    ey /= np.linalg.norm(ey)
    ez = np.cross(ex, ey)
    R = np.vstack([ex, ey, ez])  # v_local = R @ v_global
    return R, L


def _transform_12x12(R: np.ndarray) -> np.ndarray:
    T = np.zeros((12, 12), dtype=np.float64)
    for b in range(4):
        T[3 * b : 3 * (b + 1), 3 * b : 3 * (b + 1)] = R
    return T


def _subdivide_graph(graph: LatticeGraph, n_sub: int) -> LatticeGraph:
    """Subdivide each strut into n_sub elements to resolve mid-span buckling modes."""
    if n_sub <= 1:
        return graph
    nodes = list(graph.nodes)
    tags = list(graph.node_tags)
    edges, radii = [], []
    ir_in = graph.inner_radii
    ir_out: list[float] | None = [] if ir_in is not None else None
    for idx_e, ((u, v), r) in enumerate(zip(graph.edges, graph.radii)):
        ri = float(ir_in[idx_e]) if ir_in is not None else 0.0
        prev = int(u)
        for s in range(1, n_sub):
            t = s / n_sub
            pt = (1.0 - t) * graph.nodes[u] + t * graph.nodes[v]
            idx = len(nodes)
            nodes.append(pt)
            tags.append("interior")
            edges.append([prev, idx])
            radii.append(float(r))
            if ir_out is not None:
                ir_out.append(ri)
            prev = idx
        edges.append([prev, int(v)])
        radii.append(float(r))
        if ir_out is not None:
            ir_out.append(ri)
    return LatticeGraph(
        np.asarray(nodes, dtype=np.float64),
        np.asarray(edges, dtype=np.int64),
        np.asarray(radii, dtype=np.float64),
        tags,
        inner_radii=np.asarray(ir_out, dtype=np.float64) if ir_out is not None else None,
    )


def run_beam_compression_fea(
    graph: LatticeGraph,
    E_mpa: float,
    poisson: float,
    sigma_yield_comp_mpa: float,
    sigma_tensile_z_mpa: float,
    cube_size_mm: tuple[float, float, float] = (100.0, 100.0, 100.0),
    applied_disp_mm: float = -1.0,
    platen_friction: str = "frictionless",
    n_buckling_modes: int = 4,
    estimated_mass_g: float | None = None,
    subdivide_per_strut: int = 2,
) -> dict[str, Any]:
    """Run 3D frame static + eigenvalue buckling FEA on lattice graph."""
    orig_nodes = len(graph.nodes)
    orig_edges = len(graph.edges)
    # Audit fix: subdivide each strut into >=2 segments so coupled local-global buckling is resolved
    graph = _subdivide_graph(graph, subdivide_per_strut)
    n_nodes = len(graph.nodes)
    n_edges = len(graph.edges)
    n_dof = 6 * n_nodes
    G_mpa = E_mpa / (2.0 * (1.0 + poisson))
    Lx, Ly, Lz = cube_size_mm

    # Assemble global K
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    elem_data = []

    for e_idx, ((u, v), r) in enumerate(zip(graph.edges, graph.radii)):
        p1, p2 = graph.nodes[u], graph.nodes[v]
        R, L = _element_rotation_3x3(p1, p2)
        T = _transform_12x12(R)
        ri = float(graph.inner_radii[e_idx]) if graph.inner_radii is not None else 0.0
        if ri > 0.1 and ri < r - 0.1:
            A = math.pi * (r * r - ri * ri)
            Iy = Iz = 0.25 * math.pi * (r**4 - ri**4)
        else:
            A = math.pi * r * r
            Iy = Iz = 0.25 * math.pi * (r**4)
        J = 2.0 * Iy
        ke_loc, _ = _beam_local_matrices(E_mpa, G_mpa, A, Iy, Iz, J, L, 0.0)
        ke_glob = T.T @ ke_loc @ T

        dofs = np.array(
            [6 * u + i for i in range(6)] + [6 * v + i for i in range(6)],
            dtype=np.int64,
        )
        rr, cc = np.meshgrid(dofs, dofs, indexing="ij")
        rows.extend(rr.ravel().tolist())
        cols.extend(cc.ravel().tolist())
        vals.extend(ke_glob.ravel().tolist())
        elem_data.append((u, v, r, L, A, Iy, Iz, J, T, ke_loc))

    K_glob = sparse.csc_matrix((vals, (rows, cols)), shape=(n_dof, n_dof))

    # Boundary conditions: bottom nodes z ~ 0, top nodes z ~ Lz
    bot_nodes = [i for i, p in enumerate(graph.nodes) if p[2] <= 1e-4]
    top_nodes = [i for i, p in enumerate(graph.nodes) if abs(p[2] - Lz) <= 1e-4]
    if not bot_nodes or not top_nodes:
        raise ValueError("Lattice graph has no boundary nodes on bottom or top platen.")

    prescribed: dict[int, float] = {}
    if platen_friction == "bonded":
        for i in bot_nodes:
            for d in range(6):
                prescribed[6 * i + d] = 0.0
        for i in top_nodes:
            prescribed[6 * i + 0] = 0.0
            prescribed[6 * i + 1] = 0.0
            prescribed[6 * i + 2] = applied_disp_mm
            prescribed[6 * i + 3] = 0.0
            prescribed[6 * i + 4] = 0.0
            prescribed[6 * i + 5] = 0.0
    else:
        # Frictionless parallel platens: uz constrained on bottom/top + minimal rigid body constraints
        for i in bot_nodes:
            prescribed[6 * i + 2] = 0.0
        for i in top_nodes:
            prescribed[6 * i + 2] = applied_disp_mm
        # Pin one bottom corner in UX, UY, and another bottom node far in X in UY
        b0 = bot_nodes[0]
        prescribed[6 * b0 + 0] = 0.0
        prescribed[6 * b0 + 1] = 0.0
        # Pick bottom node with largest distance in X from b0
        b1 = max(bot_nodes, key=lambda idx: abs(graph.nodes[idx, 0] - graph.nodes[b0, 0]))
        if b1 != b0:
            prescribed[6 * b1 + 1] = 0.0

    fixed_dofs = np.array(sorted(prescribed.keys()), dtype=np.int64)
    free_mask = np.ones(n_dof, dtype=bool)
    free_mask[fixed_dofs] = False
    free_dofs = np.where(free_mask)[0]

    u_fixed = np.array([prescribed[d] for d in fixed_dofs], dtype=np.float64)
    K_ff = K_glob[free_dofs, :][:, free_dofs]
    K_fc = K_glob[free_dofs, :][:, fixed_dofs]
    rhs = -K_fc @ u_fixed

    from scipy.sparse.linalg import splu, eigs
    lu_k = splu(K_ff) if n_buckling_modes > 0 else None
    u_free = lu_k.solve(rhs) if lu_k is not None else spsolve(K_ff, rhs)
    u_vec = np.zeros(n_dof, dtype=np.float64)
    u_vec[free_dofs] = u_free
    u_vec[fixed_dofs] = u_fixed

    # Reaction forces
    f_glob = K_glob @ u_vec
    top_rz = float(np.sum([f_glob[6 * i + 2] for i in top_nodes]))
    bot_rz = float(np.sum([f_glob[6 * i + 2] for i in bot_nodes]))
    applied_load_ref_n = -top_rz  # Downward compressive reaction magnitude

    # Extract element axial forces, bending moments, combined stresses, and Euler margins
    max_comp_stress = 0.0
    max_tens_stress = 0.0
    min_euler_sf_pin = float("inf")
    min_euler_sf_k07 = float("inf")
    axial_forces = np.zeros(n_edges, dtype=np.float64)
    strut_stresses = np.zeros(n_edges, dtype=np.float64)

    g_rows: list[int] = []
    g_cols: list[int] = []
    g_vals: list[float] = []

    for e_idx, (u, v, r, L, A, Iy, Iz, J, T, ke_loc) in enumerate(elem_data):
        dofs = np.array(
            [6 * u + i for i in range(6)] + [6 * v + i for i in range(6)],
            dtype=np.int64,
        )
        u_elem_loc = T @ u_vec[dofs]
        f_elem_loc = ke_loc @ u_elem_loc
        # Local node 1 axial force = f_elem_loc[0]; compression when f_elem_loc[0] > 0 (force pushing inward +x)
        N_axial = -0.5 * (f_elem_loc[0] - f_elem_loc[6])  # < 0 is compression, > 0 is tension
        axial_forces[e_idx] = N_axial

        # Combined max fiber stress at ends: |N|/A + M_max * r / I
        M_y1, M_z1 = f_elem_loc[4], f_elem_loc[5]
        M_y2, M_z2 = f_elem_loc[10], f_elem_loc[11]
        M_max = max(math.hypot(M_y1, M_z1), math.hypot(M_y2, M_z2))
        sigma_ax = N_axial / A
        sigma_bend = M_max * r / Iy
        s_comp = max(0.0, -sigma_ax) + sigma_bend
        s_tens = max(0.0, sigma_ax) + sigma_bend
        strut_stresses[e_idx] = max(s_comp, s_tens)
        max_comp_stress = max(max_comp_stress, s_comp)
        max_tens_stress = max(max_tens_stress, s_tens)

        if N_axial < -1e-9:
            L_unbraced = L * max(1, subdivide_per_strut)
            P_eul_pin = (math.pi**2) * E_mpa * Iy / (L_unbraced**2)
            P_eul_k07 = (math.pi**2) * E_mpa * Iy / ((0.7 * L_unbraced) ** 2)
            min_euler_sf_pin = min(min_euler_sf_pin, P_eul_pin / (-N_axial))
            min_euler_sf_k07 = min(min_euler_sf_k07, P_eul_k07 / (-N_axial))

        _, kg_loc = _beam_local_matrices(E_mpa, G_mpa, A, Iy, Iz, J, L, N_axial)
        kg_glob = T.T @ kg_loc @ T
        rr, cc = np.meshgrid(dofs, dofs, indexing="ij")
        g_rows.extend(rr.ravel().tolist())
        g_cols.extend(cc.ravel().tolist())
        g_vals.extend(kg_glob.ravel().tolist())

    Kg_glob = sparse.csc_matrix((g_vals, (g_rows, g_cols)), shape=(n_dof, n_dof))
    Kg_ff = Kg_glob[free_dofs, :][:, free_dofs]

    # Linear buckling eigenvalue solve: K_ff phi = lambda * (-Kg_ff) phi -> invert: (-Kg_ff) phi = (1/lambda) K_ff phi
    # Solve standard M^-1 (-Kg_ff) via shift-invert or smallest positive eigenvalues
    buckling_factors: list[float] = []
    if n_buckling_modes > 0 and lu_k is not None:
        try:
            neg_Kg = -Kg_ff

            def matvec(x: np.ndarray) -> np.ndarray:
                return lu_k.solve(neg_Kg @ x)

            lin_op = sparse.linalg.LinearOperator(K_ff.shape, matvec=matvec, dtype=np.float64)
            eigvals, _ = eigs(lin_op, k=min(n_buckling_modes + 2, K_ff.shape[0] - 2), which="LR")
            pos_real = sorted([1.0 / ev.real for ev in eigvals if ev.real > 1e-8 and abs(ev.imag) < 1e-5])
            buckling_factors = [round(float(val), 4) for val in pos_real[:n_buckling_modes]]
        except Exception:
            buckling_factors = []

    # Scaling to physical failure estimates from linear reference state
    stiffness_n_per_mm = applied_load_ref_n / abs(applied_disp_mm)
    effective_modulus_mpa = (applied_load_ref_n / (Lx * Ly)) / (abs(applied_disp_mm) / Lz)

    sf_yield_comp = sigma_yield_comp_mpa / max_comp_stress if max_comp_stress > 0 else float("inf")
    sf_tens_z = sigma_tensile_z_mpa / max_tens_stress if max_tens_stress > 0 else float("inf")
    load_at_first_comp_yield_n = applied_load_ref_n * sf_yield_comp
    load_at_first_tens_z_n = applied_load_ref_n * sf_tens_z
    load_at_euler_pin_n = applied_load_ref_n * min_euler_sf_pin if math.isfinite(min_euler_sf_pin) else None
    load_at_euler_k07_n = applied_load_ref_n * min_euler_sf_k07 if math.isfinite(min_euler_sf_k07) else None
    load_at_global_buckle_n = applied_load_ref_n * buckling_factors[0] if buckling_factors else None

    # Cavity deformation check (nodes near central sphere)
    center = np.array([0.5 * Lx, 0.5 * Ly, 0.5 * Lz])
    disp_xyz = u_vec.reshape(n_nodes, 6)[:, :3]
    max_node_disp_mm = float(np.max(np.linalg.norm(disp_xyz, axis=1)))
    radii_from_c = np.linalg.norm(graph.nodes - center, axis=1)
    inner_mask = radii_from_c < 38.0
    if np.any(inner_mask):
        r_before = radii_from_c[inner_mask]
        r_after = np.linalg.norm((graph.nodes[inner_mask] + disp_xyz[inner_mask]) - center, axis=1)
        max_cavity_inward_disp_per_mm_comp = float(np.max(r_before - r_after))
    else:
        max_cavity_inward_disp_per_mm_comp = 0.0

    limiting_loads = [load_at_first_comp_yield_n, load_at_first_tens_z_n]
    if load_at_global_buckle_n is not None:
        limiting_loads.append(load_at_global_buckle_n)
    if load_at_euler_pin_n is not None:
        limiting_loads.append(load_at_euler_pin_n)
    conservative_onset_n = min(limiting_loads)

    result: dict[str, Any] = {
        "solver": "python_3d_euler_bernoulli_frame",
        "platen_friction": platen_friction,
        "n_nodes": orig_nodes,
        "n_elements": orig_edges,
        "n_mesh_nodes": n_nodes,
        "n_mesh_elements": n_edges,
        "subdivide_per_strut": subdivide_per_strut,
        "n_dofs": n_dof,
        "E_mpa": E_mpa,
        "poisson": poisson,
        "applied_disp_mm": applied_disp_mm,
        "ref_reaction_force_n": round(applied_load_ref_n, 3),
        "balance_error_n": round(abs(top_rz + bot_rz), 6),
        "effective_stiffness_n_per_mm": round(stiffness_n_per_mm, 2),
        "effective_modulus_mpa": round(effective_modulus_mpa, 3),
        "ref_max_comp_fiber_stress_mpa": round(max_comp_stress, 3),
        "ref_max_tens_fiber_stress_mpa": round(max_tens_stress, 3),
        "ref_max_node_disp_mm": round(max_node_disp_mm, 4),
        "cavity_inward_intrusion_mm_at_ref_disp": round(max_cavity_inward_disp_per_mm_comp, 4),
        "load_first_comp_yield_n": round(load_at_first_comp_yield_n, 2),
        "load_first_interlayer_tens_n": round(load_at_first_tens_z_n, 2),
        "load_local_euler_pin_k1_n": round(load_at_euler_pin_n, 2) if load_at_euler_pin_n else None,
        "load_local_euler_k07_n": round(load_at_euler_k07_n, 2) if load_at_euler_k07_n else None,
        "global_buckling_multipliers": buckling_factors,
        "load_global_eigen_buckle_n": round(load_at_global_buckle_n, 2) if load_at_global_buckle_n else None,
        "conservative_failure_onset_n": round(conservative_onset_n, 2),
        "conservative_failure_onset_kgf": round(conservative_onset_n / 9.80665, 2),
    }

    if estimated_mass_g and estimated_mass_g > 0:
        result["specific_onset_n_per_g"] = round(conservative_onset_n / estimated_mass_g, 2)
        result["specific_onset_kgf_per_g"] = round((conservative_onset_n / 9.80665) / estimated_mass_g, 3)

    return result
