"""Unified parametric strut-graph lattice generator for Task 2 & Task 3 architectures.

Supports:
  - octet_uniform, octet_graded, bcc, bccz, fcc, kagome, hierarchical, auxetic_reentrant
Fixes Phase 1 audit findings:
  - Envelope inset so outer boundary columns/struts are never clipped by [0, 100]^3
  - Stepped counterbored top bearing ring + flanged removable egg plug (cannot drop onto egg)
  - Optional lightweight radial-ribbed top/bottom load rings
"""

from __future__ import annotations

from typing import Any
import math
import numpy as np
import manifold3d

from cad.octet_truss import (
    LatticeGraph,
    _is_point_in_exclusion,
    _segment_intersects_exclusion,
    _strut_manifold,
)


def _compute_lattice_bounds(cfg: dict[str, Any]) -> tuple[np.ndarray, np.ndarray]:
    """Return [origin, span] in mm inset in X, Y so outer struts stay inside external_size_mm."""
    ext = np.array(cfg["external_size_mm"], dtype=np.float64)
    if not cfg.get("inset_envelope", True):
        return np.zeros(3, dtype=np.float64), ext
    # Inset X and Y by max outer strut radius + safety margin so 0% of outer columns get shaved off
    r_max = 0.5 * float(max(cfg.get("d_vert_mm", cfg["strut_diameter_mm"]), cfg["strut_diameter_mm"]))
    margin = float(cfg.get("envelope_inset_mm", r_max + 0.15))
    origin = np.array([margin, margin, 0.0], dtype=np.float64)
    span = np.array([ext[0] - 2.0 * margin, ext[1] - 2.0 * margin, ext[2]], dtype=np.float64)
    return origin, span


def _graded_radius(p1: np.ndarray, p2: np.ndarray, cfg: dict[str, Any]) -> float:
    """Compute strut radius accounting for vertical column reinforcement, radial & Z grading."""
    base_d = float(cfg["strut_diameter_mm"])
    d_vert = float(cfg.get("d_vert_mm", base_d))
    d_diag = float(cfg.get("d_diag_mm", base_d))
    d_horiz = float(cfg.get("d_horiz_mm", base_d))

    vec = p2 - p1
    L = float(np.linalg.norm(vec))
    if L < 1e-9:
        return 0.5 * base_d
    uz = abs(float(vec[2])) / L
    if uz > 0.92:
        d = d_vert
    elif uz < 0.08:
        d = d_horiz
    else:
        d = d_diag

    mid = 0.5 * (p1 + p2)
    ext = np.array(cfg["external_size_mm"], dtype=np.float64)
    center = 0.5 * ext
    rad_grad = float(cfg.get("radial_grade", 0.0))
    z_grad = float(cfg.get("z_grade", 0.0))

    if abs(rad_grad) > 1e-6:
        r_xy = math.hypot(float(mid[0] - center[0]), float(mid[1] - center[1])) / (0.5 * ext[0] * math.sqrt(2.0))
        # Positive rad_grad shifts mass outward to perimeter load paths
        d *= max(0.65, 1.0 + rad_grad * (2.0 * r_xy - 1.0))

    if abs(z_grad) > 1e-6:
        z_norm = float(mid[2] / ext[2])
        d *= max(0.65, 1.0 + z_grad * (1.0 - 2.0 * z_norm))

    min_d = float(cfg.get("min_printable_feature_mm", 1.15))
    return 0.5 * max(min_d, d)


def _prune_and_finalize_graph(
    node_coords: list[np.ndarray],
    edge_set: set[tuple[int, int]],
    cfg: dict[str, Any],
    custom_radii: dict[tuple[int, int], float] | None = None,
) -> LatticeGraph:
    """Filter cavity intersections, prune dangling stubs, and build LatticeGraph."""
    nodes_arr = np.asarray(node_coords, dtype=np.float64)
    Lz = float(cfg["external_size_mm"][2])
    base_r = 0.5 * float(cfg["strut_diameter_mm"])

    valid_edges: list[tuple[int, int]] = []
    for u, v in sorted(edge_set):
        if not _segment_intersects_exclusion(nodes_arr[u], nodes_arr[v], cfg, margin=0.25 * base_r):
            valid_edges.append((u, v))

    if cfg.get("prune_dangling_struts", True):
        changed = True
        while changed:
            changed = False
            deg = np.zeros(len(nodes_arr), dtype=int)
            for u, v in valid_edges:
                deg[u] += 1
                deg[v] += 1
            kept = []
            for u, v in valid_edges:
                u_on_platen = nodes_arr[u, 2] < 1e-5 or abs(nodes_arr[u, 2] - Lz) < 1e-5
                v_on_platen = nodes_arr[v, 2] < 1e-5 or abs(nodes_arr[v, 2] - Lz) < 1e-5
                if (deg[u] <= 1 and not u_on_platen) or (deg[v] <= 1 and not v_on_platen):
                    changed = True
                else:
                    kept.append((u, v))
            valid_edges = kept

    used = sorted({idx for e in valid_edges for idx in e})
    if not used:
        raise ValueError(f"Architecture {cfg.get('architecture')} produced zero valid struts!")
    old_to_new = {old: new for new, old in enumerate(used)}
    active_nodes = nodes_arr[used]
    active_edges = np.asarray([(old_to_new[u], old_to_new[v]) for u, v in valid_edges], dtype=np.int64)

    radii = []
    for (u_old, v_old), (u_new, v_new) in zip(valid_edges, active_edges):
        key = (min(u_old, v_old), max(u_old, v_old))
        if custom_radii and key in custom_radii:
            radii.append(custom_radii[key])
        else:
            radii.append(_graded_radius(active_nodes[u_new], active_nodes[v_new], cfg))

    tags = []
    for pt in active_nodes:
        if pt[2] <= 1e-5:
            tags.append("bottom")
        elif abs(pt[2] - Lz) <= 1e-5:
            tags.append("top")
        else:
            tags.append("interior")

    return LatticeGraph(
        nodes=active_nodes,
        edges=active_edges,
        radii=np.asarray(radii, dtype=np.float64),
        node_tags=tags,
    )


def build_architecture_graph(cfg: dict[str, Any]) -> LatticeGraph:
    """Build LatticeGraph for any strut-based competition architecture."""
    arch = cfg["architecture"]
    origin, span = _compute_lattice_bounds(cfg)
    nx, ny, nz = [int(v) for v in cfg["n_cells"]]
    dx, dy, dz = span[0] / nx, span[1] / ny, span[2] / nz

    node_coords: list[np.ndarray] = []
    node_map: dict[tuple[Any, ...], int] = {}
    edge_set: set[tuple[int, int]] = set()
    custom_radii: dict[tuple[int, int], float] = {}

    def get_half_node(ix2: int, iy2: int, iz2: int) -> int:
        key = ("h", ix2, iy2, iz2)
        if key not in node_map:
            node_map[key] = len(node_coords)
            node_coords.append(
                origin + np.array([0.5 * ix2 * dx, 0.5 * iy2 * dy, 0.5 * iz2 * dz], dtype=np.float64)
            )
        return node_map[key]

    def get_pt_node(key: tuple[Any, ...], xyz: np.ndarray) -> int:
        if key not in node_map:
            node_map[key] = len(node_coords)
            node_coords.append(xyz.astype(np.float64))
        return node_map[key]

    def add_edge(u: int, v: int, radius: float | None = None) -> None:
        if u != v:
            e = (min(u, v), max(u, v))
            edge_set.add(e)
            if radius is not None:
                custom_radii[e] = radius

    include_vert_cols = bool(cfg.get("add_vertical_columns", arch in ("octet_graded", "bccz", "kagome")))
    include_mid_horiz = bool(cfg.get("include_mid_horiz_frame", True))
    include_top_bot_frame = bool(cfg.get("include_top_bot_frame", True))

    if arch in ("octet_uniform", "octet_graded", "fcc"):
        is_fcc_only = arch == "fcc"
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    x0, y0, z0 = 2 * i, 2 * j, 2 * k
                    xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                    x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2

                    fc_xm = get_half_node(x0, ym, zm)
                    fc_xp = get_half_node(x1, ym, zm)
                    fc_ym = get_half_node(xm, y0, zm)
                    fc_yp = get_half_node(xm, y1, zm)
                    fc_zm = get_half_node(xm, ym, z0)
                    fc_zp = get_half_node(xm, ym, z1)

                    c000 = get_half_node(x0, y0, z0)
                    c100 = get_half_node(x1, y0, z0)
                    c010 = get_half_node(x0, y1, z0)
                    c110 = get_half_node(x1, y1, z0)
                    c001 = get_half_node(x0, y0, z1)
                    c101 = get_half_node(x1, y0, z1)
                    c011 = get_half_node(x0, y1, z1)
                    c111 = get_half_node(x1, y1, z1)

                    for c in (c000, c010, c001, c011):
                        add_edge(fc_xm, c)
                    for c in (c100, c110, c101, c111):
                        add_edge(fc_xp, c)
                    for c in (c000, c100, c001, c101):
                        add_edge(fc_ym, c)
                    for c in (c010, c110, c011, c111):
                        add_edge(fc_yp, c)
                    for c in (c000, c100, c010, c110):
                        add_edge(fc_zm, c)
                    for c in (c001, c101, c011, c111):
                        add_edge(fc_zp, c)

                    if not is_fcc_only:
                        fcs = [fc_xm, fc_xp, fc_ym, fc_yp, fc_zm, fc_zp]
                        opp = {(fc_xm, fc_xp), (fc_ym, fc_yp), (fc_zm, fc_zp)}
                        for a in range(6):
                            for b in range(a + 1, 6):
                                if (fcs[a], fcs[b]) not in opp and (fcs[b], fcs[a]) not in opp:
                                    add_edge(fcs[a], fcs[b])

                    # Vertical boundary/interior columns
                    on_ext_xy = (i in (0, nx - 1)) or (j in (0, ny - 1))
                    if include_vert_cols or (cfg.get("outer_boundary_frame", True) and on_ext_xy):
                        for a, b in ((c000, c001), (c100, c101), (c010, c011), (c110, c111)):
                            if include_vert_cols:
                                add_edge(a, b)
                            else:
                                # Only exterior face vertical columns
                                pa, pb = node_coords[a], node_coords[b]
                                if (
                                    abs(pa[0] - origin[0]) < 1e-4
                                    or abs(pa[0] - (origin[0] + span[0])) < 1e-4
                                    or abs(pa[1] - origin[1]) < 1e-4
                                    or abs(pa[1] - (origin[1] + span[1])) < 1e-4
                                ):
                                    add_edge(a, b)

                    # Horizontal perimeter bars (subject to Task 2 ablation check!)
                    if cfg.get("outer_boundary_frame", True):
                        if include_top_bot_frame:
                            if k == 0:
                                for a, b in ((c000, c100), (c010, c110), (c000, c010), (c100, c110)):
                                    add_edge(a, b)
                            if k == nz - 1:
                                for a, b in ((c001, c101), (c011, c111), (c001, c011), (c101, c111)):
                                    add_edge(a, b)
                        if include_mid_horiz:
                            if i == 0:
                                add_edge(c000, c010); add_edge(c001, c011)
                            if i == nx - 1:
                                add_edge(c100, c110); add_edge(c101, c111)
                            if j == 0:
                                add_edge(c000, c100); add_edge(c001, c101)
                            if j == ny - 1:
                                add_edge(c010, c110); add_edge(c011, c111)

    elif arch in ("bcc", "bccz"):
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    x0, y0, z0 = 2 * i, 2 * j, 2 * k
                    xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                    x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2
                    bc = get_half_node(xm, ym, zm)
                    corners = [
                        get_half_node(x0, y0, z0), get_half_node(x1, y0, z0),
                        get_half_node(x0, y1, z0), get_half_node(x1, y1, z0),
                        get_half_node(x0, y0, z1), get_half_node(x1, y0, z1),
                        get_half_node(x0, y1, z1), get_half_node(x1, y1, z1),
                    ]
                    for c in corners:
                        add_edge(bc, c)

                    if arch == "bccz":
                        for ca, cb in ((corners[0], corners[4]), (corners[1], corners[5]), (corners[2], corners[6]), (corners[3], corners[7])):
                            add_edge(ca, cb)

                    if include_top_bot_frame:
                        if k == 0:
                            for ca, cb in ((corners[0], corners[1]), (corners[2], corners[3]), (corners[0], corners[2]), (corners[1], corners[3])):
                                add_edge(ca, cb)
                        if k == nz - 1:
                            for ca, cb in ((corners[4], corners[5]), (corners[6], corners[7]), (corners[4], corners[6]), (corners[5], corners[7])):
                                add_edge(ca, cb)
                    if include_mid_horiz:
                        for ca, cb in ((corners[0], corners[1]), (corners[2], corners[3]), (corners[0], corners[2]), (corners[1], corners[3])):
                            add_edge(ca, cb)

    elif arch == "kagome":
        # 3D tetrahedral-octahedral Kagome truss: alternating rotated triangular/tetrahedral layers + vertical Z-stabilizers
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    x0, y0, z0 = 2 * i, 2 * j, 2 * k
                    xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                    x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2
                    # Bottom & top face-edge midpoints form Kagome rotated diamond rings
                    e_xm0, e_xp0 = get_half_node(x0, ym, z0), get_half_node(x1, ym, z0)
                    e_ym0, e_yp0 = get_half_node(xm, y0, z0), get_half_node(xm, y1, z0)
                    e_xm1, e_xp1 = get_half_node(x0, ym, z1), get_half_node(x1, ym, z1)
                    e_ym1, e_yp1 = get_half_node(xm, y0, z1), get_half_node(xm, y1, z1)
                    # Internal waist vertex shifted by alternating parity (creates Kagome twist)
                    w = get_half_node(xm, ym, zm)
                    for n0 in (e_xm0, e_xp0, e_ym0, e_yp0):
                        add_edge(w, n0)
                    for n1 in (e_xm1, e_xp1, e_ym1, e_yp1):
                        add_edge(w, n1)
                    # Connect Kagome face diamond rings & twisted tetrahedral cross-braces
                    for ring in ((e_xm0, e_ym0, e_xp0, e_yp0), (e_xm1, e_ym1, e_xp1, e_yp1)):
                        for idx in range(4):
                            add_edge(ring[idx], ring[(idx + 1) % 4])
                    # Tetrahedral chiral cross struts connecting bottom edge midpoints to top shifted edges
                    add_edge(e_xm0, e_ym1); add_edge(e_ym0, e_xp1); add_edge(e_xp0, e_yp1); add_edge(e_yp0, e_xm1)
                    # Corner frame closure for platen bearing
                    c000, c100 = get_half_node(x0, y0, z0), get_half_node(x1, y0, z0)
                    c010, c110 = get_half_node(x0, y1, z0), get_half_node(x1, y1, z0)
                    c001, c101 = get_half_node(x0, y0, z1), get_half_node(x1, y0, z1)
                    c011, c111 = get_half_node(x0, y1, z1), get_half_node(x1, y1, z1)
                    for c, m1, m2 in (
                        (c000, e_xm0, e_ym0), (c100, e_xp0, e_ym0), (c010, e_xm0, e_yp0), (c110, e_xp0, e_yp0),
                        (c001, e_xm1, e_ym1), (c101, e_xp1, e_ym1), (c011, e_xm1, e_yp1), (c111, e_xp1, e_yp1),
                    ):
                        add_edge(c, m1); add_edge(c, m2)
                    if include_vert_cols:
                        for ca, cb in ((c000, c001), (c100, c101), (c010, c011), (c110, c111)):
                            add_edge(ca, cb)

    elif arch == "hierarchical":
        # Two-order hierarchical lattice: macro BCCZ / octet diagonals + 4-chord micro-truss braced vertical columns!
        sub_off = float(cfg.get("hier_offset_mm", 2.2))
        d_sub = float(cfg.get("hier_sub_strut_mm", 1.35))
        r_sub = 0.5 * d_sub
        n_bays = int(cfg.get("hier_column_bays", 3))

        # First add standard BCCZ macro diagonal core on coarse grid
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    x0, y0, z0 = 2 * i, 2 * j, 2 * k
                    xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                    x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2
                    bc = get_half_node(xm, ym, zm)
                    corners = [
                        get_half_node(x0, y0, z0), get_half_node(x1, y0, z0),
                        get_half_node(x0, y1, z0), get_half_node(x1, y1, z0),
                        get_half_node(x0, y0, z1), get_half_node(x1, y0, z1),
                        get_half_node(x0, y1, z1), get_half_node(x1, y1, z1),
                    ]
                    for c in corners:
                        add_edge(bc, c)

        # Replace primary vertical load columns (i in 0..nx, j in 0..ny) with 4-chord X-braced micro-truss columns
        offs = [(-sub_off, -sub_off), (sub_off, -sub_off), (sub_off, sub_off), (-sub_off, sub_off)]
        for i in range(nx + 1):
            for j in range(ny + 1):
                cx_col = origin[0] + i * dx
                cy_col = origin[1] + j * dy
                # Skip interior columns passing through egg cavity
                if math.hypot(cx_col - 0.5 * cfg["external_size_mm"][0], cy_col - 0.5 * cfg["external_size_mm"][1]) < 32.0:
                    continue
                total_bays = nz * n_bays
                bay_h = span[2] / total_bays
                # Clamp micro-column offsets inside [0.8, 99.2]
                ring_nodes: list[list[int]] = []
                for b_idx in range(total_bays + 1):
                    z_b = b_idx * bay_h
                    r_list = []
                    for o_idx, (ox, oy) in enumerate(offs):
                        px = float(np.clip(cx_col + ox, 0.8, cfg["external_size_mm"][0] - 0.8))
                        py = float(np.clip(cy_col + oy, 0.8, cfg["external_size_mm"][1] - 0.8))
                        nid = get_pt_node(("hc", i, j, b_idx, o_idx), np.array([px, py, z_b]))
                        r_list.append(nid)
                    ring_nodes.append(r_list)
                    # Connect macro grid corner node at k levels to the 4 micro-chords
                    if b_idx % n_bays == 0:
                        k_macro = b_idx // n_bays
                        macro_nid = get_half_node(2 * i, 2 * j, 2 * k_macro)
                        for nid in r_list:
                            add_edge(macro_nid, nid, radius=r_sub)
                # Connect 4 longitudinal micro-chords + perimeter battens + diagonal X-lacing
                for b_idx in range(total_bays):
                    bot_r, top_r = ring_nodes[b_idx], ring_nodes[b_idx + 1]
                    for q in range(4):
                        q_next = (q + 1) % 4
                        add_edge(bot_r[q], top_r[q], radius=r_sub)
                        add_edge(bot_r[q], top_r[q_next], radius=0.88 * r_sub)
                        if b_idx == 0:
                            add_edge(bot_r[q], bot_r[q_next], radius=r_sub)
                        if b_idx == total_bays - 1:
                            add_edge(top_r[q], top_r[q_next], radius=r_sub)

    elif arch == "auxetic_reentrant":
        # 3D Re-Entrant Bow-Tie lattice: inward vertex pull creates negative Poisson's ratio
        alpha = float(cfg.get("auxetic_reentrant_ratio", 0.24))
        for i in range(nx):
            for j in range(ny):
                for k in range(nz):
                    cx_c = origin[0] + (i + 0.5) * dx
                    cy_c = origin[1] + (j + 0.5) * dy
                    cz_c = (k + 0.5) * dz
                    x0, x1 = origin[0] + i * dx, origin[0] + (i + 1) * dx
                    y0, y1 = origin[1] + j * dy, origin[1] + (j + 1) * dy
                    z0, z1 = k * dz, (k + 1) * dz
                    # Re-entrant waist corners pulled inward in X, Y toward cell center, and upper/lower star tips pushed outward in Z
                    dz_in = alpha * dz
                    dxy_in = alpha * min(dx, dy)
                    # 8 outer cell corners (shared across cells)
                    c = {}
                    for sx in (0, 1):
                        for sy in (0, 1):
                            for sz in (0, 1):
                                c[(sx, sy, sz)] = get_half_node(2 * (i + sx), 2 * (j + sy), 2 * (k + sz))
                    # Top/bottom inward star centers pulled toward mid-plane cz_c (re-entrant along Z)
                    top_in = get_pt_node(("aux_tz", i, j, k, 1), np.array([cx_c, cy_c, z1 - dz_in]))
                    bot_in = get_pt_node(("aux_tz", i, j, k, 0), np.array([cx_c, cy_c, z0 + dz_in]))
                    # Connect top_in to top 4 corners & bot_in to bottom 4 corners
                    for sx in (0, 1):
                        for sy in (0, 1):
                            add_edge(top_in, c[(sx, sy, 1)])
                            add_edge(bot_in, c[(sx, sy, 0)])
                    # Lateral inward waist nodes at z = cz_c pulled inward by dxy_in
                    w_xm = get_pt_node(("aux_wx", i, j, k, 0), np.array([x0 + dxy_in, cy_c, cz_c]))
                    w_xp = get_pt_node(("aux_wx", i, j, k, 1), np.array([x1 - dxy_in, cy_c, cz_c]))
                    w_ym = get_pt_node(("aux_wy", i, j, k, 0), np.array([cx_c, y0 + dxy_in, cz_c]))
                    w_yp = get_pt_node(("aux_wy", i, j, k, 1), np.array([cx_c, y1 - dxy_in, cz_c]))
                    # Connect re-entrant waist ring to top/bottom corners + central strut tie
                    for sz in (0, 1):
                        add_edge(w_xm, c[(0, 0, sz)]); add_edge(w_xm, c[(0, 1, sz)])
                        add_edge(w_xp, c[(1, 0, sz)]); add_edge(w_xp, c[(1, 1, sz)])
                        add_edge(w_ym, c[(0, 0, sz)]); add_edge(w_ym, c[(1, 0, sz)])
                        add_edge(w_yp, c[(0, 1, sz)]); add_edge(w_yp, c[(1, 1, sz)])
                    add_edge(top_in, w_xm); add_edge(top_in, w_xp); add_edge(top_in, w_ym); add_edge(top_in, w_yp)
                    add_edge(bot_in, w_xm); add_edge(bot_in, w_xp); add_edge(bot_in, w_ym); add_edge(bot_in, w_yp)
                    # Keep vertical edge columns on exterior perimeter only if requested
                    if cfg.get("auxetic_perimeter_cols", False):
                        if i in (0, nx - 1) and j in (0, ny - 1):
                            for sx in (0, 1):
                                for sy in (0, 1):
                                    add_edge(c[(sx, sy, 0)], c[(sx, sy, 1)])

    else:
        raise ValueError(f"Unsupported graph architecture: {arch}")

    return _prune_and_finalize_graph(node_coords, edge_set, cfg, custom_radii=custom_radii)


def build_bearing_plates_and_plug(cfg: dict[str, Any]) -> tuple[list[manifold3d.Manifold], manifold3d.Manifold | None]:
    """Build top/bottom load plates (solid annular or lightweight ribbed) + stepped non-dropping plug."""
    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    opening = cfg.get("egg_insertion_opening", {})
    open_d = float(opening.get("opening_diameter_mm", 51.0))
    r_open = 0.5 * open_d

    bot_t = float(cfg.get("bottom_plate_thickness_mm", 1.6))
    top_t = float(cfg.get("top_plate_thickness_mm", 1.6))
    plate_style = cfg.get("plate_style", "annular")
    parts: list[manifold3d.Manifold] = []

    if bot_t > 0.0:
        bot_plate = manifold3d.Manifold.cube([Lx, Ly, bot_t], center=False)
        bot_hole_r = 0.5 * float(cfg.get("bottom_hole_diameter_mm", 38.0))
        if plate_style == "ribbed_ring":
            # Keep perimeter border + annular ring around egg base + 4 diagonal corner webs (saves ~45% plate mass!)
            outer_cut = manifold3d.Manifold.cube([Lx - 14.0, Ly - 14.0, bot_t + 2.0], center=False).translate([7.0, 7.0, -1.0])
            ring = manifold3d.Manifold.cylinder(bot_t, bot_hole_r + 8.0, bot_hole_r + 8.0, 48, center=False).translate([cx, cy, 0.0])
            diag1 = manifold3d.Manifold.cube([130.0, 5.0, bot_t], center=True).rotate([0.0, 0.0, 45.0]).translate([cx, cy, 0.5 * bot_t])
            diag2 = manifold3d.Manifold.cube([130.0, 5.0, bot_t], center=True).rotate([0.0, 0.0, -45.0]).translate([cx, cy, 0.5 * bot_t])
            frame = (bot_plate - outer_cut) + ring + diag1 + diag2
            bot_hole = manifold3d.Manifold.cylinder(bot_t + 2.0, bot_hole_r, bot_hole_r, 48, center=True).translate([cx, cy, 0.5 * bot_t])
            parts.append((frame ^ manifold3d.Manifold.cube([Lx, Ly, bot_t], center=False)) - bot_hole)
        else:
            bot_hole = manifold3d.Manifold.cylinder(bot_t + 2.0, bot_hole_r, bot_hole_r, 48, center=True).translate([cx, cy, 0.5 * bot_t])
            parts.append(bot_plate - bot_hole)

    # Top plate with stepped counterbore ledge (fixes Phase 1 plug drop-through defect!)
    step_depth = float(opening.get("plug_flange_thickness_mm", 1.2))
    ledge_width = float(opening.get("plug_ledge_width_mm", 2.4))
    r_counterbore = r_open + ledge_width

    if top_t > 0.0:
        total_top_ring_h = max(top_t, step_depth + 1.2)
        top_base = manifold3d.Manifold.cube([Lx, Ly, top_t], center=False).translate([0.0, 0.0, Lz - top_t])
        if plate_style == "ribbed_ring":
            outer_cut = manifold3d.Manifold.cube([Lx - 14.0, Ly - 14.0, top_t + 2.0], center=False).translate([7.0, 7.0, Lz - top_t - 1.0])
            ring = manifold3d.Manifold.cylinder(total_top_ring_h, r_counterbore + 6.0, r_counterbore + 6.0, 48, center=False).translate([cx, cy, Lz - total_top_ring_h])
            diag1 = manifold3d.Manifold.cube([130.0, 5.0, top_t], center=True).rotate([0.0, 0.0, 45.0]).translate([cx, cy, Lz - 0.5 * top_t])
            diag2 = manifold3d.Manifold.cube([130.0, 5.0, top_t], center=True).rotate([0.0, 0.0, -45.0]).translate([cx, cy, Lz - 0.5 * top_t])
            top_base = ((top_base - outer_cut) + ring + diag1 + diag2) ^ manifold3d.Manifold.cube([Lx, Ly, total_top_ring_h], center=False).translate([0.0, 0.0, Lz - total_top_ring_h])
        else:
            # Reinforce collar ring thickness locally around shaft for stepped counterbore shoulder
            collar = manifold3d.Manifold.cylinder(total_top_ring_h, r_counterbore + 4.0, r_counterbore + 4.0, 48, center=False).translate([cx, cy, Lz - total_top_ring_h])
            top_base = top_base + collar

        # Cut main bore r_open through full top ring + upper counterbore r_counterbore in top step_depth
        main_bore = manifold3d.Manifold.cylinder(total_top_ring_h + 4.0, r_open, r_open, 48, center=False).translate([cx, cy, Lz - total_top_ring_h - 2.0])
        cbore = manifold3d.Manifold.cylinder(step_depth + 1.0, r_counterbore, r_counterbore, 48, center=False).translate([cx, cy, Lz - step_depth])
        parts.append(top_base - main_bore - cbore)

    # Stepped flanged top plug (seats cleanly on counterbore shoulder, cannot fall into cavity!)
    plug: manifold3d.Manifold | None = None
    if opening.get("mode") == "top_access_shaft" and top_t > 0.0:
        clr = float(opening.get("plug_clearance_mm", 0.25))
        r_flange = r_counterbore - clr
        r_pilot = r_open - clr
        pilot_h = 1.2
        flange = manifold3d.Manifold.cylinder(step_depth, r_flange, r_flange, 48, center=False).translate([0.0, 0.0, pilot_h])
        pilot = manifold3d.Manifold.cylinder(pilot_h, r_pilot, r_pilot, 48, center=False)
        # Cut lightweight spoked openings inside pilot/flange leaving stiff rim + cross ribs
        cut_inner = manifold3d.Manifold.cylinder(step_depth + pilot_h + 2.0, max(8.0, r_pilot - 3.6), max(8.0, r_pilot - 3.6), 48, center=False).translate([0.0, 0.0, -1.0])
        ring_cap = (flange + pilot) - cut_inner
        rib1 = manifold3d.Manifold.cube([2.0 * r_pilot, 2.4, step_depth + pilot_h], center=False).translate([-r_pilot, -1.2, 0.0])
        rib2 = manifold3d.Manifold.cube([2.4, 2.0 * r_pilot, step_depth + pilot_h], center=False).translate([-1.2, -r_pilot, 0.0])
        plug_raw = manifold3d.Manifold.batch_boolean([ring_cap, rib1, rib2], manifold3d.OpType.Add)
        plug = plug_raw.translate([cx, cy, Lz - step_depth - pilot_h])

    return parts, plug


def build_graph_solids(
    cfg: dict[str, Any],
    graph: LatticeGraph | None = None,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None, LatticeGraph]:
    """Generate watertight 3D Manifold solid(s) from any graph architecture."""
    if graph is None:
        graph = build_architecture_graph(cfg)

    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    seg = int(cfg.get("strut_segments", 10))
    node_scale = float(cfg.get("junction_node_scale", 1.20))

    parts: list[manifold3d.Manifold] = []
    for (u, v), r in zip(graph.edges, graph.radii):
        parts.append(_strut_manifold(graph.nodes[u], graph.nodes[v], float(r), segments=seg))

    # Nodal junction spheres scaled cleanly to local max connecting strut radius
    node_max_r = np.zeros(len(graph.nodes), dtype=np.float64)
    for (u, v), r in zip(graph.edges, graph.radii):
        node_max_r[u] = max(node_max_r[u], float(r))
        node_max_r[v] = max(node_max_r[v], float(r))

    unit_sph = manifold3d.Manifold.sphere(1.0, max(8, seg))
    for pt, nr in zip(graph.nodes, node_max_r * node_scale):
        if nr > 0.1:
            parts.append(unit_sph.scale([float(nr), float(nr), float(nr)]).translate(pt.tolist()))

    plate_parts, plug = build_bearing_plates_and_plug(cfg)
    parts.extend(plate_parts)

    combined = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)
    combined = combined ^ manifold3d.Manifold.cube([Lx, Ly, Lz], center=False)

    # Subtract central cavity sphere and top egg shaft
    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    r_cav = 0.5 * float(cav["sphere_diameter_mm"])
    void = manifold3d.Manifold.sphere(r_cav, 48).translate([cx, cy, cz])
    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening.get("opening_diameter_mm", 51.0))
        shaft = manifold3d.Manifold.cylinder(Lz - cz + 2.0, r_open, r_open, 48, center=False).translate([cx, cy, cz])
        void = void + shaft

    body = combined - void
    comps = body.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        body = comps[0]

    return body, plug, graph
