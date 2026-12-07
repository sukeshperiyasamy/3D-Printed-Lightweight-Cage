"""Non-conventional Generative, Inverse-Buckling, and Torsion-Coupled Cage Architectures (Phase 4).

Provides shared-DNA structural architectures across Prototype 1 (100x100x100 mm compression cube)
and Prototype 2 (ultra-light conformal sacrificial egg-drop exoskeleton + internal cradle):
  - cosine_crumple : Inverse-designed pre-bowed cosine snap-buckling double-arch trusses
  - helical_vortex : Balanced CW + CCW torsion-coupled hollow chiral helical shells
  - aegis_v2       : Sparse pruned Freq-2 geodesic hollow exoskeleton + tapered shock spokes
"""

from __future__ import annotations

import math
from typing import Any
import numpy as np
import manifold3d

from cad.octet_truss import LatticeGraph


def _canonical_edge_merge(
    raw_nodes: list[np.ndarray],
    raw_edges: list[tuple[int, int, float, float]],
    merge_tol_mm: float = 0.55,
    prune_box_z_bounds: tuple[float, float] | None = None,
) -> LatticeGraph:
    """Merge near-coincident vertices, deduplicate edges keeping max outer radius, build LatticeGraph."""
    pts = np.asarray(raw_nodes, dtype=np.float64)
    n = len(pts)
    parent = list(range(n))

    def find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # Spatial grid hashing for O(N) merging
    inv_tol = 1.0 / max(1e-4, merge_tol_mm)
    buckets: dict[tuple[int, int, int], list[int]] = {}
    for i, p in enumerate(pts):
        key = (int(round(p[0] * inv_tol)), int(round(p[1] * inv_tol)), int(round(p[2] * inv_tol)))
        buckets.setdefault(key, []).append(i)

    tol2 = merge_tol_mm * merge_tol_mm
    for key, idxs in buckets.items():
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    nbr = buckets.get((key[0] + dx, key[1] + dy, key[2] + dz))
                    if not nbr:
                        continue
                    for a in idxs:
                        pa = pts[a]
                        for b in nbr:
                            if a < b and float(np.sum((pa - pts[b]) ** 2)) <= tol2:
                                ra, rb = find(a), find(b)
                                if ra != rb:
                                    parent[rb] = ra

    clusters: dict[int, list[int]] = {}
    for i in range(n):
        clusters.setdefault(find(i), []).append(i)

    # Preserve exact boundary platen Z coordinates when averaging clusters
    new_pts: list[np.ndarray] = []
    old_to_new: dict[int, int] = {}
    for rep, members in clusters.items():
        c_pts = pts[members]
        mean_pt = np.mean(c_pts, axis=0)
        if prune_box_z_bounds is not None:
            z0, z1 = prune_box_z_bounds
            if np.any(c_pts[:, 2] <= z0 + 0.05):
                mean_pt[2] = z0
            elif np.any(c_pts[:, 2] >= z1 - 0.05):
                mean_pt[2] = z1
        nid = len(new_pts)
        new_pts.append(mean_pt)
        for m in members:
            old_to_new[m] = nid

    edge_map: dict[tuple[int, int], tuple[float, float]] = {}
    for u, v, ro, ri in raw_edges:
        nu, nv = old_to_new[u], old_to_new[v]
        if nu == nv:
            continue
        key_e = (nu, nv) if nu < nv else (nv, nu)
        prev = edge_map.get(key_e)
        if prev is None or ro > prev[0]:
            edge_map[key_e] = (float(ro), float(ri))

    edges_arr = np.asarray(sorted(edge_map.keys()), dtype=np.int64)
    ro_arr = np.asarray([edge_map[(int(u), int(v))][0] for u, v in edges_arr], dtype=np.float64)
    ri_arr = np.asarray([edge_map[(int(u), int(v))][1] for u, v in edges_arr], dtype=np.float64)
    has_hollow = bool(np.any(ri_arr > 0.10))
    return LatticeGraph(
        nodes=np.asarray(new_pts, dtype=np.float64),
        edges=edges_arr,
        radii=ro_arr,
        node_tags=["gen"] * len(new_pts),
        inner_radii=ri_arr if has_hollow else None,
    )


def _prune_graph_free_ends(
    nodes: list[np.ndarray],
    edges: list[tuple[int, int, float, float]],
    cav_c: np.ndarray,
    r_cav_guard: float,
    r_open_guard: float,
    z_top_cutoff: float,
    is_cube: bool = True,
) -> tuple[list[np.ndarray], list[tuple[int, int, float, float]]]:
    """Keep edges cleanly clear of spherical egg bay and remove degree-1 dangling stubs."""
    pts = np.asarray(nodes, dtype=np.float64)
    kept: list[tuple[int, int, float, float]] = []
    for u, v, ro, ri in edges:
        p0, p1 = pts[u], pts[v]
        mid = 0.5 * (p0 + p1)
        if float(np.linalg.norm(mid - cav_c)) < r_cav_guard:
            continue
        if is_cube and mid[2] >= cav_c[2] - 2.0 and float(math.hypot(mid[0] - cav_c[0], mid[1] - cav_c[1])) < r_open_guard:
            continue
        kept.append((u, v, ro, ri))

    # Iterative degree>=2 pruning except top/bottom platen pins
    for _ in range(4):
        deg = [0] * len(nodes)
        for u, v, _, _ in kept:
            deg[u] += 1
            deg[v] += 1
        next_kept = []
        for u, v, ro, ri in kept:
            if is_cube:
                pin_u = pts[u][2] <= 0.1 or pts[u][2] >= z_top_cutoff - 0.1
                pin_v = pts[v][2] <= 0.1 or pts[v][2] >= z_top_cutoff - 0.1
                if (deg[u] < 2 and not pin_u) or (deg[v] < 2 and not pin_v):
                    continue
            else:
                if deg[u] < 2 or deg[v] < 2:
                    continue
            next_kept.append((u, v, ro, ri))
        if len(next_kept) == len(kept):
            break
        kept = next_kept
    return nodes, kept


def build_generative_p1_graph(cfg: dict[str, Any]) -> LatticeGraph:
    """Build Prototype 1 (100x100x100 mm) non-conventional LatticeGraph preserving shared P2 DNA."""
    from cad.topology_graphs import build_geodesic_icosahedral_freq2

    arch = cfg["architecture"]
    ext = np.array(cfg["external_size_mm"], dtype=np.float64)
    Lx, Ly, Lz = float(ext[0]), float(ext[1]), float(ext[2])
    cav = cfg["egg_cavity"]
    cav_c = np.array(cav["center_mm"], dtype=np.float64)
    r_cav = 0.5 * float(cav["sphere_diameter_mm"])
    r_open = 0.5 * float(cfg.get("egg_insertion_opening", {}).get("opening_diameter_mm", 51.0))

    nodes: list[np.ndarray] = []
    edges: list[tuple[int, int, float, float]] = []

    def add_pt(p: np.ndarray) -> int:
        nodes.append(np.asarray(p, dtype=np.float64))
        return len(nodes) - 1

    hollow_ratio = float(cfg.get("hollow_ratio", 0.45))

    def _ri(d_mm: float) -> float:
        r_o = 0.5 * d_mm
        return r_o * hollow_ratio if (hollow_ratio > 0.15 and d_mm >= 2.2) else 0.0

    # Shared inset boundary keeping outer struts cleanly inside [0, Lx] x [0, Ly]
    d_col = float(cfg.get("d_vert_mm", 3.40))
    inset = 0.5 * d_col + 0.35

    if arch == "cosine_crumple":
        # Paired opposite-phase bowed cosine snap-arches + corner X-bracing + stabilizing rings
        n_mer = int(cfg.get("n_meridians", 12))  # multiple of 4 preserves exact 90-deg / quarter symmetry
        n_seg = int(cfg.get("arch_segments", 6))
        bow_amp = float(cfg.get("bow_amp_p1_mm", 1.25))
        d_arch = float(cfg.get("d_arch_mm", 2.25))
        d_ring = float(cfg.get("d_ring_mm", 1.85))
        r_inner_ring = r_cav + 3.2
        r_outer_ring = min(0.5 * Lx - inset, 45.5)

        ring_levels = [0.0, 0.25 * Lz, 0.50 * Lz, 0.75 * Lz, Lz]
        mer_rings: list[list[int]] = []

        for j, z in enumerate(ring_levels):
            ring_ids: list[int] = []
            # Taper cylinder barrel outward near equator so all arches cleanly wrap cavity
            z_norm = (z - 0.5 * Lz) / (0.5 * Lz)
            r_rad = r_inner_ring + (r_outer_ring - r_inner_ring) * (1.0 - 0.38 * z_norm * z_norm)
            if j in (0, len(ring_levels) - 1):
                r_rad = max(r_open + 3.5, 31.0)
            for m in range(n_mer):
                theta = (2.0 * math.pi * m) / n_mer
                # Clip nicely inside square cube
                x = float(np.clip(cav_c[0] + r_rad * math.cos(theta), inset, Lx - inset))
                y = float(np.clip(cav_c[1] + r_rad * math.sin(theta), inset, Ly - inset))
                ring_ids.append(add_pt(np.array([x, y, z])))
            mer_rings.append(ring_ids)
            for m in range(n_mer):
                edges.append((ring_ids[m], ring_ids[(m + 1) % n_mer], 0.5 * d_ring, 0.0))

        # Pre-bowed sinusoidal meridian spans between adjacent levels (alternating +/- phase cancels net kick!)
        for j in range(len(ring_levels) - 1):
            for m in range(n_mer):
                u = mer_rings[j][m]
                v = mer_rings[j + 1][m]
                p0, p1 = nodes[u], nodes[v]
                phase = 1.0 if ((m + j) % 2 == 0) else -1.0
                radial_xy = np.array([math.cos(2.0 * math.pi * m / n_mer), math.sin(2.0 * math.pi * m / n_mer), 0.0])
                prev_id = u
                for s in range(1, n_seg):
                    t = s / n_seg
                    pt = (1.0 - t) * p0 + t * p1 + (phase * bow_amp * math.sin(math.pi * t)) * radial_xy
                    pt[0] = float(np.clip(pt[0], inset, Lx - inset))
                    pt[1] = float(np.clip(pt[1], inset, Ly - inset))
                    cur_id = add_pt(pt)
                    edges.append((prev_id, cur_id, 0.5 * d_arch, _ri(d_arch)))
                    prev_id = cur_id
                edges.append((prev_id, v, 0.5 * d_arch, _ri(d_arch)))

        # Add 8 perimeter columns (4 corners + 4 mid-edges) X-braced into the arch rings
        perim_xy = [
            (inset, inset), (0.5 * Lx, inset), (Lx - inset, inset), (Lx - inset, 0.5 * Ly),
            (Lx - inset, Ly - inset), (0.5 * Lx, Ly - inset), (inset, Ly - inset), (inset, 0.5 * Ly),
        ]
        perim_tiers: list[list[int]] = []
        for px, py in perim_xy:
            tier = [add_pt(np.array([px, py, z])) for z in ring_levels]
            perim_tiers.append(tier)
            for j in range(len(ring_levels) - 1):
                edges.append((tier[j], tier[j + 1], 0.5 * d_col, _ri(d_col)))
        for idx in range(len(perim_xy)):
            nx_idx = (idx + 1) % len(perim_xy)
            for j in range(len(ring_levels)):
                if j in (0, len(ring_levels) - 1):
                    edges.append((perim_tiers[idx][j], perim_tiers[nx_idx][j], 0.5 * d_ring, 0.0))
                if j < len(ring_levels) - 1:
                    edges.append((perim_tiers[idx][j], perim_tiers[nx_idx][j + 1], 0.5 * 1.75, 0.0))
                    edges.append((perim_tiers[nx_idx][j], perim_tiers[idx][j + 1], 0.5 * 1.75, 0.0))
            # Tie perimeter columns to nearest meridian ring nodes at every tier
            for j, z in enumerate(ring_levels):
                p_col = nodes[perim_tiers[idx][j]]
                best_m = min(mer_rings[j], key=lambda mid: float(np.sum((nodes[mid] - p_col) ** 2)))
                edges.append((perim_tiers[idx][j], best_m, 0.5 * d_ring, 0.0))

    elif arch == "helical_vortex":
        # Balanced CW + CCW counter-wound helical hollow meridian strands + corner columns
        n_helices = int(cfg.get("n_helices", 8))  # 8 CW + 8 CCW = 16 helices around cavity
        twist_rad = math.radians(float(cfg.get("twist_deg_p1", 67.5)))
        n_tiers = 4  # 4 axial pitches -> exact crossing intersections!
        d_helix = float(cfg.get("d_helix_mm", 2.15))
        d_tie = float(cfg.get("d_ring_mm", 1.75))

        r_rad_levels = []
        for kz in range(n_tiers + 1):
            zn = (kz / n_tiers) * 2.0 - 1.0
            # Bow barrel gently around central 58 mm cavity sphere so helices sit at >=32 mm radius
            r_rad = 31.5 + 13.0 * (1.0 - 0.35 * zn * zn)
            if kz in (0, n_tiers):
                r_rad = max(r_open + 3.5, 31.5)
            r_rad_levels.append(r_rad)

        # Create crossing lattice grid at (kz, angular index m) so CW & CCW helices share exact nodes!
        n_ang = 2 * n_helices
        grid_ids: list[list[int]] = []
        for kz in range(n_tiers + 1):
            z = Lz * (kz / n_tiers)
            row: list[int] = []
            # Stagger angular phase by half-step per tier for intersecting X-diamond helices
            phase_off = (math.pi / n_helices) * kz * (twist_rad / (math.pi / 2.0))
            for m in range(n_ang):
                ang = (2.0 * math.pi * m) / n_ang
                r_l = r_rad_levels[kz]
                x = float(np.clip(cav_c[0] + r_l * math.cos(ang), inset, Lx - inset))
                y = float(np.clip(cav_c[1] + r_l * math.sin(ang), inset, Ly - inset))
                row.append(add_pt(np.array([x, y, z])))
            grid_ids.append(row)
            for m in range(n_ang):
                edges.append((row[m], row[(m + 1) % n_ang], 0.5 * d_tie, 0.0))

        step_ang = max(1, int(round((twist_rad / (2.0 * math.pi)) * n_ang / n_tiers)))
        for kz in range(n_tiers):
            for m in range(n_ang):
                # Alternating CW and CCW spiral paths + local chord ties
                edges.append((grid_ids[kz][m], grid_ids[kz + 1][(m + step_ang) % n_ang], 0.5 * d_helix, _ri(d_helix)))
                edges.append((grid_ids[kz][m], grid_ids[kz + 1][(m - step_ang) % n_ang], 0.5 * d_helix, _ri(d_helix)))

        # Perimeter corner + edge columns braced into helix crown nodes
        perim_xy = [
            (inset, inset), (0.5 * Lx, inset), (Lx - inset, inset), (Lx - inset, 0.5 * Ly),
            (Lx - inset, Ly - inset), (0.5 * Lx, Ly - inset), (inset, Ly - inset), (inset, 0.5 * Ly),
        ]
        perim_tiers = []
        for px, py in perim_xy:
            tier = [add_pt(np.array([px, py, Lz * kz / n_tiers])) for kz in range(n_tiers + 1)]
            perim_tiers.append(tier)
            for kz in range(n_tiers):
                edges.append((tier[kz], tier[kz + 1], 0.5 * d_col, _ri(d_col)))
        for idx in range(len(perim_xy)):
            nx_idx = (idx + 1) % len(perim_xy)
            for kz in range(n_tiers + 1):
                if kz in (0, n_tiers):
                    edges.append((perim_tiers[idx][kz], perim_tiers[nx_idx][kz], 0.5 * d_tie, 0.0))
                if kz < n_tiers:
                    edges.append((perim_tiers[idx][kz], perim_tiers[nx_idx][kz + 1], 0.5 * 1.75, 0.0))
                    edges.append((perim_tiers[nx_idx][kz], perim_tiers[idx][kz + 1], 0.5 * 1.75, 0.0))
                p_col = nodes[perim_tiers[idx][kz]]
                best_m = min(grid_ids[kz], key=lambda mid: float(np.sum((nodes[mid] - p_col) ** 2)))
                edges.append((perim_tiers[idx][kz], best_m, 0.5 * d_tie, 0.0))

    elif arch == "aegis_v2":
        # Pruned single geodesic sphere bracing directly into 12 hollow drained perimeter columns -> lighter & stiffer P1!
        d_geo = float(cfg.get("d_geo_mm", 2.25))
        d_brace = float(cfg.get("d_diag_mm", 2.05))
        pts_geo, ed_geo = build_geodesic_icosahedral_freq2(cav_c, radius_mm=float(cfg.get("geo_shell_r_mm", 34.5)))
        g_ids = []
        for p in pts_geo:
            q = p.copy()
            r_xy = math.hypot(q[0] - cav_c[0], q[1] - cav_c[1])
            if q[2] >= cav_c[2] - 1.0 and r_xy < r_open + 3.0:
                ang = math.atan2(q[1] - cav_c[1], q[0] - cav_c[0])
                q[0] = cav_c[0] + (r_open + 3.2) * math.cos(ang)
                q[1] = cav_c[1] + (r_open + 3.2) * math.sin(ang)
            q[0] = float(np.clip(q[0], inset, Lx - inset))
            q[1] = float(np.clip(q[1], inset, Ly - inset))
            q[2] = float(np.clip(q[2], 0.0, Lz))
            g_ids.append(add_pt(q))
        for u, v in ed_geo:
            edges.append((g_ids[u], g_ids[v], 0.5 * d_geo, _ri(d_geo)))

        n_edge_pts = 3
        span_x, span_y = Lx - 2 * inset, Ly - 2 * inset
        ring_xy = (
            [(inset + s * span_x / n_edge_pts, inset) for s in range(n_edge_pts)]
            + [(Lx - inset, inset + s * span_y / n_edge_pts) for s in range(n_edge_pts)]
            + [(Lx - inset - s * span_x / n_edge_pts, Ly - inset) for s in range(n_edge_pts)]
            + [(inset, Ly - inset - s * span_y / n_edge_pts) for s in range(n_edge_pts)]
        )
        n_tiers = 4
        col_tiers: list[list[int]] = []
        for cx_p, cy_p in ring_xy:
            tier = [add_pt(np.array([cx_p, cy_p, Lz * kz / n_tiers])) for kz in range(n_tiers + 1)]
            col_tiers.append(tier)
            for kz in range(n_tiers):
                edges.append((tier[kz], tier[kz + 1], 0.5 * d_col, _ri(d_col)))

        n_c = len(ring_xy)
        all_col = [nid for tier in col_tiers for nid in tier]
        all_col_pts = np.asarray([nodes[nid] for nid in all_col])
        for i in range(n_c):
            ni = (i + 1) % n_c
            for kz in range(n_tiers + 1):
                if kz in (0, n_tiers):
                    edges.append((col_tiers[i][kz], col_tiers[ni][kz], 0.5 * 1.70, 0.0))
                if kz < n_tiers:
                    edges.append((col_tiers[i][kz], col_tiers[ni][kz + 1], 0.5 * d_brace, 0.0))
                    edges.append((col_tiers[ni][kz], col_tiers[i][kz + 1], 0.5 * d_brace, 0.0))
        for gid in g_ids:
            pg = nodes[gid]
            d2 = np.sum((all_col_pts - pg[None, :]) ** 2, axis=1)
            for k_idx in np.argsort(d2)[:2]:
                edges.append((gid, all_col[int(k_idx)], 0.5 * d_brace, 0.0))
        for gid in sorted(g_ids, key=lambda idx: nodes[idx][2])[:8]:
            edges.append((gid, add_pt(np.array([nodes[gid][0], nodes[gid][1], 0.0])), 0.5 * d_geo, _ri(d_geo)))
        for gid in sorted(g_ids, key=lambda idx: -nodes[idx][2])[:8]:
            edges.append((gid, add_pt(np.array([nodes[gid][0], nodes[gid][1], Lz])), 0.5 * d_geo, _ri(d_geo)))
    else:
        raise ValueError(f"Unknown generative P1 architecture: {arch}")

    _, pruned = _prune_graph_free_ends(nodes, edges, cav_c, r_cav + 0.5, r_open + 0.4, Lz, is_cube=True)
    return _canonical_edge_merge(nodes, pruned, merge_tol_mm=0.55, prune_box_z_bounds=(0.0, Lz))


def build_ultralight_serpentine_cradle(
    center: np.ndarray,
    r_cradle: float,
    d_arm_mm: float = 1.65,
    wall_mm: float = 2.0,
) -> manifold3d.Manifold:
    """Build ultralight (~6-7 g) perforated elastomer egg sleeve + 12 bowed icosahedral serpentine spokes."""
    from cad.topology_graphs import _strut_manifold

    # Thin conforming elliptical egg sleeve (~2.0 mm thick, clipped around waist + 3 axial access windows)
    outer_el = manifold3d.Manifold.sphere(1.0, 32).scale([22.5 + wall_mm, 22.5 + wall_mm, 29.0 + wall_mm]).translate(center.tolist())
    inner_el = manifold3d.Manifold.sphere(1.0, 32).scale([22.5, 22.5, 29.0]).translate(center.tolist())
    sleeve = outer_el - inner_el
    # Carve weight-relief vents around equator & polar loading hatch (leaving snug waist collar)
    for axis in ("x", "y", "z"):
        vent = manifold3d.Manifold.cylinder(80.0, 14.5 if axis == "z" else 13.0, 14.5 if axis == "z" else 13.0, 24, center=True)
        if axis == "x":
            vent = vent.rotate([0.0, 90.0, 0.0])
        elif axis == "y":
            vent = vent.rotate([90.0, 0.0, 0.0])
        sleeve = sleeve - vent.translate(center.tolist())

    phi = (1.0 + math.sqrt(5.0)) / 2.0
    ico = np.array([
        [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
        [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
        [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
    ], dtype=np.float64)
    ico /= np.linalg.norm(ico, axis=1, keepdims=True)

    arm_parts: list[manifold3d.Manifold] = [sleeve]
    r_arm = 0.5 * d_arm_mm
    for d in ico:
        # Radial vector adjusted to sit squarely on ellipsoid collar radius ~24 mm
        r_base = 1.0 / math.sqrt((d[0] / 23.5) ** 2 + (d[1] / 23.5) ** 2 + (d[2] / 30.0) ** 2)
        p0 = center + (r_base - 0.5) * d
        p3 = center + (r_cradle + 0.5) * d
        tang = np.cross(d, np.array([0.0, 0.0, 1.0]) if abs(d[2]) < 0.85 else np.array([1.0, 0.0, 0.0]))
        tang /= max(1e-8, float(np.linalg.norm(tang)))
        # S-curve serpentine suspension spoke (absorbs initial shock smoothly without snapping taut!)
        p1 = 0.67 * p0 + 0.33 * p3 + 4.8 * tang
        p2 = 0.33 * p0 + 0.67 * p3 - 4.8 * tang
        arm_parts.append(_strut_manifold(p0, p1, r_arm, segments=8))
        arm_parts.append(_strut_manifold(p1, p2, r_arm, segments=8))
        arm_parts.append(_strut_manifold(p2, p3, r_arm, segments=8))
        # Outer anchor ring pad touching inner geodesic bay hubs
        arm_parts.append(manifold3d.Manifold.sphere(r_arm * 1.35, 8).translate(p3.tolist()))

    cradle = manifold3d.Manifold.batch_boolean(arm_parts, manifold3d.OpType.Add)
    cradle = cradle - inner_el
    comps = cradle.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        cradle = comps[0]
    return cradle


def build_generative_p2_cage(
    cfg: dict[str, Any],
    build_manifold: bool = True,
) -> tuple[manifold3d.Manifold | None, manifold3d.Manifold | None, LatticeGraph, dict[str, Any]]:
    """Build Prototype 2 ultra-light (18-38 g cage + 6-8 g cradle) non-conventional exoskeleton."""
    from cad.topology_graphs import _hollow_strut_manifold, _strut_manifold, build_geodesic_icosahedral_freq2

    arch = cfg["architecture"]
    outer_d = float(cfg.get("cage_outer_size_mm", 190.0))
    half = 0.5 * outer_d
    center = np.array([half, half, half], dtype=np.float64)
    r_cradle = float(cfg.get("p2_inner_cradle_outer_r_mm", 52.0))
    r_outer = float(cfg.get("p2_outer_truncation_r_mm", 0.50 * outer_d))
    hollow_r = float(cfg.get("p2_hollow_ratio", 0.0))

    nodes: list[np.ndarray] = []
    edges: list[tuple[int, int, float, float]] = []

    def add_pt(p: np.ndarray) -> int:
        nodes.append(np.asarray(p, dtype=np.float64))
        return len(nodes) - 1

    def _ri(d: float) -> float:
        return 0.5 * d * hollow_r if (hollow_r > 0.15 and d >= 1.75) else 0.0

    d_in = float(cfg.get("p2_d_inner_mm", 1.15))
    d_out = float(cfg.get("p2_d_outer_mm", 0.95))

    if arch == "cosine_crumple":
        # Ultra-light icosahedral geodesic bay cage + outer inverse cosine snap-arches!
        pts_in, ed_in = build_geodesic_icosahedral_freq2(center, r_cradle + 1.0)
        # Keep sparse outer bucky-sphere rings (12 icosahedral vertices @ r_outer + 30 mid-arch crowns)
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        ico_dirs = np.array([
            [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
            [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
            [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
        ], dtype=np.float64)
        ico_dirs /= np.linalg.norm(ico_dirs, axis=1, keepdims=True)
        ico_edges = []
        for i in range(12):
            for j in range(i + 1, 12):
                if float(np.dot(ico_dirs[i], ico_dirs[j])) > 0.40:
                    ico_edges.append((i, j))

        in_ids = [add_pt(p) for p in pts_in]
        for u, v in ed_in:
            edges.append((in_ids[u], in_ids[v], 0.5 * d_in, _ri(d_in)))

        # Outer icosahedral vertex caps
        out_ico_ids = [add_pt(center + r_outer * d) for d in ico_dirs]
        n_seg = 4
        bow_amp = float(cfg.get("p2_bow_amp_mm", 3.6))

        # Bowed outer geodesic arches (double opposing twin cosine arches on outer icosahedron!)
        for u, v in ico_edges:
            du, dv = ico_dirs[u], ico_dirs[v]
            p0, p1 = center + r_outer * du, center + r_outer * dv
            for sign in (-1.0, 1.0):
                prev = out_ico_ids[u]
                for s in range(1, n_seg):
                    t = s / n_seg
                    dir_s = (1.0 - t) * du + t * dv
                    dir_s /= np.linalg.norm(dir_s)
                    r_arch = r_outer + sign * bow_amp * math.sin(math.pi * t)
                    cur = add_pt(center + r_arch * dir_s)
                    edges.append((prev, cur, 0.5 * d_out, _ri(d_out)))
                    prev = cur
                edges.append((prev, out_ico_ids[v], 0.5 * d_out, _ri(d_out)))

        # Bowed radial crumple spokes from inner geodesic nodes directly to outer 12 icosahedral caps!
        pts_in_arr = np.asarray(pts_in)
        for oi, dvec in enumerate(ico_dirs):
            target_in = center + (r_cradle + 1.0) * dvec
            nn = np.argsort(np.sum((pts_in_arr - target_in[None, :]) ** 2, axis=1))[:3]
            tang = np.cross(dvec, np.array([0.0, 0.0, 1.0]) if abs(dvec[2]) < 0.8 else np.array([1.0, 0.0, 0.0]))
            tang /= max(1e-8, float(np.linalg.norm(tang)))
            for k_idx in nn:
                p_start = nodes[in_ids[int(k_idx)]]
                p_end = nodes[out_ico_ids[oi]]
                mid = 0.5 * (p_start + p_end) + (0.65 * bow_amp) * tang
                mid_id = add_pt(mid)
                edges.append((in_ids[int(k_idx)], mid_id, 0.5 * (0.9 * d_in), 0.0))
                edges.append((mid_id, out_ico_ids[oi], 0.5 * (0.9 * d_in), 0.0))

    elif arch == "helical_vortex":
        # Spherical balanced CW + CCW spiral double dome (concentric polar latitude rings + chiral diagonals)
        n_mer = int(cfg.get("p2_n_meridians", 10))
        lats_deg = [-68.0, -35.0, 0.0, 35.0, 68.0]
        n_seg_shell = 2  # inner + outer shell
        shell_rings: list[list[list[int]]] = []
        for sh_i, rad in enumerate((r_cradle + 1.0, r_outer)):
            d_ring = d_in if sh_i == 0 else d_out
            rings_for_sh: list[list[int]] = []
            for lat_idx, lat in enumerate(lats_deg):
                ph = math.radians(lat)
                row: list[int] = []
                ang_off = (math.pi / n_mer) * (lat_idx % 2)
                for m in range(n_mer):
                    th = 2.0 * math.pi * m / n_mer + ang_off
                    p = center + rad * np.array([math.cos(ph) * math.cos(th), math.cos(ph) * math.sin(th), math.sin(ph)])
                    row.append(add_pt(p))
                rings_for_sh.append(row)
                for m in range(n_mer):
                    edges.append((row[m], row[(m + 1) % n_mer], 0.5 * d_ring, _ri(d_ring)))
            # Polar cap hubs
            n_pole = add_pt(center + np.array([0.0, 0.0, rad]))
            s_pole = add_pt(center + np.array([0.0, 0.0, -rad]))
            for m in range(n_mer):
                edges.append((s_pole, rings_for_sh[0][m], 0.5 * d_ring, _ri(d_ring)))
                edges.append((n_pole, rings_for_sh[-1][m], 0.5 * d_ring, _ri(d_ring)))
            # Chiral helix diagonals between latitude rings
            for li in range(len(lats_deg) - 1):
                for m in range(n_mer):
                    edges.append((rings_for_sh[li][m], rings_for_sh[li + 1][m], 0.5 * d_ring, _ri(d_ring)))
                    edges.append((rings_for_sh[li][m], rings_for_sh[li + 1][(m + 1) % n_mer], 0.5 * d_ring, _ri(d_ring)))
            shell_rings.append(rings_for_sh)

        # Skewed vortex radial spokes linking inner ring node (m) to outer node (m + 1) to induce tangential twist crush!
        for li in range(len(lats_deg)):
            for m in range(n_mer):
                u = shell_rings[0][li][m]
                v = shell_rings[1][li][(m + 1) % n_mer]
                edges.append((u, v, 0.5 * (0.95 * d_out), _ri(0.95 * d_out)))
                if li in (0, 2, 4):
                    v2 = shell_rings[1][li][(m - 1) % n_mer]
                    edges.append((u, v2, 0.5 * (0.85 * d_out), 0.0))

    else:
        # aegis_v2: Sparse Frequency-2 Geodesic Outer Exoskeleton + Octahedral Inner Cradle Bay + Bowed Radial Spokes!
        # Massive mass savings (~22-30g cage instead of 58g!) via eliminating dense inner shell triangles
        pts_out, ed_out = build_geodesic_icosahedral_freq2(center, r_outer)
        out_ids = [add_pt(p) for p in pts_out]
        for u, v in ed_out:
            edges.append((out_ids[u], out_ids[v], 0.5 * d_out, _ri(d_out)))

        # Minimal stiff Frequency-1 icosahedral inner cradle frame (only 12 vertices, 30 struts!)
        phi = (1.0 + math.sqrt(5.0)) / 2.0
        ico = np.array([
            [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
            [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
            [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
        ], dtype=np.float64)
        ico /= np.linalg.norm(ico, axis=1, keepdims=True)
        in_ids = [add_pt(center + r_cradle * d) for d in ico]
        for i in range(12):
            for j in range(i + 1, 12):
                if float(np.dot(ico[i], ico[j])) > 0.40:
                    edges.append((in_ids[i], in_ids[j], 0.5 * d_in, _ri(d_in)))

        # Connect 12 inner hubs via 3 bowed shock spokes each to nearest Freq-2 outer crown triangles (36 spokes total!)
        pts_out_arr = np.asarray(pts_out)
        for idx_i, dvec in enumerate(ico):
            target = center + r_outer * dvec
            nn = np.argsort(np.sum((pts_out_arr - target[None, :]) ** 2, axis=1))[:3]
            tang = np.cross(dvec, np.array([0.0, 0.0, 1.0]) if abs(dvec[2]) < 0.8 else np.array([1.0, 0.0, 0.0]))
            tang /= max(1e-8, float(np.linalg.norm(tang)))
            for k_out in nn:
                p0 = nodes[in_ids[idx_i]]
                p1 = nodes[out_ids[int(k_out)]]
                mid = 0.5 * (p0 + p1) + 1.8 * tang  # tiny deterministic pre-bow avoids sudden Euler snap spike!
                mid_id = add_pt(mid)
                edges.append((in_ids[idx_i], mid_id, 0.5 * (0.95 * d_out), 0.0))
                edges.append((mid_id, out_ids[int(k_out)], 0.5 * (0.95 * d_out), 0.0))

    graph = _canonical_edge_merge(nodes, edges, merge_tol_mm=0.55, prune_box_z_bounds=None)

    if not build_manifold:
        # Calibrated fast volume estimation (exact cylinder/annular sum * overlap factor) for rapid NSGA-II screening
        lens_e = np.linalg.norm(graph.nodes[graph.edges[:, 1]] - graph.nodes[graph.edges[:, 0]], axis=1)
        ri_arr = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(graph.radii)
        v_raw = float(np.sum(math.pi * (graph.radii**2 - ri_arr**2) * lens_e))
        # Calibrated overlap factor ~0.92 + fast cradle ~6700 mm^3 (~6.7 g)
        cradle_wall = float(cfg.get("cradle_wall_mm", 1.55))
        cradle_arm = float(cfg.get("cradle_arm_d_mm", 1.45))
        v_cradle_est = 6700.0 * (cradle_wall / 1.55) * 0.65 + 6700.0 * ((cradle_arm / 1.45) ** 2) * 0.35
        stats = {
            "outer_envelope_mm": outer_d,
            "cage_volume_mm3": round(v_raw * 0.967, 1),
            "tpu_cradle_volume_mm3": round(v_cradle_est, 1),
            "n_struts": int(len(graph.edges)),
            "effective_crush_stroke_mm": round(r_outer - r_cradle, 1),
        }
        return None, None, graph, stats

    seg = int(cfg.get("p2_strut_segments", 24))
    parts: list[manifold3d.Manifold] = []
    bores: list[manifold3d.Manifold] = []
    drain_r = float(cfg.get("hollow_drain_port_r_mm", 0.70))
    for idx_e, (u, v) in enumerate(graph.edges):
        ro = float(graph.radii[idx_e])
        ri = float(graph.inner_radii[idx_e]) if graph.inner_radii is not None else 0.0
        if ri > 0.12:
            om, bm = _hollow_strut_manifold(graph.nodes[u], graph.nodes[v], ro, ri, segments=seg, drain_port_radius=drain_r)
            parts.append(om)
            if bm is not None:
                bores.append(bm)
        else:
            parts.append(_strut_manifold(graph.nodes[u], graph.nodes[v], ro, segments=seg))

    node_r = np.zeros(len(graph.nodes), dtype=np.float64)
    for (u, v), ro in zip(graph.edges, graph.radii):
        node_r[u] = max(node_r[u], float(ro))
        node_r[v] = max(node_r[v], float(ro))
    sph_u = manifold3d.Manifold.sphere(1.0, min(16, seg))
    for pt, nr in zip(graph.nodes, node_r * 1.06):
        if nr > 0.1:
            parts.append(sph_u.scale([float(nr), float(nr), float(nr)]).translate(pt.tolist()))

    cage = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)
    if bores:
        cage = cage - manifold3d.Manifold.batch_boolean(bores, manifold3d.OpType.Add)

    # Clear internal egg cavity strictly inside inner cradle chord midpoints (r_mid ~ 0.8506*r_cradle) so inner ring struts remain 100% intact
    r_inner_clear = max(31.0, min(r_cradle - 1.2, 0.835 * r_cradle - 1.8 * d_in))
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
