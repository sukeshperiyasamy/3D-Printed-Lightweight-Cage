"""Parametric octet-truss lattice CAD generator using Manifold3D."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any
import math
import numpy as np
import manifold3d


@dataclass
class LatticeGraph:
    """Topological graph of nodes and struts for geometry and beam FEA."""

    nodes: np.ndarray  # (N, 3) float64 in mm
    edges: np.ndarray  # (M, 2) int64 node indices
    radii: np.ndarray  # (M,) float64 outer strut radii in mm
    node_tags: list[str]
    inner_radii: np.ndarray | None = None  # Optional (M,) inner bore radii in mm for hollow struts


def _rotation_matrix_from_z(direction: np.ndarray) -> np.ndarray:
    """Return 3x3 rotation matrix mapping +Z axis to unit vector `direction`."""
    z = np.array([0.0, 0.0, 1.0], dtype=np.float64)
    u = direction / np.linalg.norm(direction)
    dot = float(np.clip(np.dot(z, u), -1.0, 1.0))
    if dot > 1.0 - 1e-10:
        return np.eye(3, dtype=np.float64)
    if dot < -1.0 + 1e-10:
        return np.diag([1.0, -1.0, -1.0])
    v = np.cross(z, u)
    s = np.linalg.norm(v)
    vx = np.array(
        [
            [0.0, -v[2], v[1]],
            [v[2], 0.0, -v[0]],
            [-v[1], v[0], 0.0],
        ],
        dtype=np.float64,
    )
    return np.eye(3, dtype=np.float64) + vx + (vx @ vx) * ((1.0 - dot) / (s * s))


def _strut_manifold(
    p1: np.ndarray,
    p2: np.ndarray,
    radius: float,
    segments: int = 12,
) -> manifold3d.Manifold:
    """Create a watertight cylinder along p1->p2 with slight overlap for clean CSG."""
    vec = p2 - p1
    length = float(np.linalg.norm(vec))
    if length < 1e-6:
        return manifold3d.Manifold()
    # Slight length extension embeds strut into nodal sphere so union has no zero-thickness seams
    cyl = manifold3d.Manifold.cylinder(length + 0.35 * radius, radius, radius, segments, center=True)
    rot = _rotation_matrix_from_z(vec)
    mid = 0.5 * (p1 + p2)
    mat = np.zeros((3, 4), dtype=np.float64)
    mat[:, :3] = rot
    mat[:, 3] = mid
    return cyl.transform(mat.tolist())


def _hollow_strut_manifold(
    p1: np.ndarray,
    p2: np.ndarray,
    r_outer: float,
    r_inner: float,
    segments: int = 12,
    drain_port_radius: float = 0.0,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None]:
    """Create hollow annular strut outer shell and inner bore cutter (keeping nodal ends solid).

    Returns (outer_cyl, bore_cutter). Caller batch-unions outer shells first, then subtracts bore cutters
    so adjacent struts never leak into nodal joints, while optional transverse drain ports vent SLS/MJF powder.
    """
    vec = p2 - p1
    length = float(np.linalg.norm(vec))
    outer = _strut_manifold(p1, p2, r_outer, segments=segments)
    if r_inner <= 0.15 or length <= 2.2 * r_outer:
        return outer, None
    rot = _rotation_matrix_from_z(vec)
    mid = 0.5 * (p1 + p2)
    mat = np.zeros((3, 4), dtype=np.float64)
    mat[:, :3] = rot
    mat[:, 3] = mid
    # Keep solid nodal plug caps (~0.75 * r_outer each end) for joint fracture resistance
    bore_len = max(0.5, length - 1.5 * r_outer)
    bore = manifold3d.Manifold.cylinder(bore_len, r_inner, r_inner, max(8, segments - 2), center=True).transform(mat.tolist())
    if drain_port_radius > 0.25 and r_outer > r_inner + 0.3:
        # Transverse radial breather hole near mid-span allowing powder drainage to atmosphere
        port = manifold3d.Manifold.cylinder(2.4 * r_outer, drain_port_radius, drain_port_radius, 8, center=True)
        port_rot = port.rotate([90.0, 0.0, 0.0]).transform(mat.tolist())
        bore = bore + port_rot
    return outer, bore


def _is_point_in_exclusion(pt: np.ndarray, cfg: dict[str, Any], margin: float = 0.0) -> bool:
    """Check whether point lies inside central egg cavity or top access shaft."""
    cav = cfg["egg_cavity"]
    center = np.array(cav["center_mm"], dtype=np.float64)
    r_cav = 0.5 * float(cav["sphere_diameter_mm"]) + margin
    if float(np.linalg.norm(pt - center)) < r_cav:
        return True

    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening["opening_diameter_mm"]) + margin
        r_xy = math.hypot(float(pt[0] - center[0]), float(pt[1] - center[1]))
        if pt[2] >= center[2] - 1e-6 and r_xy < r_open:
            return True
    return False


def _segment_intersects_exclusion(
    p1: np.ndarray,
    p2: np.ndarray,
    cfg: dict[str, Any],
    margin: float = 0.0,
    n_samples: int = 9,
) -> bool:
    """Sample along segment p1->p2 to detect intersection with cavity or shaft."""
    for t in np.linspace(0.0, 1.0, n_samples):
        pt = (1.0 - t) * p1 + t * p2
        if _is_point_in_exclusion(pt, cfg, margin=margin):
            return True
    return False


def _strut_radius_at(mid: np.ndarray, cfg: dict[str, Any]) -> float:
    """Compute strut radius (uniform or graded distribution)."""
    base_r = 0.5 * float(cfg["strut_diameter_mm"])
    dist_mode = cfg.get("gradient_distribution", "uniform")
    if dist_mode == "uniform":
        return base_r
    size = np.array(cfg["external_size_mm"], dtype=np.float64)
    center = 0.5 * size
    if dist_mode == "radial_shell":
        # Thicker near outer boundary, lighter near cavity
        r_norm = float(np.linalg.norm((mid - center) / (0.5 * size)))
        scale = float(np.clip(0.85 + 0.30 * r_norm, 0.75, 1.25))
        return base_r * scale
    if dist_mode == "vertical_z":
        z_norm = float(mid[2] / size[2])
        scale = float(np.clip(1.15 - 0.30 * z_norm, 0.80, 1.25))
        return base_r * scale
    return base_r


def build_octet_graph(cfg: dict[str, Any]) -> LatticeGraph:
    """Construct deduplicated node/edge graph for an octet-truss cube with egg cavity."""
    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    nx, ny, nz = [int(v) for v in cfg["n_cells"]]
    dx, dy, dz = Lx / nx, Ly / ny, Lz / nz

    node_coords: list[np.ndarray] = []
    node_map: dict[tuple[int, int, int], int] = {}

    def get_node(ix2: int, iy2: int, iz2: int) -> int:
        # Integer half-grid coordinates (step = 0.5 * cell)
        key = (ix2, iy2, iz2)
        if key not in node_map:
            node_map[key] = len(node_coords)
            node_coords.append(
                np.array([0.5 * ix2 * dx, 0.5 * iy2 * dy, 0.5 * iz2 * dz], dtype=np.float64)
            )
        return node_map[key]

    edge_set: set[tuple[int, int]] = set()

    def add_edge(u: int, v: int) -> None:
        if u != v:
            edge_set.add((min(u, v), max(u, v)))

    # Standard octet-truss connectivity per unit cell
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                x0, y0, z0 = 2 * i, 2 * j, 2 * k
                xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2

                # 6 face centers
                fc_xm = get_node(x0, ym, zm)
                fc_xp = get_node(x1, ym, zm)
                fc_ym = get_node(xm, y0, zm)
                fc_yp = get_node(xm, y1, zm)
                fc_zm = get_node(xm, ym, z0)
                fc_zp = get_node(xm, ym, z1)

                # 8 cell corners
                c000 = get_node(x0, y0, z0)
                c100 = get_node(x1, y0, z0)
                c010 = get_node(x0, y1, z0)
                c110 = get_node(x1, y1, z0)
                c001 = get_node(x0, y0, z1)
                c101 = get_node(x1, y0, z1)
                c011 = get_node(x0, y1, z1)
                c111 = get_node(x1, y1, z1)

                # Face-center to 4 corners on each face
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

                # 12 internal octahedral struts connecting adjacent face centers
                face_centers = [fc_xm, fc_xp, fc_ym, fc_yp, fc_zm, fc_zp]
                opposite_pairs = {(fc_xm, fc_xp), (fc_ym, fc_yp), (fc_zm, fc_zp)}
                for a_idx in range(len(face_centers)):
                    for b_idx in range(a_idx + 1, len(face_centers)):
                        fa, fb = face_centers[a_idx], face_centers[b_idx]
                        if (fa, fb) not in opposite_pairs and (fb, fa) not in opposite_pairs:
                            add_edge(fa, fb)

                # Optional outer boundary frame struts on cube exterior faces
                if cfg.get("outer_boundary_frame", True):
                    # Vertical corner/edge columns on exterior boundary faces
                    on_x_bound = (i == 0) or (i == nx - 1)
                    on_y_bound = (j == 0) or (j == ny - 1)
                    on_z_bound = (k == 0) or (k == nz - 1)
                    if i == 0:
                        for c_a, c_b in ((c000, c001), (c010, c011), (c000, c010), (c001, c011)):
                            add_edge(c_a, c_b)
                    if i == nx - 1:
                        for c_a, c_b in ((c100, c101), (c110, c111), (c100, c110), (c101, c111)):
                            add_edge(c_a, c_b)
                    if j == 0:
                        for c_a, c_b in ((c000, c001), (c100, c101), (c000, c100), (c001, c101)):
                            add_edge(c_a, c_b)
                    if j == ny - 1:
                        for c_a, c_b in ((c010, c011), (c110, c111), (c010, c110), (c011, c111)):
                            add_edge(c_a, c_b)
                    if k == 0 and (on_x_bound or on_y_bound or on_z_bound):
                        for c_a, c_b in ((c000, c100), (c010, c110), (c000, c010), (c100, c110)):
                            add_edge(c_a, c_b)
                    if k == nz - 1 and (on_x_bound or on_y_bound or on_z_bound):
                        for c_a, c_b in ((c001, c101), (c011, c111), (c001, c011), (c101, c111)):
                            add_edge(c_a, c_b)

    nodes_arr = np.asarray(node_coords, dtype=np.float64)
    base_r = 0.5 * float(cfg["strut_diameter_mm"])

    # Filter struts intersecting central spherical cavity or top access shaft
    valid_edges: list[tuple[int, int]] = []
    for u, v in sorted(edge_set):
        if not _segment_intersects_exclusion(nodes_arr[u], nodes_arr[v], cfg, margin=0.25 * base_r):
            valid_edges.append((u, v))

    # Iteratively prune dangling degree-1 stubs so every strut transfers load cleanly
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
                # Never leave an unsupported node with degree 1 (unless directly on Z=0 or Z=Lz platen)
                u_on_platen = nodes_arr[u, 2] < 1e-6 or abs(nodes_arr[u, 2] - Lz) < 1e-6
                v_on_platen = nodes_arr[v, 2] < 1e-6 or abs(nodes_arr[v, 2] - Lz) < 1e-6
                if (deg[u] <= 1 and not u_on_platen) or (deg[v] <= 1 and not v_on_platen):
                    changed = True
                else:
                    kept.append((u, v))
            valid_edges = kept

    # Re-index only active nodes
    used_nodes = sorted({idx for e in valid_edges for idx in e})
    old_to_new = {old: new for new, old in enumerate(used_nodes)}
    active_nodes = nodes_arr[used_nodes]
    active_edges = np.asarray([(old_to_new[u], old_to_new[v]) for u, v in valid_edges], dtype=np.int64)
    radii = np.asarray(
        [_strut_radius_at(0.5 * (active_nodes[u] + active_nodes[v]), cfg) for u, v in active_edges],
        dtype=np.float64,
    )

    tags = []
    for pt in active_nodes:
        if pt[2] < 1e-6:
            tags.append("bottom")
        elif abs(pt[2] - Lz) < 1e-6:
            tags.append("top")
        else:
            tags.append("interior")

    return LatticeGraph(nodes=active_nodes, edges=active_edges, radii=radii, node_tags=tags)


def build_octet_solids(
    cfg: dict[str, Any],
    graph: LatticeGraph | None = None,
) -> tuple[manifold3d.Manifold, manifold3d.Manifold | None, LatticeGraph]:
    """Generate watertight 3D Manifold solid(s) for the octet-truss cube and optional top plug."""
    if graph is None:
        graph = build_octet_graph(cfg)

    Lx, Ly, Lz = [float(v) for v in cfg["external_size_mm"]]
    seg = int(cfg.get("strut_segments", 12))
    node_scale = float(cfg.get("junction_node_scale", 1.18))
    base_r = 0.5 * float(cfg["strut_diameter_mm"])

    parts: list[manifold3d.Manifold] = []

    # Strut cylinders
    for (u, v), r in zip(graph.edges, graph.radii):
        parts.append(_strut_manifold(graph.nodes[u], graph.nodes[v], float(r), segments=seg))

    # Nodal reinforcement spheres (smooths intersections & eliminates non-manifold edge pinches)
    node_r = base_r * node_scale
    sph_proto = manifold3d.Manifold.sphere(node_r, max(8, seg))
    for pt in graph.nodes:
        parts.append(sph_proto.translate(pt.tolist()))

    # Bottom and top load-distributing annular plates
    bot_t = float(cfg.get("bottom_plate_thickness_mm", 0.0))
    top_t = float(cfg.get("top_plate_thickness_mm", 0.0))
    cav = cfg["egg_cavity"]
    cx, cy, cz = [float(v) for v in cav["center_mm"]]
    hole_d = float(cfg.get("plate_inner_hole_diameter_mm", 52.0))

    if bot_t > 0.0:
        bot_plate = manifold3d.Manifold.cube([Lx, Ly, bot_t], center=False)
        bot_hole_r = 0.5 * min(38.0, hole_d)
        bot_hole = manifold3d.Manifold.cylinder(bot_t + 2.0, bot_hole_r, bot_hole_r, 48, center=True).translate(
            [cx, cy, 0.5 * bot_t]
        )
        parts.append(bot_plate - bot_hole)

    if top_t > 0.0:
        top_plate = manifold3d.Manifold.cube([Lx, Ly, top_t], center=False).translate([0.0, 0.0, Lz - top_t])
        top_hole_r = 0.5 * hole_d
        top_hole = manifold3d.Manifold.cylinder(top_t + 2.0, top_hole_r, top_hole_r, 48, center=True).translate(
            [cx, cy, Lz - 0.5 * top_t]
        )
        parts.append(top_plate - top_hole)

    # Balanced binary tree union in C++
    combined = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)

    # Trim strictly to external envelope [0, Lx] x [0, Ly] x [0, Lz]
    envelope = manifold3d.Manifold.cube([Lx, Ly, Lz], center=False)
    combined = combined ^ envelope

    # Subtract exact central cavity sphere & optional top shaft to guarantee clearance
    r_cav = 0.5 * float(cav["sphere_diameter_mm"])
    void = manifold3d.Manifold.sphere(r_cav, 48).translate([cx, cy, cz])
    opening = cfg.get("egg_insertion_opening", {})
    if opening.get("mode") == "top_access_shaft":
        r_open = 0.5 * float(opening["opening_diameter_mm"])
        shaft_h = Lz - cz + 2.0
        shaft = manifold3d.Manifold.cylinder(shaft_h, r_open, r_open, 48, center=False).translate([cx, cy, cz])
        void = void + shaft

    body = combined - void

    # Keep largest connected component if boolean clipping left tiny floating corner slivers
    comps = body.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        body = comps[0]

    # Optional removable top plug to restore full top bearing area after egg insertion
    plug: manifold3d.Manifold | None = None
    if opening.get("mode") == "top_access_shaft" and top_t > 0.0:
        clearance = float(opening.get("plug_clearance_mm", 0.25))
        r_plug = 0.5 * float(opening["opening_diameter_mm"]) - clearance
        lip_h = max(top_t, 2.0)
        # Lightweight spoked ring cap seated at top plane
        outer_ring = manifold3d.Manifold.cylinder(lip_h, r_plug, r_plug, 48, center=False)
        inner_cut = manifold3d.Manifold.cylinder(lip_h + 2.0, max(10.0, r_plug - 5.0), max(10.0, r_plug - 5.0), 48, center=False).translate([0.0, 0.0, -1.0])
        ring = outer_ring - inner_cut
        rib1 = manifold3d.Manifold.cube([2.0 * r_plug, 2.4, lip_h], center=False).translate([-r_plug, -1.2, 0.0])
        rib2 = manifold3d.Manifold.cube([2.4, 2.0 * r_plug, lip_h], center=False).translate([-1.2, -r_plug, 0.0])
        plug = manifold3d.Manifold.batch_boolean([ring, rib1, rib2], manifold3d.OpType.Add)
        plug = (plug ^ manifold3d.Manifold.cylinder(lip_h, r_plug, r_plug, 48, center=False)).translate(
            [cx, cy, Lz - lip_h]
        )

    return body, plug, graph
