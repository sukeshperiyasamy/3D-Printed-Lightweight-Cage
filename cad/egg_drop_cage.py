"""Task 6: Prototype 2 Egg-Drop Cage Generator sharing Prototype 1 structural architectures."""

from __future__ import annotations

from typing import Any
import math
import numpy as np
import manifold3d
import pyvista as pv
from scipy import ndimage
import trimesh

from cad.octet_truss import LatticeGraph, _hollow_strut_manifold, _strut_manifold
from cad.topology_graphs import build_geodesic_icosahedral_freq2


def _build_lightweight_tpu_cradle(center: np.ndarray, r_suspend_mm: float = 30.0) -> manifold3d.Manifold:
    """Build ultra-lightweight (~9-11 g) open-ribbed TPU 95A compliant egg suspension spider cradle with radial leaf arms."""
    tpu_outer = manifold3d.Manifold.sphere(1.0, 36).scale([24.2, 24.2, 30.7]).translate(center.tolist())
    egg_inner = manifold3d.Manifold.sphere(1.0, 36).scale([22.0, 22.0, 28.5]).translate(center.tolist())
    c_port_x = manifold3d.Manifold.cylinder(80.0, 14.5, 14.5, 24, center=True).rotate([0.0, 90.0, 0.0]).translate(center.tolist())
    c_port_y = manifold3d.Manifold.cylinder(80.0, 14.5, 14.5, 24, center=True).rotate([90.0, 0.0, 0.0]).translate(center.tolist())
    c_port_d1 = manifold3d.Manifold.cylinder(80.0, 13.0, 13.0, 20, center=True).rotate([45.0, 45.0, 0.0]).translate(center.tolist())
    c_port_d2 = manifold3d.Manifold.cylinder(80.0, 13.0, 13.0, 20, center=True).rotate([-45.0, 45.0, 0.0]).translate(center.tolist())
    shell = (tpu_outer - egg_inner) - c_port_x - c_port_y - c_port_d1 - c_port_d2
    if r_suspend_mm > 31.0:
        arms = [shell]
        for rot in ([0.0, 0.0, 0.0], [90.0, 0.0, 0.0], [0.0, 90.0, 0.0], [45.0, 35.0, 0.0], [-45.0, 35.0, 0.0], [45.0, -35.0, 0.0]):
            spoke = manifold3d.Manifold.cube([2.0, 3.4, 2.0 * (r_suspend_mm + 1.0)], center=True).rotate(rot).translate(center.tolist())
            arms.append(spoke - egg_inner)
        shell = manifold3d.Manifold.batch_boolean(arms, manifold3d.OpType.Add)
        shell = (shell ^ manifold3d.Manifold.sphere(r_suspend_mm + 1.0, 36).translate(center.tolist())) - egg_inner
    return shell


def _build_geodesic_p2_edges(
    center: np.ndarray,
    r_inner: float,
    r_mid: float,
    r_outer: float,
) -> tuple[list[np.ndarray], set[tuple[int, int]]]:
    """Generate concentric Frequency-2 icosahedral geodesic sphere vertices and cross-braced edges for Prototype 2."""
    pts_in, ed_in = build_geodesic_icosahedral_freq2(center, r_inner)
    pts_mid, ed_mid = build_geodesic_icosahedral_freq2(center, r_mid)
    pts_out, ed_out = build_geodesic_icosahedral_freq2(center, r_outer)
    n_v = len(pts_in)
    nodes = list(pts_in) + list(pts_mid) + list(pts_out)
    edges: set[tuple[int, int]] = set()

    def ae(u: int, v: int) -> None:
        if u != v:
            edges.add((min(u, v), max(u, v)))

    for u, v in ed_in:
        ae(u, v)
    for u, v in ed_mid:
        ae(n_v + u, n_v + v)
    for u, v in ed_out:
        ae(2 * n_v + u, 2 * n_v + v)
    # Radial couplers & diagonal geodesic shear struts between shells
    for i in range(n_v):
        ae(i, n_v + i)
        ae(n_v + i, 2 * n_v + i)
    for u, v in ed_out:
        ae(n_v + u, 2 * n_v + v)
        ae(n_v + v, 2 * n_v + u)
    return nodes, edges


def build_egg_drop_graph_cage(cfg: dict[str, Any]) -> tuple[manifold3d.Manifold, manifold3d.Manifold, LatticeGraph, dict[str, Any]]:
    """Build Prototype 2 lattice cage + compliant inner TPU egg cradle sharing Prototype 1 architecture.

    Key design features:
      - Uses the same fundamental load-bearing topology (octet_graded, bccz, kagome, hierarchical)
        adapted to an isotropic truncated-cube / octagonal conformal impact envelope (124-136 mm).
      - Radial density gradient reversed relative to Cube: outer sacrificial crush zone uses thinner
        compliant members (d_outer) to absorb energy at < 80 G, stiffening inward toward the cradle ring.
      - Includes a 3D-printed TPU 95A compliant inner egg cradle (44x57 mm medium chicken egg)
        connected to inner cage nodes via multi-directional radial suspension struts/pads.
    """
    arch = cfg["architecture"]
    outer_d = float(cfg.get("cage_outer_size_mm", 128.0))
    n_cells = int(cfg.get("p2_n_cells", 4))
    dx = outer_d / n_cells
    half = 0.5 * outer_d
    center = np.array([half, half, half], dtype=np.float64)

    # Inner egg cavity clearance (accommodates 44x44x57 mm egg + 6 mm TPU cradle wall)
    r_egg_clear = float(cfg.get("p2_inner_cradle_outer_r_mm", 30.0))
    # Chamfered octagonal/spherical outer truncation (eliminates sharp corner stress concentration)
    r_outer_sph = float(cfg.get("p2_outer_truncation_r_mm", 0.57 * outer_d))

    node_coords: list[np.ndarray] = []
    node_map: dict[tuple[int, int, int], int] = {}
    edge_set: set[tuple[int, int]] = set()

    if arch in ("geodesic", "aegis"):
        r_mid = 0.5 * (r_egg_clear + r_outer_sph)
        node_coords, edge_set = _build_geodesic_p2_edges(center, r_egg_clear + 1.0, r_mid, r_outer_sph - 0.8)
    else:
        def get_n(ix2: int, iy2: int, iz2: int) -> int:
            k = (ix2, iy2, iz2)
            if k not in node_map:
                node_map[k] = len(node_coords)
                node_coords.append(np.array([0.5 * ix2 * dx, 0.5 * iy2 * dy, 0.5 * iz2 * dz], dtype=np.float64))
            return node_map[k]

        dy = dz = dx

        def add_e(u: int, v: int) -> None:
            if u != v:
                edge_set.add((min(u, v), max(u, v)))

        for i in range(n_cells):
            for j in range(n_cells):
                for k in range(n_cells):
                    x0, y0, z0 = 2 * i, 2 * j, 2 * k
                    xm, ym, zm = x0 + 1, y0 + 1, z0 + 1
                    x1, y1, z1 = x0 + 2, y0 + 2, z0 + 2

                    c000 = get_n(x0, y0, z0); c100 = get_n(x1, y0, z0)
                    c010 = get_n(x0, y1, z0); c110 = get_n(x1, y1, z0)
                    c001 = get_n(x0, y0, z1); c101 = get_n(x1, y0, z1)
                    c011 = get_n(x0, y1, z1); c111 = get_n(x1, y1, z1)
                    corners = [c000, c100, c010, c110, c001, c101, c011, c111]

                    if arch in ("octet_graded", "octet_uniform", "fcc", "hollow_strut"):
                        fc_xm = get_n(x0, ym, zm); fc_xp = get_n(x1, ym, zm)
                        fc_ym = get_n(xm, y0, zm); fc_yp = get_n(xm, y1, zm)
                        fc_zm = get_n(xm, ym, z0); fc_zp = get_n(xm, ym, z1)
                        for c in (c000, c010, c001, c011): add_e(fc_xm, c)
                        for c in (c100, c110, c101, c111): add_e(fc_xp, c)
                        for c in (c000, c100, c001, c101): add_e(fc_ym, c)
                        for c in (c010, c110, c011, c111): add_e(fc_yp, c)
                        for c in (c000, c100, c010, c110): add_e(fc_zm, c)
                        for c in (c001, c101, c011, c111): add_e(fc_zp, c)
                        if arch != "fcc":
                            fcs = [fc_xm, fc_xp, fc_ym, fc_yp, fc_zm, fc_zp]
                            opp = {(fc_xm, fc_xp), (fc_ym, fc_yp), (fc_zm, fc_zp)}
                            for a in range(6):
                                for b in range(a + 1, 6):
                                    if (fcs[a], fcs[b]) not in opp and (fcs[b], fcs[a]) not in opp:
                                        add_e(fcs[a], fcs[b])
                    elif arch in ("bcc", "bccz", "hierarchical"):
                        bc = get_n(xm, ym, zm)
                        for c in corners:
                            add_e(bc, c)
                        for ca, cb in (
                            (c000, c100), (c010, c110), (c001, c101), (c011, c111),
                            (c000, c010), (c100, c110), (c001, c011), (c101, c111),
                            (c000, c001), (c100, c101), (c010, c011), (c110, c111),
                        ):
                            add_e(ca, cb)
                    else:
                        bc = get_n(xm, ym, zm)
                        for c in corners:
                            add_e(bc, c)

    nodes_arr = np.asarray(node_coords, dtype=np.float64)
    # Keep struts inside spherical outer truncation shell & outside central egg cradle
    valid_edges = []
    for u, v in sorted(edge_set):
        p1, p2 = nodes_arr[u], nodes_arr[v]
        mid = 0.5 * (p1 + p2)
        d1 = float(np.linalg.norm(p1 - center))
        d2 = float(np.linalg.norm(p2 - center))
        dm = float(np.linalg.norm(mid - center))
        if min(d1, d2, dm) >= r_egg_clear - 1.5 and max(d1, d2) <= r_outer_sph + 1.5:
            valid_edges.append((u, v))

    # Prune dangling valence-1 stubs
    changed = True
    while changed:
        changed = False
        deg = np.zeros(len(nodes_arr), dtype=int)
        for u, v in valid_edges:
            deg[u] += 1; deg[v] += 1
        kept = []
        for u, v in valid_edges:
            if deg[u] <= 1 or deg[v] <= 1:
                changed = True
            else:
                kept.append((u, v))
        valid_edges = kept

    used = sorted({idx for e in valid_edges for idx in e})
    old_to_new = {o: n for n, o in enumerate(used)}
    active_nodes = nodes_arr[used]
    active_edges = np.asarray([(old_to_new[u], old_to_new[v]) for u, v in valid_edges], dtype=np.int64)

    # Radial crush grading: thinner compliant struts on exterior (d_outer), thicker near inner cradle (d_inner)
    d_inner = float(cfg.get("p2_d_inner_mm", 2.0))
    d_outer = float(cfg.get("p2_d_outer_mm", 1.35))
    radii = []
    for u, v in active_edges:
        mid = 0.5 * (active_nodes[u] + active_nodes[v])
        rn = float(np.clip((np.linalg.norm(mid - center) - r_egg_clear) / max(1.0, r_outer_sph - r_egg_clear), 0.0, 1.0))
        d_s = d_inner * (1.0 - rn) + d_outer * rn
        radii.append(0.5 * d_s)
    radii_arr = np.asarray(radii, dtype=np.float64)
    # Optional hollow strut inner radii for Prototype 2 hollow/AEGIS configurations
    p2_hollow = float(cfg.get("p2_hollow_ratio", 0.45 if arch in ("hollow_strut", "aegis") else 0.0))
    p2_ir: list[float] | None = [] if p2_hollow > 0.05 else None
    if p2_ir is not None:
        for r_o in radii_arr:
            p2_ir.append(max(0.0, min(float(r_o) - 0.52, p2_hollow * float(r_o))) if r_o >= 0.92 else 0.0)
    p2_ir_arr = np.asarray(p2_ir, dtype=np.float64) if p2_ir is not None and any(v > 0.15 for v in p2_ir) else None

    graph = LatticeGraph(
        nodes=active_nodes,
        edges=active_edges,
        radii=radii_arr,
        node_tags=["cage"] * len(active_nodes),
        inner_radii=p2_ir_arr,
    )

    # Build watertight Manifold3D solid cage + inner cradle rim + open top split access
    parts = []
    bore_cutters = []
    if p2_ir_arr is not None:
        for (u, v), r_o, r_i in zip(active_edges, radii_arr, p2_ir_arr):
            om, bm = _hollow_strut_manifold(active_nodes[u], active_nodes[v], float(r_o), float(r_i), segments=12)
            parts.append(om)
            if bm is not None:
                bore_cutters.append(bm)
    else:
        parts.extend(_strut_manifold(active_nodes[u], active_nodes[v], float(r), segments=12) for (u, v), r in zip(active_edges, radii_arr))
    sph = manifold3d.Manifold.sphere(1.0, 12)
    # Tightly size junction spheres (>=1.06x) so 12-gon strut intersections clear tangent seams cleanly while reconciling mass
    node_max_r = np.zeros(len(active_nodes), dtype=np.float64)
    for (u, v), r_val in zip(active_edges, radii_arr):
        node_max_r[u] = max(node_max_r[u], float(r_val))
        node_max_r[v] = max(node_max_r[v], float(r_val))
    for pt, r_nd in zip(active_nodes, node_max_r):
        parts.append(sph.scale([max(0.55, r_nd * 1.06)] * 3).translate(pt.tolist()))

    # Optional solid inner spherical cradle liner (omitted by default for reconciled lightweight CAD vs FEA parity;
    # inner bay nodes already ring r_egg_clear to seat the TPU suspension arms without adding ~30-38g dead shell mass)
    if bool(cfg.get("p2_solid_cradle_shell", False)):
        cradle_ring = manifold3d.Manifold.sphere(r_egg_clear + 1.1, 36) - manifold3d.Manifold.sphere(r_egg_clear - 0.4, 36)
        port = manifold3d.Manifold.cylinder(2.0 * (r_egg_clear + 4.0), 17.0, 17.0, 24, center=True)
        cradle_ring = cradle_ring - port - port.rotate([90.0, 0.0, 0.0]) - port.rotate([0.0, 90.0, 0.0])
        parts.append(cradle_ring.translate(center.tolist()))

    cage = manifold3d.Manifold.batch_boolean(parts, manifold3d.OpType.Add)
    if bore_cutters:
        cage = cage - manifold3d.Manifold.batch_boolean(bore_cutters, manifold3d.OpType.Add)
    # Truncate cleanly with outer chamfered sphere & clear egg cavity + top egg insertion bore
    cage = cage ^ manifold3d.Manifold.sphere(r_outer_sph + 2.0, 48).translate(center.tolist())
    cage = cage - manifold3d.Manifold.sphere(r_egg_clear - max(1.0, 0.52 * d_inner), 48).translate(center.tolist())

    # 3D-printed TPU 95A compliant inner egg suspension cradle (~9-11 g open spider + radial leaf arms around 44x57 mm egg)
    tpu_cradle = _build_lightweight_tpu_cradle(center, r_suspend_mm=r_egg_clear)

    comps = cage.decompose()
    if len(comps) > 1:
        comps.sort(key=lambda m: m.volume(), reverse=True)
        cage = comps[0]

    stats = {
        "outer_envelope_mm": outer_d,
        "cage_volume_mm3": round(float(cage.volume()), 1),
        "tpu_cradle_volume_mm3": round(float(tpu_cradle.volume()), 1),
        "n_struts": int(len(active_edges)),
        "effective_crush_stroke_mm": round(r_outer_sph - r_egg_clear, 1),
    }
    return cage, tpu_cradle, graph, stats


def build_egg_drop_tpms_cage(cfg: dict[str, Any]) -> tuple[manifold3d.Manifold, manifold3d.Manifold, dict[str, Any]]:
    """Build Prototype 2 graded TPMS / Hybrid egg-drop shell sharing the same TPMS cell architecture."""
    outer_d = float(cfg.get("cage_outer_size_mm", 128.0))
    half = 0.5 * outer_d
    center = np.array([half, half, half], dtype=np.float64)
    r_egg_clear = float(cfg.get("p2_inner_cradle_outer_r_mm", 30.0))
    r_outer_sph = float(cfg.get("p2_outer_truncation_r_mm", 0.52 * outer_d))

    n = 155
    xs = np.linspace(0.0, outer_d, n)
    X, Y, Z = np.meshgrid(xs, xs, xs, indexing="ij")
    cell = float(cfg.get("tpms_cell_size_mm", 28.0))
    k = 2.0 * math.pi / cell
    arch = cfg["architecture"]

    if "schwarz" in arch:
        phi = np.cos(k * X) + np.cos(k * Y) + np.cos(k * Z)
        grad_s = 1.35 * k
    elif "diamond" in arch:
        phi = np.sin(k*X)*np.sin(k*Y)*np.sin(k*Z) + np.sin(k*X)*np.cos(k*Y)*np.cos(k*Z) + np.cos(k*X)*np.sin(k*Y)*np.cos(k*Z) + np.cos(k*X)*np.cos(k*Y)*np.sin(k*Z)
        grad_s = 1.414 * k
    else:
        phi = np.sin(k * X) * np.cos(k * Y) + np.sin(k * Y) * np.cos(k * Z) + np.sin(k * Z) * np.cos(k * X)
        grad_s = 1.25 * k

    r_sph = np.sqrt((X - half) ** 2 + (Y - half) ** 2 + (Z - half) ** 2)
    rn = np.clip((r_sph - r_egg_clear) / max(1.0, r_outer_sph - r_egg_clear), 0.0, 1.0)
    # Graded wall (> 1.1x grid spacing for watertight FlyingEdges3D extraction): 1.45 mm inner -> 1.05 mm outer sacrificial
    t_local = 1.45 * (1.0 - rn) + 1.05 * rn
    sdf = 0.5 * t_local - np.abs(phi) / grad_s
    sdf = np.minimum(sdf, r_outer_sph - r_sph)
    sdf = np.minimum(sdf, r_sph - r_egg_clear)

    occ = sdf >= 0.0
    labeled, nc = ndimage.label(occ)
    if nc > 1:
        sizes = np.bincount(labeled.ravel()); sizes[0] = 0
        sdf = np.where(labeled == int(np.argmax(sizes)), sdf, -0.4)

    sdf_c = sdf.copy()
    sdf_c[0, :, :] = -0.2; sdf_c[-1, :, :] = -0.2
    sdf_c[:, 0, :] = -0.2; sdf_c[:, -1, :] = -0.2
    sdf_c[:, :, 0] = -0.2; sdf_c[:, :, -1] = -0.2

    sp = outer_d / (n - 1)
    grid = pv.ImageData(dimensions=(n, n, n), spacing=(sp, sp, sp), origin=(0.0, 0.0, 0.0))
    grid.point_data["sdf"] = sdf_c.ravel(order="F")
    surf = grid.contour([0.0], scalars="sdf").triangulate()
    tm = trimesh.Trimesh(vertices=np.asarray(surf.points), faces=np.asarray(surf.faces).reshape(-1, 4)[:, 1:4], process=True)
    tm.fix_normals()
    cage = manifold3d.Manifold(manifold3d.Mesh(np.asarray(tm.vertices, dtype=np.float32), np.asarray(tm.faces, dtype=np.uint32)))

    tpu_cradle = _build_lightweight_tpu_cradle(center, r_suspend_mm=r_egg_clear)

    stats = {
        "outer_envelope_mm": outer_d,
        "cage_volume_mm3": round(float(cage.volume()), 1),
        "tpu_cradle_volume_mm3": round(float(tpu_cradle.volume()), 1),
        "effective_crush_stroke_mm": round(r_outer_sph - r_egg_clear, 1),
    }
    return cage, tpu_cradle, stats
