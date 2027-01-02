"""Printable parts for the PETG strap cage: two identical cage halves, TPU egg net, keeper cross and straps (units mm)."""
from __future__ import annotations

import manifold3d as m3
import numpy as np

from cad.octet_truss import _strut_manifold

EGG = np.array([21.5, 21.5, 28.5])  # 50 g egg half-axes
NET_T, RIB_W, DISC_R = 1.2, 3.2, 5.2
PAD_R, PAD_T, PIN_D, TIE_W = 6.5, 2.5, 1.95, 4.2


def _union(p):
    return m3.Manifold.batch_boolean(p, m3.OpType.Add)


def cage_half(N, E, diam):
    """Upper half, split plane on z=0. Turned over, the same print is the lower half."""
    nr = np.zeros(len(N))
    for (u, v), d in zip(E, diam):
        nr[[u, v]] = np.maximum(nr[[u, v]], d / 2)
    up = [(e, d) for e, d in zip(E, diam) if N[e].max(0)[2] > 1e-6]
    parts = [_strut_manifold(N[u], N[v], d / 2, segments=12) for (u, v), d in up]
    parts += [m3.Manifold.sphere(float(r) * 1.2, 16).translate(p.tolist()) for p, r in zip(N, nr) if p[2] > -1e-6]
    holes = []
    for p in N[np.abs(N[:, 2]) < 1e-6]:
        o = p / np.linalg.norm(p)
        parts.append(m3.Manifold.cylinder(PAD_T, PAD_R, PAD_R, 32).translate([p[0], p[1], 0]))
        holes.append(m3.Manifold.cylinder(4.0, PIN_D / 2, PIN_D / 2, 20).translate([p[0], p[1], 0]))  # alignment pin: 7 mm of filament
        for s in (-1, 1):  # notches that seat the cable tie
            a = np.degrees(np.arctan2(o[1], o[0]))
            holes.append(m3.Manifold.cube([5.0, TIE_W, 20], True).rotate([0, 0, a]).translate([p[0] + s * o[0] * PAD_R, p[1] + s * o[1] * PAD_R, 0]))
    body = _union(parts) ^ m3.Manifold.cube([400, 400, 200]).translate([-200, -200, 0])
    return body - _union(holes)


def _beam_along(v, r, length=45.0):
    return _strut_manifold(np.zeros(3), np.asarray(v, float) / np.linalg.norm(v) * length, r, segments=24)


def _frame(v, up):
    v = np.asarray(v, float) / np.linalg.norm(v)
    a = np.cross(up, v)
    a /= np.linalg.norm(a)
    return np.stack([a, np.cross(v, a), v], 1)


def egg_net(strap_dirs, scale=0.97):
    """One-piece TPU net: a slotted disc at each strap, ribs between neighbours, crosses on five of six faces (top stays open)."""
    D = np.array([d / np.linalg.norm(d) for d in strap_dirs])
    inner = m3.Manifold.sphere(1, 96).scale((EGG * scale).tolist())
    outer = m3.Manifold.sphere(1, 96).scale((EGG * scale + NET_T).tolist())
    ribs = [_beam_along(d, DISC_R) for d in D]

    def rib(a, b):  # planar fan from the centre through both directions
        n = np.cross(a, b)
        n = n / np.linalg.norm(n) * RIB_W / 2
        return m3.Manifold.hull_points(np.array([s * n + 45 * p for s in (-1, 1) for p in (a, b, 0 * a)]).tolist())

    for i in range(len(D)):
        for j in range(i):
            if 0.75 < D[i] @ D[j] < 0.9:
                ribs.append(rib(D[i], D[j]))
    for f in ([1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, -1]):
        for d in D:
            if 0.68 < d @ np.array(f, float) < 0.73:
                ribs.append(rib(np.array(f, float), d))
    net = (outer - inner) ^ _union(ribs)
    cuts = []
    for d in D:
        T = np.zeros((3, 4))
        T[:, :3] = _frame(d, [0.0, 0.0, 1.0])
        cuts.append(m3.Manifold.cube([3.0, 1.5, 60], True).translate([0, 0, 30]).transform(T.tolist()))
        if d[2] > 0.6 and abs(d[0] * d[1]) < 1e-3:  # second slot for the keeper, towards the top
            cuts.append(m3.Manifold.cube([3.0, 1.3, 60], True).translate([0, 2.9, 30]).transform(T.tolist()))
    return net - _union(cuts)


def _bar(x0, x1, w, t):
    return m3.Manifold.cube([x1 - x0, w, t]).translate([x0, -w / 2, 0])


def strap(free_len, width, t=1.0):
    """Flat strap: loop (hitched round a cage joint) + body + three toggles 4 mm apart, so the length can be set on assembly."""
    loop_o = m3.Manifold.batch_hull([m3.Manifold.cylinder(t, 4.3, 4.3, 32), m3.Manifold.cylinder(t, 4.3, 4.3, 32).translate([-9, 0, 0])])
    loop_i = m3.Manifold.batch_hull([m3.Manifold.cylinder(t + 2, 2.6, 2.6, 32).translate([0, 0, -1]), m3.Manifold.cylinder(t + 2, 2.6, 2.6, 32).translate([-9, 0, -1])])
    end = 3.0 + free_len
    tog = [m3.Manifold.cube([1.8, 7.0, t]).translate([end + k, -3.5, 0]) for k in (-4, 0, 4)]
    return _union([loop_o - loop_i, _bar(3.0, end + 5.8, width, t), *tog])


def keeper(length, t=1.0):
    """Cross that closes the open top of the net."""
    arm = _union([_bar(-length, length, 3.0, t), *[m3.Manifold.cube([1.8, 7.0, t]).translate([s * length - 0.9, -3.5, 0]) for s in (-1, 1)]])
    return arm + arm.rotate([0, 0, 90]) + m3.Manifold.cylinder(t, 6, 6, 32)
