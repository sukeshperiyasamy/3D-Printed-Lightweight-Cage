"""Tensile bars for checking printed PLA and PETG (units mm). Shape based on ISO 527-2 type 1BA, 4 mm thick, with longer grip ends (90 mm overall).

Run: python cad/test_bars.py   -> docs/test_bars/BARS_FLAT_x5.stl and BARS_UPRIGHT_x5.stl
"""
from __future__ import annotations

from pathlib import Path

import manifold3d as m3
import numpy as np
import trimesh

LENGTH, NARROW_L, NARROW_W, GRIP_W, THICK, RADIUS = 90.0, 30.0, 5.0, 10.0, 4.0, 40.0


def bar() -> m3.Manifold:
    """One bar lying flat, length along x, centred in x and y, base on z=0."""
    step = (GRIP_W - NARROW_W) / 2
    a = np.linspace(0, np.arccos(1 - step / RADIUS), 24)
    x = NARROW_L / 2 + RADIUS * np.sin(a)
    y = NARROW_W / 2 + RADIUS * (1 - np.cos(a))
    q = [*zip(x, y), (LENGTH / 2, GRIP_W / 2)]
    top = [(-u, v) for u, v in reversed(q)] + q  # left to right along the upper edge
    ring = [(u, -v) for u, v in top] + top[::-1]  # counter-clockwise
    return m3.Manifold.extrude(m3.CrossSection([ring]), THICK)


def plates() -> dict:
    b = bar()
    up = b.translate([0, 0, -THICK / 2]).rotate([0, -90, 0]).translate([0, 0, LENGTH / 2])
    return {"BARS_FLAT_x5": [b.translate([0, 18.0 * i, 0]) for i in range(5)],
            "BARS_UPRIGHT_x5": [up.translate([30.0 * i, 0, 0]) for i in range(5)]}


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "docs/test_bars"
    out.mkdir(parents=True, exist_ok=True)
    for name, parts in plates().items():
        q = m3.Manifold.batch_boolean(parts, m3.OpType.Add).to_mesh()
        trimesh.Trimesh(q.vert_properties[:, :3], q.tri_verts).export(out / f"{name}.stl")
        t = trimesh.load(out / f"{name}.stl")
        one = t.split()[0]
        print(name, "plate", t.extents.round(1), "bar", one.extents.round(1), "watertight", t.is_watertight, "bars", len(t.split()), "base z", t.bounds[0, 2].round(3),
              "volume each %.2f cm3, PLA %.1f g, PETG %.1f g" % (one.volume / 1e3, one.volume * 1.24e-3, one.volume * 1.27e-3))
        mid = t.section([0, 0, 1], t.bounds.mean(0)) if "UPRIGHT" in name else one.section([1, 0, 0], one.bounds.mean(0))
        print("  middle section extents", mid.extents.round(2))
