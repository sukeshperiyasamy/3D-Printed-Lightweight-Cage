"""Check whether cage struts reach the egg in the P2-LT-02 drop simulations (50 g egg).

The explicit drop model has no strut-to-egg contact and treats the egg as a point mass, so its survival verdict
ignores a crushed cage striking the shell. This re-runs the saved solver decks with motion output and measures the
gap. Egg size assumed 43 x 43 x 57 mm.
  sphere_gap_mm  : strut surface to a 43 mm sphere; negative = contact whichever way the egg points
  upright_overlap: True if a strut centreline enters the egg when its long axis is the cage z axis at impact
Data class: explicit beam FEA, uncalibrated.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from simulations.impact.explicit_audit import OC_ROOT, _oc_env  # noqa: E402

SRC = ROOT / "simulations/impact/p2_light_verify_oc/P2-LT-02/egg_50"
OUT = ROOT / "optimization/p2_lt02_egg_strut_clearance.json"
STRUT_R_MM = 1.2


def block(lines: list[str], key: str, skip: int, n: int) -> list[str]:
    i = next(k for k, ln in enumerate(lines) if key in ln)
    return lines[i + skip : i + skip + n]


def run(src: Path) -> dict:
    name = src.name
    with tempfile.TemporaryDirectory() as tmp:
        w = Path(tmp)
        shutil.copy(src / f"{name}_0000.rad", w)
        (w / f"{name}_0001.rad").write_text("\n".join(
            ["#RADIOSS ENGINE", f"/RUN/{name}/1", f"{0.026:20.6f}", "/PRINT/-5000", "/TFILE/0", f"{1e-4:20.6f}",
             "/ANIM/DT", f"{0.0:20.6f}{5e-4:20.6f}"]) + "\n")
        for exe, args in (("starter", ["-i", f"{name}_0000.rad", "-np", "1"]), ("engine", ["-i", f"{name}_0001.rad", "-nt", "4"])):
            subprocess.run([str(OC_ROOT / "exec" / f"{exe}_win64.exe"), *args], cwd=w, env=_oc_env(), capture_output=True, check=True)
        gap, ratio = np.inf, np.inf
        for a in sorted(p for p in w.glob(f"{name}A*") if not p.suffix):
            ln = subprocess.run([str(OC_ROOT / "exec/anim_to_vtk_win64.exe"), a.name], cwd=w, env=_oc_env(),
                                capture_output=True, text=True, check=True).stdout.split("\n")
            n = int(next(x for x in ln if x.startswith("POINTS")).split()[1])
            m = int(next(x for x in ln if x.startswith("CELLS")).split()[1])
            p = np.array([[float(v) for v in x.split()] for x in block(ln, "POINTS", 1, n)])
            cells = [[int(v) for v in x.split()] for x in block(ln, "CELLS", 1, m)]
            springs = [c for c in cells if len(c) == 3][-12:]
            egg = springs[0][2]
            assert all(c[2] == egg for c in springs)
            b = np.array([c[1:] for c in cells if len(c) == 3][:-12])
            s = np.linspace(0, 1, 41)[None, :, None]
            q = (p[b[:, 0]][:, None] * (1 - s) + p[b[:, 1]][:, None] * s - p[egg]).reshape(-1, 3)
            gap = min(gap, float(np.linalg.norm(q, axis=1).min()) - STRUT_R_MM - 21.5)
            ratio = min(ratio, float(np.sqrt(((q / [21.5, 21.5, 28.5]) ** 2).sum(1)).min()))
    o, h = re.match(r"P2-LT-02_(.+)_(\d+)$", name).groups()
    return {"orientation": o, "height_ft": int(h), "sphere_gap_mm": round(gap, 1), "upright_overlap": ratio < 1.0}


if __name__ == "__main__":
    dirs = [d for sub in ("canon", "obl") for d in sorted((SRC / sub).iterdir()) if d.is_dir()]
    with ThreadPoolExecutor(4) as ex:
        rows = sorted(ex.map(run, dirs), key=lambda r: (r["orientation"], r["height_ft"]))
    OUT.write_text(json.dumps({"candidate_id": "P2-LT-02", "egg_mass_g": 50, "rows": rows}, indent=1), encoding="utf-8")
    for o in sorted({r["orientation"] for r in rows}):
        print(o, [(r["height_ft"], r["sphere_gap_mm"], "OVERLAP" if r["upright_overlap"] else "ok") for r in rows if r["orientation"] == o])
