"""Explicit drop model for the PETG strap cage: a single-layer lattice shell with the egg hung on TPU straps.

Cage nodes: cube-surface grid (columns, horizontals, optional diagonals) projected onto a sphere.
Straps: tension-only TPU 95A springs from real shell nodes to the egg pocket, sized from strap section and length.
Data class: explicit beam FEA, uncalibrated. The TPU curve below is an assumed typical 95A curve, scaled to E in the database.
Checks per drop: eggshell model, clearance of a real-size egg to struts and floor, strut strain, strap strain.
"""
from __future__ import annotations

import csv
import math
import shutil
import subprocess
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from simulations.eggshell_model import monte_carlo_egg_survival
from simulations.impact import explicit_audit as ea

POCKET_R = 24.0  # strap root distance from egg centre, mm
POCKET_T = 2.5  # pocket wall, mm
TPU_CURVE = ((0.1, 2.6), (0.25, 4.5), (0.5, 6.5), (1.0, 9.0), (2.0, 13.0), (4.0, 25.0))  # strain, engineering MPa
ORIENTATIONS = (("face", (0, 0, 0)), ("edge", (45, 0, 0)), ("corner", (54.735, 45, 0)), ("obl_22_17", (22, 17, 0)),
                ("obl_68_31", (68, 31, 0)), ("obl_37_73", (37, 73, 0)))


def shell(n: int, R: float, diag: int):
    """Nodes (centred on the origin), edges and the cube-grid index of every node."""
    idx: dict = {}
    pts = []

    def nd(k):
        if k not in idx:
            v = np.tan(np.pi / 4 * (2 * np.array(k) / n - 1))
            idx[k] = len(pts)
            pts.append(R * v / np.linalg.norm(v))
        return idx[k]

    E = set()
    for ax in range(3):
        for side in (0, n):
            for i in range(n):
                for j in range(n):
                    def key(a, b):
                        k = [a, b]
                        k.insert(ax, side)
                        return tuple(k)
                    c = [nd(key(i, j)), nd(key(i + 1, j)), nd(key(i + 1, j + 1)), nd(key(i, j + 1))]
                    for a in range(4):
                        E.add(tuple(sorted((c[a], c[(a + 1) % 4]))))
                    if diag:
                        star = (i + j) % 2 == 0  # diagonals meet at the face centre (n=2)
                        pick = {1: (i + j + ax + side // n) % 2 == 1, 2: star, 3: not star}[diag]
                        E.add(tuple(sorted((c[0], c[2]) if pick else (c[1], c[3]))))
    return np.array(pts), np.array(sorted(E)), {v: k for k, v in idx.items()}


def is_diagonal(edges, keys) -> np.ndarray:
    return np.array([sum(a != b for a, b in zip(keys[u], keys[v])) == 2 for u, v in edges])


def strap_nodes(keys: dict, n: int, kind: str) -> list[int]:
    out = []
    for i, k in keys.items():
        m = sum(v in (0, n) for v in k)
        mid = sum(2 * v == n for v in k)
        if (m == 3) or (kind == "14" and m == 1 and mid == 2):
            out.append(i)
    return out


def _tool(exe, *args, cwd):
    return subprocess.run([str(ea.OC_ROOT / "exec" / f"{exe}_win64.exe"), *args], cwd=cwd, env=ea._oc_env(), capture_output=True,
                          text=True, check=True, timeout=600).stdout


def drop(nodes, edges, diam, straps, area, cage_g, cushion_g, h_ft, rot, mat, work: Path, egg_g=50.0, tpu_scale=1.0, sub=4, t_end=0.045,
         keep=False, frames=6e-4, gE=1.0) -> dict:
    """One drop. diam: per-edge strut diameter. area: strap section mm2. Returns the checks for this landing."""
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    R = Rotation.from_euler("xyz", rot, degrees=True)
    P = list(R.apply(nodes))
    B, D = [], []
    for (u, v), d in zip(edges, diam):
        prev = int(u)
        for s in range(1, sub + 1):
            if s == sub:
                cur = int(v)
            else:
                cur = len(P)
                P.append(P[u] + (P[v] - P[u]) * s / sub)
            B.append((prev, cur))
            D.append(d)
            prev = cur
    P, B, D = np.array(P), np.array(B), np.array(D)
    shift = 1.2 - P[:, 2].min()
    P[:, 2] += shift
    egg0 = np.array([0, 0, shift])
    n, nb, egg = len(P), len(B), len(P) + 1
    fa, fi = ea._polygon_section_factors(12)
    L = np.linalg.norm(P[B[:, 0]] - P[B[:, 1]], axis=1)
    rho = cage_g * 1e-6 / float((fa * np.pi * D**2 / 4 * L).sum())
    E = mat["youngs_modulus_z_mpa"]["nominal"] * gE
    sy = mat["yield_strength_compression_mpa"]["nominal"] * 0.85
    I = lambda *v: "".join(f"{x:10d}" for x in v)  # noqa: E731
    F = lambda *v: "".join(f"{x:20.6E}" for x in v)  # noqa: E731
    o = ["#RADIOSS STARTER", "/BEGIN", "D", "      2021         0", *["                  Mg                  mm                   s"] * 2,
         "/MAT/LAW2/1", "CAGE", F(rho), F(E, mat["poisson_ratio"]), F(sy, 18.0, 0.5, 10.0, sy * 1.25), F(0, 0) + I(0, 0) + F(0), F(1, 0, 0, 0)]
    L0 = np.linalg.norm(nodes[straps], axis=1) - POCKET_R
    for s, l0 in enumerate(L0):
        o += [f"/FUNCT/{s + 1}", "STRAP", F(-400, -0.2), F(0, 0)] + [F(e * l0, f * area * tpu_scale) for e, f in TPU_CURVE]
    ds = sorted(set(D))
    for k, d in enumerate(ds, 1):
        r = d / 2
        o += [f"/PROP/TYPE3/{k}", f"D{d}", I(0), F(0.02, 0.01), F(fa * np.pi * r**2, *[fi * np.pi * r**4 / 4] * 2, fi * np.pi * r**4 / 2), "   000 000         0"]
    for s in range(len(straps)):
        o += [f"/PROP/TYPE4/{100 + s}", "STRAP", f"{cushion_g * 1e-6 / len(straps):20.6E}" + " " * 30 + I(0, 0, 0),
              F(0, 0.001 / (len(straps) / 3), 0, 0, 0), I(s + 1, 0, 0, 0) + " " * 20 + F(-1e30, 1e30), F(1, 1, 1)]
    o.append("/NODE")
    o += [f"{i:10d}" + "".join(f"{x:20.6f}" for x in p) for i, p in enumerate([*P, egg0], 1)]
    e = 0
    order = []
    for k, d in enumerate(ds, 1):
        o.append(f"/BEAM/{k}")
        for b in np.where(D == d)[0]:
            e += 1
            order.append(b)
            o.append(I(e, int(B[b, 0]) + 1, int(B[b, 1]) + 1))
        o += [f"/PART/{k}", "STRUTS", I(k, 1)]
    for s, nd in enumerate(straps):
        e += 1
        o += [f"/SPRING/{100 + s}", I(e, nd + 1, egg), f"/PART/{100 + s}", "STRAP", I(100 + s, 0)]
    o += ["/GRNOD/NODE/1", "ALL"] + [I(*range(k, min(k + 10, egg + 1))) for k in range(1, egg + 1, 10)]
    o += ["/GRNOD/NODE/4", "EGG", I(egg), "/ADMAS/0/2", "EGG", F(egg_g * 1e-6) + I(4), "/INIVEL/TRA/1", "V",
          F(0, 0, -math.sqrt(2 * 9806.65 * h_ft * 304.8)) + I(1, 0), "/RWALL/PLANE/1", "FLOOR", I(0, 0, 1, 0), F(0, 0.35, 0), F(0, 0, 0), F(0, 0, 1)]
    zs = P[straps, 2]
    o += ["/TH/NODE/1", "EGG_TH", "AZ        VZ        Z         ", I(egg, 0) + "EGG", "/TH/NODE/3", "BAY_BOT_TH", "Z         ",
          I(int(straps[int(zs.argmin())]) + 1, 0) + "B", "/TH/NODE/4", "BAY_TOP_TH", "Z         ", I(int(straps[int(zs.argmax())]) + 1, 0) + "T",
          "/TH/RWALL/2", "FLOOR_TH", "FNZ       ", I(1), "/TH/BEAM/9", "BEAMS", "DEF       "] + [I(i, 0) + f"B{i}" for i in range(1, nb + 1)] + ["/END"]
    (work / "D_0000.rad").write_text("\n".join(o) + "\n")
    (work / "D_0001.rad").write_text("\n".join(["#RADIOSS ENGINE", "/RUN/D/1", f"{t_end:20.6f}", "/PRINT/-5000", "/TFILE/0", f"{1e-4:20.6f}",
                                                "/ANIM/DT", f"{0.0:20.6f}{frames:20.6f}", "/ANIM/ELEM/EPSP"]) + "\n")
    try:
        _tool("starter", "-i", "D_0000.rad", "-np", "1", cwd=work)
        _tool("engine", "-i", "D_0001.rad", "-nt", "2", cwd=work)
        _tool("th_to_csv", "DT01", cwd=work)
    except subprocess.SubprocessError as exc:
        return {"error": str(exc)[:160]}
    aud = ea.inspect_t01_energy_balance(work / "DT01.csv", 0.001)
    with open(work / "DT01.csv") as f:
        rd = csv.reader(f)
        head = next(rd)
        a = np.array([[float(x) for x in r] for r in rd if r])
    i0 = next(i for i, x in enumerate(head) if x.startswith("BEAMS"))
    f = a[:, i0 : i0 + 8 * nb].reshape(len(a), nb, 8)
    Do = D[order]
    sig = np.abs(f[:, :, 1]) / (fa * np.pi * Do**2 / 4) + np.hypot(f[:, :, 5], f[:, :, 6]) * (Do / 2) / (fi * np.pi * Do**4 / 64)
    gap, floor, ext, T, X = np.inf, np.inf, 0.0, [], []
    semi = np.array([21.5, 21.5, 28.5]) * (egg_g / 50) ** (1 / 3) + POCKET_T
    Ri = R.inv()
    s = np.linspace(0, 1, 9)[None, :, None]
    conn = B[order]
    for fr in sorted(p for p in work.glob("DA*") if not p.suffix):
        ln = _tool("anim_to_vtk", fr.name, cwd=work).split("\n")
        ip = next(k for k, x in enumerate(ln) if x.startswith("POINTS"))
        m = int(ln[ip].split()[1])
        raw = np.array([[float(q) for q in x.split()] for x in ln[ip + 1 : ip + 1 + m]])
        ii = next(k for k, x in enumerate(ln) if x.startswith("SCALARS NODE_ID"))
        ids = np.array([int(x) for x in ln[ii + 2 : ii + 2 + m]])
        p = np.zeros((egg, 3))  # the solver reorders nodes, so map back by id
        keep_id = (ids >= 1) & (ids <= egg)
        p[ids[keep_id] - 1] = raw[keep_id]
        T.append(float(ln[ln.index(next(x for x in ln if x.startswith("TIME"))) + 1].split()[0]))
        X.append(p)
        c = p[egg - 1]
        q = (p[conn[:, 0]][:, None] * (1 - s) + p[conn[:, 1]][:, None] * s - c).reshape(-1, 3)
        q = Ri.apply(q)
        k = np.sqrt(((q / semi) ** 2).sum(1))
        gap = min(gap, float((np.linalg.norm(q, axis=1) * (1 - 1 / k)).min()) - D.max() / 2)
        nz = Ri.apply([0, 0, 1])
        floor = min(floor, float(c[2] - np.linalg.norm(nz * semi)))
        ext = max(ext, float(((np.linalg.norm(p[straps] - c, axis=1) - L0 - POCKET_R) / L0).max()))
    k = next(i for i, x in enumerate(ln) if x.startswith("SCALARS 1DELEM_Plastic_Strain"))
    vals = [float(x) for x in ln[k + 2 : k + 2 + int(next(x for x in ln if x.startswith("CELLS")).split()[1])]]
    j = next(i for i, x in enumerate(ln) if x.startswith("SCALARS ELEMENT_ID"))
    eid = [int(x) for x in ln[j + 2 : j + 2 + len(vals)]]
    by_id = dict(zip(eid, vals))
    epsp = np.array([by_id[i] for i in range(1, nb + 1)])
    strain = 100 * (np.minimum(sig.max(0), 1.7 * sy) / E + 2.36 * epsp)
    G = aud["peak_egg_G_filtered"]
    mc = monte_carlo_egg_survival(G * 9.80665 * egg_g * 1e-3, G, 15.0, aud["v0_m_s"], 1.02, n_trials=120)
    el = mat["elongation_at_break_pct"]
    pull = 0.0  # largest tension trying to open a split-plane joint (axial forces of the struts above it)
    for nd in np.where(np.abs(nodes[:, 2]) < 1e-6)[0]:
        tot = np.zeros(len(a))
        for end, sg in ((0, 1), (1, -1)):
            for e_ in np.where(conn[:, end] == nd)[0]:
                dz = Ri.apply(P[conn[e_, 1]] - P[conn[e_, 0]])[2] * sg / np.linalg.norm(P[conn[e_, 1]] - P[conn[e_, 0]])
                if dz > 0:
                    tot += f[:, e_, 1] * dz
        pull = max(pull, float(tot.max()))
    r = {"G": G, "joint_pull_N": round(pull, 1), "egg_ok_pct": round(100 * mc["mean_survival_prob"], 1), "gap_mm": round(gap, 1), "floor_mm": round(floor, 1), "strap_strain": round(ext, 2),
         "strut_strain_pct": round(float(strain.max()), 2), "over_nominal": int((strain > el["nominal"]).sum()), "over_weak": int((strain > el["min"]).sum()),
         "energy_gain_pct": aud["non_physical_energy_gain_pct"], "sim_mass_g": aud["solver_total_mass_g"]}
    r["ok"] = bool(r["egg_ok_pct"] >= 85 and gap > 0 and floor > 0 and ext < 2.5 and r["over_nominal"] == 0 and r["energy_gain_pct"] < 2)
    if keep:
        np.savez(work.with_suffix(".npz"), T=np.array(T), X=np.array(X), conn=conn, straps=np.array(straps), strain=strain, D=Do, rot=np.array(rot), th=a[:, [0]], az=a[:, [i for i, x in enumerate(head) if x.startswith("EGG_TH")][1]])
    shutil.rmtree(work, ignore_errors=True)
    return r
