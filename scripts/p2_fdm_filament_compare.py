"""Compare PLA and PETG for an A1-printable egg cage using the FDM cube's 5-cell column-and-diagonal lattice.

Same geometry, cushion and drops for both filaments; only material properties and the resulting mass change.
Unlike the older P2 runs, each drop also checks (a) struts reaching the egg and (b) strut breakage.
Breakage: outer-fibre strain = stress/E + 2.36 x beam plastic strain (round bar in bending), against the database's
elongation at break. It is averaged over half a strut, so real hinges see more: a pass is optimistic.
Data class: explicit beam FEA, uncalibrated, nominal filament data, cushion assumed attached.
"""
from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cad.egg_drop_cage import build_egg_drop_graph_cage  # noqa: E402
from scripts.run_final_design_freeze_verification import CANONICAL_ORIENTATIONS, OBLIQUE_ORIENTATIONS  # noqa: E402
from simulations.impact import explicit_audit as ea  # noqa: E402

WORK = ROOT / "simulations/impact/p2_fdm_filament_oc"
OUT = ROOT / "optimization/p2_fdm_filament_compare.jsonl"
EGG_G, FIT_G, ADH_G, PSCALE = 50.0, 0.8, 0.2, 1.152
HEIGHTS = (4, 6, 8, 10, 12, 14)


def geometry(d_mm: float, cells: int = 5):
    cfg = {"architecture": "bccz", "cage_outer_size_mm": 240.0, "p2_n_cells": cells, "p2_hollow_ratio": 0.0,
           "p2_inner_cradle_outer_r_mm": 69.0 if cells == 5 else 60.0, "p2_outer_truncation_r_mm": 123.5,
           "p2_d_inner_mm": d_mm, "p2_d_outer_mm": d_mm}
    cage, _, graph, st = build_egg_drop_graph_cage(cfg)
    return cage, graph, st, cfg


def tool(exe: str, *args: str, cwd: Path) -> str:
    return subprocess.run([str(ea.OC_ROOT / "exec" / f"{exe}_win64.exe"), *args], cwd=cwd, env=ea._oc_env(),
                          capture_output=True, text=True, check=True, timeout=900).stdout


def drop(cage_g, graph, st, cfg, mat, cs, cradle_g, h, oname, rot, work: Path) -> dict:
    shutil.rmtree(work, ignore_errors=True)
    bay = cfg["p2_inner_cradle_outer_r_mm"] - 23.5
    raw = ea.run_audited_opencourant_drop(
        graph=graph, cage_mass_g=cage_g, tpu_cradle_mass_g=cradle_g, drop_height_ft=h, mat=mat, work_dir=work, job_name="D",
        rot_euler_deg=rot, egg_mass_g=EGG_G, fittings_mass_g=FIT_G, adhesive_mass_g=ADH_G, tpu_total_stiffness_n_per_mm=cs["k_tpu_n_per_mm"],
        tpu_plateau_n=cs["tpu_plateau_n"], eff_bay_clear_mm=bay * cs["bay_efficiency"], t_end_s=2e-4, strut_segments=12)
    if "error" in raw:
        return {"h": h, "o": oname, "error": raw["error"]}
    deck = (work / "D_0000.rad").read_text().split("\n")
    # Remove the 6% strain floor: no element deletion in the run, breakage is judged afterwards for both filaments.
    i = deck.index("/MAT/LAW2/1") + 4
    v = [float(deck[i][k : k + 20]) for k in range(0, 100, 20)]
    deck[i] = f"{v[0]:20.4f}{v[1]:20.4f}{v[2]:20.4f}{10.0:20.4f}{v[4]:20.4f}"
    nb = 2 * len(graph.edges)
    deck[deck.index("/END"):] = ["/TH/BEAM/9", "BEAMS", "DEF       "] + [f"{e:10d}{0:10d}B{e}" for e in range(1, nb + 1)] + ["/END"]
    for p in work.iterdir():
        p.unlink()
    (work / "D_0000.rad").write_text("\n".join(deck) + "\n")
    (work / "D_0001.rad").write_text("\n".join(["#RADIOSS ENGINE", "/RUN/D/1", f"{0.026:20.6f}", "/PRINT/-5000", "/TFILE/0", f"{1e-4:20.6f}",
                                                "/ANIM/DT", f"{0.0:20.6f}{5e-4:20.6f}", "/ANIM/ELEM/EPSP"]) + "\n")
    try:
        tool("starter", "-i", "D_0000.rad", "-np", "1", cwd=work)
        tool("engine", "-i", "D_0001.rad", "-nt", "4", cwd=work)
        tool("th_to_csv", "DT01", cwd=work)
    except subprocess.SubprocessError as exc:
        return {"h": h, "o": oname, "error": str(exc)[:200]}
    aud = ea.inspect_t01_energy_balance(work / "DT01.csv", raw["c_tot_n_s_mm"])
    sh = ea.evaluate_cushion_and_eggshell(aud, bay, float(st["effective_crush_stroke_mm"]), cs, egg_mass_g=EGG_G)
    with open(work / "DT01.csv") as f:
        rd = csv.reader(f)
        head = next(rd)
        a = np.array([[float(x) for x in r] for r in rd if r])
    return {"h": h, "o": oname, "aud": aud, "sh": sh, "head": head, "th": a, "work": work, "nb": nb}


def post(r: dict, d_mm: float, mat: dict) -> dict:
    """Egg clearance and strut strain from the motion frames and beam force histories."""
    w = r["work"]
    gap, overlap = np.inf, False
    for a in sorted(p for p in w.glob("DA*") if not p.suffix):
        ln = tool("anim_to_vtk", a.name, cwd=w).split("\n")
        ip, ic = (next(k for k, x in enumerate(ln) if x.startswith(s)) for s in ("POINTS", "CELLS"))
        n, m = int(ln[ip].split()[1]), int(ln[ic].split()[1])
        p = np.array([[float(q) for q in x.split()] for x in ln[ip + 1 : ip + 1 + n]])
        two = [[int(q) for q in x.split()] for x in ln[ic + 1 : ic + 1 + m]]
        two = [c for c in two if len(c) == 3]
        egg = two[-1][2]
        b = np.array([c[1:] for c in two[:-12]])
        s = np.linspace(0, 1, 21)[None, :, None]
        q = (p[b[:, 0]][:, None] * (1 - s) + p[b[:, 1]][:, None] * s - p[egg]).reshape(-1, 3)
        gap = min(gap, float(np.linalg.norm(q, axis=1).min()) - d_mm / 2 - 21.5)
        overlap |= bool((((q / [21.5, 21.5, 28.5]) ** 2).sum(1) < 1).any())
    k = next(i for i, x in enumerate(ln) if x.startswith("SCALARS 1DELEM_Plastic_Strain"))
    vals = [float(x) for x in ln[k + 2 : k + 2 + m]]
    j = next(i for i, x in enumerate(ln) if x.startswith("SCALARS ELEMENT_ID"))
    by_id = dict(zip((int(x) for x in ln[j + 2 : j + 2 + m]), vals))  # the solver reorders elements
    epsp = np.array([by_id[i] for i in range(1, r["nb"] + 1)])  # accumulated, so the last frame holds the peak
    i0 = next(i for i, x in enumerate(r["head"]) if x.startswith("BEAMS"))
    f = r["th"][:, i0 : i0 + 8 * r["nb"]].reshape(len(r["th"]), r["nb"], 8)  # OFF F1 F2 F3 M1 M2 M3 IE
    fa, fi = ea._polygon_section_factors(12)
    rad = d_mm / 2
    sig = np.abs(f[:, :, 1]) / (fa * np.pi * rad**2) + np.hypot(f[:, :, 5], f[:, :, 6]) * rad / (fi * np.pi * rad**4 / 4)
    strain = 100 * (np.minimum(sig.max(0), 1.7 * mat["yield_strength_compression_mpa"]["nominal"]) / mat["youngs_modulus_z_mpa"]["nominal"] + 2.36 * epsp)
    el = mat["elongation_at_break_pct"]
    return {"gap_mm": round(gap, 1), "egg_hit": overlap or gap < 0, "max_strain_pct": round(float(strain.max()), 2),
            "struts_over_nominal": int(np.unique(np.where(strain > el["nominal"])[0] // 2).size),
            "struts_over_min": int(np.unique(np.where(strain > el["min"])[0] // 2).size)}


def symmetric_cushion_nodes(graph) -> None:
    """The 4-cell cage has 12 equally near nodes for the last 6 cushion arms; nudge 3 opposite pairs so the pick is balanced."""
    c = graph.nodes.mean(0)
    for v in ((1, 1, 0), (0, 1, 1), (1, 0, -1)):
        for sg in (1, -1):
            t = c + sg * 60.0 * np.array(v)
            i = int(np.argmin(np.linalg.norm(graph.nodes - t, axis=1)))
            graph.nodes[i] = c + (graph.nodes[i] - c) * (1 - 1e-5)


def sweep(job) -> None:
    cells, d, mk, mats = job
    mat = mats[mk]
    cage, g, st, cfg = geometry(d, cells)
    if cells == 4:
        symmetric_cushion_nodes(g)
    cage_g = cage.volume() * 1e-3 * mat["density_g_cm3"]["nominal"] * 0.97
    cs = dict(ea.CUSHION_SPECS["tensegrity"])
    cs["tpu_plateau_n"] *= PSCALE
    cs["k_tpu_n_per_mm"] *= PSCALE
    cradle = cs["mass_tpu_g"] * (0.45 + 0.55 * PSCALE**0.67)
    total = cage_g + cradle + FIT_G + ADH_G + EGG_G
    for h in HEIGHTS:
        rows = []
        for o, rot in CANONICAL_ORIENTATIONS + OBLIQUE_ORIENTATIONS:
            r = drop(cage_g, g, st, cfg, mat, cs, cradle, h, o, rot, WORK / f"{cells}_{d}_{mk}_{h}_{o}")
            if "error" in r:
                rows.append({"o": o, "error": r["error"]})
                continue
            rows.append({"o": o, "egg_ok_pct": r["sh"]["mc_P_intact_pct"], "bottomed": r["sh"]["cushion_bottomed_out"], "G": r["sh"]["effective_peak_G"],
                         "crush_mm": r["aud"]["cage_crush_stroke_mm"], "energy_gain_pct": r["aud"]["non_physical_energy_gain_pct"], **post(r, d, mat)})
            shutil.rmtree(r["work"], ignore_errors=True)
        good = [x for x in rows if "error" not in x]
        rec = {"cells": cells, "d_mm": d, "mat": mk, "h_ft": h, "cage_g": round(cage_g, 1), "total_g": round(total, 1), "score_if_ok": round(h / total, 4),
               "errors": len(rows) - len(good), "egg_ok": bool(good) and len(good) == 6 and all(x["egg_ok_pct"] >= 85 and not x["bottomed"] for x in good),
               "egg_hit": any(x["egg_hit"] for x in good), "max_strain_pct": max((x["max_strain_pct"] for x in good), default=None),
               "struts_broken": max((x["struts_over_nominal"] for x in good), default=None),
               "struts_broken_weak_batch": max((x["struts_over_min"] for x in good), default=None), "rows": rows}
        with OUT.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(rec) + "\n")
        print({k: v for k, v in rec.items() if k != "rows"}, "G", max((x["G"] for x in good), default=0), "gap", min((x["gap_mm"] for x in good), default=0), flush=True)
        if not rec["egg_ok"] or rec["egg_hit"]:
            break




if __name__ == "__main__":
    mats = json.loads((ROOT / "materials/materials_db.json").read_text(encoding="utf-8"))["materials"]
    for k, v in mats.items():
        v["id"] = k
    for cells in (5, 4):
        for d in (1.8, 2.2, 2.6):
            c, g, st, cfg = geometry(d, cells)
            L = np.linalg.norm(g.nodes[g.edges[:, 1]] - g.nodes[g.edges[:, 0]], axis=1)
            bb = c.bounding_box()
            print(cells, d, "struts", len(g.edges), "nodes", len(g.nodes), "L", L.min().round(1), L.max().round(1), "size", round(bb[3] - bb[0], 1),
                  {m: round(c.volume() * 1e-3 * mats[m]["density_g_cm3"]["nominal"] * 0.97, 1) for m in ("PLA_STD", "PETG")}, "nearest", np.sort(np.linalg.norm(g.nodes - 120, axis=1))[[0, 11, 12]].round(1))
    jobs = [(c, d, m, mats) for c in (5, 4) for d in (1.8, 2.2, 2.6) for m in ("PLA_STD", "PETG")]
    OUT.unlink(missing_ok=True)
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(sweep, jobs))
