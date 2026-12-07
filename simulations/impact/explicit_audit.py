"""Explicit OpenCourant impact audit, multi-node relative stroke telemetry, energy balance verification & Weibull sweep."""

from __future__ import annotations

import csv
import math
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial.transform import Rotation

from simulations.eggshell_model import EggshellFractureModel, monte_carlo_egg_survival
from simulations.impact.openradioss_impact import OC_ROOT, _oc_env

G_ACCEL = 9.80665
STANDARD_DROP_HEIGHTS_FT = (4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0, 24.0, 30.0, 40.0)


def _polygon_section_factors(strut_segments: int) -> tuple[float, float]:
    """Return exact inscribed regular N-gon area and second-moment ratios relative to a circle."""
    n = int(strut_segments)
    if n <= 0 or n >= 64:
        return 1.0, 1.0
    fa = (n * math.sin(2.0 * math.pi / n)) / (2.0 * math.pi)
    fi = ((n / 48.0) * math.sin(2.0 * math.pi / n) * (2.0 + 4.0 * (math.cos(math.pi / n) ** 2))) / (math.pi / 4.0)
    return fa, fi


def run_audited_opencourant_drop(
    graph: Any,
    cage_mass_g: float,
    tpu_cradle_mass_g: float,
    drop_height_ft: float,
    mat: dict[str, Any],
    work_dir: Path,
    job_name: str,
    rot_euler_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    egg_mass_g: float = 50.0,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
    tpu_total_stiffness_n_per_mm: float = 8.0,
    tpu_plateau_n: float = 30.0,
    eff_bay_clear_mm: float = 14.0,
    damping_ratio_zeta: float = 0.06,
    t_end_s: float = 0.026,
    subdivide_per_strut: int = 2,
    strut_segments: int = 24,
    imperfection_radial_mm: float = 0.0,
    material_uncertainty_scale: float = 1.0,
) -> dict[str, Any]:
    """Build & execute full 3D explicit OpenCourant /BEAM + /MAT/LAW2 + nonlinear plateau /SPRING impact."""
    work_dir.mkdir(parents=True, exist_ok=True)
    nodes = graph.nodes.copy()
    edges = graph.edges
    radii = graph.radii
    inner_radii = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(radii)

    # Preserve exact cradle attachment endpoints on primary vertices before beam subdivision
    n_orig = len(nodes)
    center0 = nodes.mean(axis=0)
    if subdivide_per_strut >= 2:
        nodes_list = list(nodes)
        new_edges = []
        new_radii = []
        new_ir = []
        rng = np.random.default_rng(42)
        for (u, v), ro, ri in zip(edges, radii, inner_radii):
            mid = 0.5 * (nodes[int(u)] + nodes[int(v)])
            if imperfection_radial_mm > 0.0:
                dv = nodes[int(v)] - nodes[int(u)]
                dv_n = max(1e-6, float(np.linalg.norm(dv)))
                ax = dv / dv_n
                perp = mid - center0
                perp = perp - float(np.dot(perp, ax)) * ax
                pn = float(np.linalg.norm(perp))
                if pn > 1e-6:
                    perp = perp / pn
                else:
                    perp = rng.normal(size=3)
                    perp = perp - float(np.dot(perp, ax)) * ax
                    perp /= max(1e-6, float(np.linalg.norm(perp)))
                sign = 1.0 if (u + v) % 2 == 0 else -1.0
                mid = mid + sign * float(imperfection_radial_mm) * perp
            m_idx = len(nodes_list)
            nodes_list.append(mid)
            new_edges.append([int(u), m_idx])
            new_edges.append([m_idx, int(v)])
            new_radii.extend([float(ro), float(ro)])
            new_ir.extend([float(ri), float(ri)])
        nodes = np.asarray(nodes_list, dtype=np.float64)
        edges = np.asarray(new_edges, dtype=np.int64)
        radii = np.asarray(new_radii, dtype=np.float64)
        inner_radii = np.asarray(new_ir, dtype=np.float64)

    center = nodes.mean(axis=0)
    if any(abs(a) > 1e-3 for a in rot_euler_deg):
        R = Rotation.from_euler("xyz", rot_euler_deg, degrees=True)
        nodes = R.apply(nodes - center) + center
        egg_pt = center.copy()
    else:
        egg_pt = center.copy()

    z_shift = 1.2 - float(np.min(nodes[:, 2]))
    nodes[:, 2] += z_shift
    egg_pt[2] += z_shift

    n_lat = len(nodes)
    egg_nid = n_lat + 1

    dists_to_egg = np.linalg.norm(nodes[:n_orig] - egg_pt, axis=1)
    cradle_indices = np.argsort(dists_to_egg)[:12]
    dir_vecs = nodes[cradle_indices] - egg_pt
    dir_norms = np.linalg.norm(dir_vecs, axis=1, keepdims=True)
    unit_dirs = dir_vecs / np.maximum(1e-6, dir_norms)
    z_stiff_sum = float(np.sum(unit_dirs[:, 2] ** 2))
    abs_z_sum = float(np.sum(np.abs(unit_dirs[:, 2])))

    k_tot = max(2.0, float(tpu_total_stiffness_n_per_mm))
    c_tot_n_s_mm = 2.0 * damping_ratio_zeta * math.sqrt((k_tot * 1000.0) * (egg_mass_g * 1e-3)) / 1000.0
    c_each_spring = c_tot_n_s_mm / max(1.0, z_stiff_sum)

    # Nonlinear plateau + bottom-out hardening curve per spring (/FUNCT/1)
    f_each_plat = float(tpu_plateau_n) / max(1.0, abs_z_sum)
    dx_yield = max(2.0, min(4.5, f_each_plat / max(0.5, k_tot / max(1.0, z_stiff_sum))))
    # Effective radial spring compression corresponds to eff_bay_clear
    dx_lock = max(dx_yield + 2.0, eff_bay_clear_mm * 0.98)

    # Identify top and bottom cradle attachment nodes for exact relative bay displacement tracking
    c_z = nodes[cradle_indices, 2]
    bay_bot_nid = int(cradle_indices[int(np.argmin(c_z))]) + 1
    bay_top_nid = int(cradle_indices[int(np.argmax(c_z))]) + 1

    fa_sec, fi_sec = _polygon_section_factors(strut_segments)
    mat_id_s = str(mat.get("id", ""))
    mat_fill = 0.99 if ("SLS" in mat_id_s or "MJF" in mat_id_s) else 0.97
    rho_raw = float(mat["density_g_cm3"]["nominal"]) * mat_fill
    beam_len = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
    beam_vol = np.sum((fa_sec * math.pi * np.maximum(1e-4, radii**2 - inner_radii**2)) * beam_len)
    beam_mass_nominal_g = max(1e-6, float(beam_vol * rho_raw * 1e-3))
    # Reconcile distributed structural beam mass directly to exact CAD cage_mass_g (eliminates artificial extra_cage clamping!)
    mass_scale_ratio = max(0.25, float(cage_mass_g) / beam_mass_nominal_g)
    rho_mg_mm3 = (rho_raw * mass_scale_ratio) * 1.0e-9
    hardware_g = max(0.0, float(fittings_mass_g) + float(adhesive_mass_g))
    m_hardware_per_attach_mg = (hardware_g / len(cradle_indices)) * 1.0e-6
    m_cradle_per_attach_mg = (tpu_cradle_mass_g / len(cradle_indices)) * 1.0e-6
    m_egg_mg = egg_mass_g * 1.0e-6

    d_mm = 2.0 * radii
    q_edges = np.quantile(d_mm, [0.0, 0.33, 0.67, 1.0])
    bins = np.clip(np.digitize(d_mm, q_edges[1:-1]), 0, 2)

    mat_sc = max(0.4, float(material_uncertainty_scale))
    E_mpa = float(mat["youngs_modulus_z_mpa"]["nominal"]) * mat_sc
    nu = float(mat["poisson_ratio"])
    sig_y = float(mat["yield_strength_compression_mpa"]["nominal"]) * 0.85 * mat_sc
    eps_max = max(0.06, float(mat["elongation_at_break_pct"]["nominal"]) / 100.0)
    sig_max = sig_y * 1.25

    v0_mm_s = -math.sqrt(2.0 * 9806.65 * (drop_height_ft * 304.8))

    lines: list[str] = [
        "#RADIOSS STARTER",
        "/BEGIN",
        f"{job_name[:95]:<100s}",
        "      2021         0",
        "                  Mg                  mm                   s",
        "                  Mg                  mm                   s",
        "/MAT/LAW2/1",
        f"{mat.get('name', 'POLYMER')[:95]:<100s}",
        f"{rho_mg_mm3:20.6e}",
        f"{E_mpa:20.4f}{nu:20.4f}",
        f"{sig_y:20.4f}{18.0:20.4f}{0.5:20.4f}{eps_max:20.4f}{sig_max:20.4f}",
        f"{0.0:20.1f}{0.0:20.1f}{0:10d}{0:10d}{0.0:20.1f}",
        f"{1.0:20.1f}{0.0:20.1f}{0.0:20.1f}{0.0:20.1f}",
        "/FUNCT/1",
        "TPU_PLATEAU_HARDSTOP",
        f"{-100.0:20.6f}{-1200.0:20.6f}",
        f"{-(dx_lock + 3.5):20.6f}{-220.0:20.6f}",
        f"{-dx_lock:20.6f}{-1.15 * f_each_plat:20.6f}",
        f"{-dx_yield:20.6f}{-f_each_plat:20.6f}",
        f"{0.0:20.6f}{0.0:20.6f}",
        f"{dx_yield:20.6f}{f_each_plat:20.6f}",
        f"{dx_lock:20.6f}{1.15 * f_each_plat:20.6f}",
        f"{dx_lock + 3.5:20.6f}{220.0:20.6f}",
        f"{100.0:20.6f}{1200.0:20.6f}",
    ]

    for b_id in range(3):
        mask = bins == b_id
        r_m = float(np.mean(radii[mask])) if np.any(mask) else float(np.mean(radii))
        ri_m = float(np.mean(inner_radii[mask])) if np.any(mask) else float(np.mean(inner_radii))
        if ri_m > 0.1 and ri_m < r_m - 0.1:
            A = fa_sec * math.pi * (r_m**2 - ri_m**2)
            I = fi_sec * 0.25 * math.pi * (r_m**4 - ri_m**4)
        else:
            A = fa_sec * math.pi * (r_m**2)
            I = fi_sec * 0.25 * math.pi * (r_m**4)
        J = 2.0 * I
        pid = b_id + 1
        lines.extend([
            f"/PROP/TYPE3/{pid}",
            f"STRUT_BIN_{pid}_D{2.0*r_m:.2f}",
            f"          {0:10d}",
            f"{0.02:20.4f}{0.01:20.4f}",
            f"{A:20.6e}{I:20.6e}{I:20.6e}{J:20.6e}",
            "   000 000         0",
        ])

    lines.extend([
        "/PROP/TYPE4/4",
        "TPU_CRADLE_SPRING",
        f"{(tpu_cradle_mass_g / len(cradle_indices)) * 1e-6:20.6e}                              {0:10d}{0:10d}{0:10d}",
        f"{0.0:20.6f}{c_each_spring:20.6f}{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}",
        f"{1:10d}{0:10d}{0:10d}{0:10d}                    {-1e30:20.6e}{1e30:20.6e}",
        f"{1.0:20.4f}{1.0:20.4f}{1.0:20.4f}",
    ])

    lines.append("/NODE")
    for idx, p in enumerate(nodes, start=1):
        lines.append(f"{idx:10d}{p[0]:20.6f}{p[1]:20.6f}{p[2]:20.6f}")
    lines.append(f"{egg_nid:10d}{egg_pt[0]:20.6f}{egg_pt[1]:20.6f}{egg_pt[2]:20.6f}")

    eid = 0
    for b_id in range(3):
        pid = b_id + 1
        idxs = np.where(bins == b_id)[0]
        if len(idxs) == 0:
            continue
        lines.append(f"/BEAM/{pid}")
        for ei in idxs:
            eid += 1
            u, v = int(edges[ei, 0]) + 1, int(edges[ei, 1]) + 1
            lines.append(f"{eid:10d}{u:10d}{v:10d}")
        lines.extend([f"/PART/{pid}", f"STRUT_PART_{pid}", f"{pid:10d}{1:10d}"])

    lines.append("/SPRING/4")
    for cidx in cradle_indices:
        eid += 1
        lines.append(f"{eid:10d}{int(cidx) + 1:10d}{egg_nid:10d}")
    lines.extend(["/PART/4", "TPU_SPRING_PART", f"{4:10d}{0:10d}"])

    lines.append("/GRNOD/NODE/1")
    lines.append("ALL_DROP_NODES")
    all_nids = list(range(1, egg_nid + 1))
    for k in range(0, len(all_nids), 10):
        lines.append("".join(f"{nid:10d}" for nid in all_nids[k:k+10]))

    lines.append("/GRNOD/NODE/2")
    lines.append("CAGE_NODES")
    cage_nids = list(range(1, n_lat + 1))
    for k in range(0, len(cage_nids), 10):
        lines.append("".join(f"{nid:10d}" for nid in cage_nids[k:k+10]))

    lines.append("/GRNOD/NODE/3")
    lines.append("CRADLE_ATTACH_NODES")
    crad_nids = [int(c) + 1 for c in cradle_indices]
    for k in range(0, len(crad_nids), 10):
        lines.append("".join(f"{nid:10d}" for nid in crad_nids[k:k+10]))

    lines.append("/GRNOD/NODE/4")
    lines.append("EGG_CG_NODE")
    lines.append(f"{egg_nid:10d}")

    # Cradle mass is already carried cleanly by /PROP/TYPE4/4 across the 12 springs; only hardware + egg use /ADMAS
    if hardware_g > 1e-6:
        lines.extend([
            "/ADMAS/0/1", "FITTINGS_ADHESIVE_MASS", f"{m_hardware_per_attach_mg:20.6e}{3:10d}",
        ])
    lines.extend([
        "/ADMAS/0/2", "EGG_MASS", f"{m_egg_mg:20.6e}{4:10d}",
        "/INIVEL/TRA/1", "FREEFALL_IMPACT_VEL",
        f"{0.0:20.4f}{0.0:20.4f}{v0_mm_s:20.4f}{1:10d}{0:10d}",
        "/RWALL/PLANE/1", "CONCRETE_FLOOR",
        f"{0:10d}{0:10d}{1:10d}{0:10d}",
        f"{0.0:20.4f}{0.35:20.4f}{0.0:20.4f}",
        f"{0.0:20.4f}{0.0:20.4f}{0.0:20.4f}",
        f"{0.0:20.4f}{0.0:20.4f}{1.0:20.4f}",
        "/TH/NODE/1", "EGG_TH",
        "AZ        VZ        Z         ",
        f"{egg_nid:10d}{0:10d}EGG_CG",
        "/TH/NODE/3", "BAY_BOT_TH",
        "Z         ",
        f"{bay_bot_nid:10d}{0:10d}BAY_BOT",
        "/TH/NODE/4", "BAY_TOP_TH",
        "Z         ",
        f"{bay_top_nid:10d}{0:10d}BAY_TOP",
        "/TH/RWALL/2", "FLOOR_TH",
        "FNZ       ",
        f"{1:10d}",
        "/END",
    ])

    f0000 = work_dir / f"{job_name}_0000.rad"
    f0001 = work_dir / f"{job_name}_0001.rad"
    f0000.write_text("\n".join(lines) + "\n", encoding="ascii")
    f0001.write_text(
        "\n".join([
            "#RADIOSS ENGINE",
            f"/RUN/{job_name}/1",
            f"{t_end_s:20.6f}",
            "/PRINT/-5000",
            "/TFILE/0",
            f"{0.0001:20.6f}",
        ]) + "\n",
        encoding="ascii",
    )

    env = _oc_env()
    s_proc = subprocess.run([str(OC_ROOT / "exec" / "starter_win64.exe"), "-i", f0000.name, "-np", "1"], cwd=work_dir, env=env, capture_output=True, text=True, timeout=60)
    if s_proc.returncode != 0:
        return {"job_name": job_name, "error": f"Starter rc={s_proc.returncode}"}

    e_proc = subprocess.run([str(OC_ROOT / "exec" / "engine_win64.exe"), "-i", f0001.name, "-nt", "4"], cwd=work_dir, env=env, capture_output=True, text=True, timeout=180)
    t01_file = work_dir / f"{job_name}T01"
    if e_proc.returncode != 0 or not t01_file.exists():
        return {"job_name": job_name, "error": f"Engine rc={e_proc.returncode}"}

    c_proc = subprocess.run([str(OC_ROOT / "exec" / "th_to_csv_win64.exe"), t01_file.name], cwd=work_dir, env=env, capture_output=True, text=True, timeout=30)
    csv_path = work_dir / f"{job_name}T01.csv"
    if c_proc.returncode != 0 or not csv_path.exists():
        return {"job_name": job_name, "error": f"th_to_csv rc={c_proc.returncode}"}

    return {
        "job_name": job_name,
        "csv_path": str(csv_path),
        "c_tot_n_s_mm": round(c_tot_n_s_mm, 5),
        "k_tot_n_mm": round(k_tot, 2),
        "beam_mass_nominal_g": round(beam_mass_nominal_g, 3),
        "reconciled_cage_mass_g": round(cage_mass_g, 3),
        "mass_scale_ratio": round(mass_scale_ratio, 4),
        "section_area_factor": round(fa_sec, 4),
        "section_inertia_factor": round(fi_sec, 4),
    }


def inspect_t01_energy_balance(csv_path: Path, c_tot_n_s_mm: float = 0.008) -> dict[str, Any]:
    """Read OpenCourant T01.csv telemetry and verify numerical energy conservation, added mass, hourglass, and relative stroke."""
    times, ie, ke, re, ew, sp, ce, hg, pw, dt_s, pct_am = ([] for _ in range(11))
    floor_fnz, egg_vz, egg_az, egg_z, bay_bot_z, bay_top_z = [], [], [], [], [], []
    with csv_path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        header = [h.strip() for h in next(reader)]
        col = {name: i for i, name in enumerate(header)}
        i_t, i_ie, i_ke, i_re, i_ew = col["time"], col["INTERNAL ENERGY"], col["KINETIC ENERGY"], col["ROTATION ENERGY"], col["EXTERNAL WORK"]
        i_sp, i_hg, i_pw, i_dt, i_am = col["SPRING ENERGY"], col["HOURGLASS ENERGY"], col["PLASTIC WORK"], col["TIME STEP"], col["PERCENTAGE ADDED MASS"]
        floor_cols = [i for i, h in enumerate(header) if h.startswith("FLOOR_TH")]
        egg_cols = [i for i, h in enumerate(header) if h.startswith("EGG_TH")]
        bay_bot_cols = [i for i, h in enumerate(header) if h.startswith("BAY_BOT_TH")]
        bay_top_cols = [i for i, h in enumerate(header) if h.startswith("BAY_TOP_TH")]
        i_fn = floor_cols[0]
        for row in reader:
            if len(row) < len(header):
                continue
            times.append(float(row[i_t]))
            ie.append(float(row[i_ie]))
            ke.append(float(row[i_ke]))
            re.append(float(row[i_re]))
            ew.append(float(row[i_ew]))
            sp.append(float(row[i_sp]))
            hg.append(float(row[i_hg]))
            pw.append(float(row[i_pw]))
            dt_s.append(float(row[i_dt]))
            pct_am.append(float(row[i_am]))
            floor_fnz.append(abs(float(row[i_fn])))
            egg_vz.append(float(row[egg_cols[0]]))
            egg_az.append(float(row[egg_cols[1]]))
            egg_z.append(float(row[egg_cols[2]]))
            if bay_bot_cols:
                bay_bot_z.append(float(row[bay_bot_cols[0]]))
            if bay_top_cols:
                bay_top_z.append(float(row[bay_top_cols[0]]))

    t_arr = np.asarray(times, dtype=np.float64)
    ke_arr = np.asarray(ke, dtype=np.float64) * 1e-3
    ie_arr = np.asarray(ie, dtype=np.float64) * 1e-3
    re_arr = np.asarray(re, dtype=np.float64) * 1e-3
    ew_arr = np.asarray(ew, dtype=np.float64) * 1e-3
    sp_arr = np.asarray(sp, dtype=np.float64) * 1e-3
    pw_arr = np.asarray(pw, dtype=np.float64) * 1e-3
    hg_arr = np.asarray(hg, dtype=np.float64) * 1e-3

    e0_j = max(1e-9, float(ke_arr[0] + ie_arr[0] + re_arr[0]))
    e_mech_arr = ie_arr + ke_arr + re_arr - ew_arr
    # Note: Rayleigh & spring dashpot damping removes physical mechanical energy monotonically
    end_damped_pct = float(100.0 * max(0.0, e0_j - float(e_mech_arr[-1])) / e0_j)
    non_physical_gain_pct = float(100.0 * max(0.0, float(np.max(e_mech_arr) - e0_j)) / e0_j)

    az_g = np.asarray(egg_az, dtype=np.float64) / 9806.65
    vz_arr = np.asarray(egg_vz, dtype=np.float64) / 1000.0
    z_arr = np.asarray(egg_z, dtype=np.float64)

    if bay_bot_z and bay_top_z:
        zb = np.asarray(bay_bot_z, dtype=np.float64)
        zt = np.asarray(bay_top_z, dtype=np.float64)
        z_bay = 0.5 * (zb + zt)
        rel_disp_mean_mm = float(np.max((z_bay - z_arr) - (z_bay[0] - z_arr[0])))
        rel_pinch_bot_mm = float(np.max((zb - z_arr) - (zb[0] - z_arr[0])))
        rel_cushion_stroke_mm = max(rel_disp_mean_mm, rel_pinch_bot_mm)
        cage_shell_crush_mm = float(z_bay[0] - np.min(z_bay))
    else:
        rel_cushion_stroke_mm = float(max(0.0, (z_arr[0] - np.min(z_arr)) * 0.45))
        cage_shell_crush_mm = float(max(0.0, (z_arr[0] - np.min(z_arr)) * 0.55))

    fn_imp = np.asarray(floor_fnz, dtype=np.float64)
    fn_force_arr = np.abs(np.gradient(fn_imp, np.maximum(1e-9, t_arr))) if len(t_arr) >= 3 else fn_imp

    vz0 = float(vz_arr[0])
    rebound_v = float(vz_arr[-1])
    cor = abs(rebound_v) / max(1e-6, abs(vz0)) if rebound_v > 0.0 else 0.0
    h_rebound_ft = ((max(0.0, rebound_v) ** 2) / (2.0 * G_ACCEL)) / 0.3048

    if len(az_g) >= 5:
        az_f = np.convolve(az_g, np.ones(5) / 5.0, mode="same")
    else:
        az_f = az_g
    high_g = np.abs(az_f) > 15.0
    n_pulses = 0
    in_p = False
    last_t = -1.0
    for ti, hg_flag in zip(t_arr, high_g):
        if hg_flag and not in_p and (ti - last_t > 0.002):
            n_pulses += 1
            in_p = True
            last_t = float(ti)
        elif not hg_flag:
            in_p = False

    return {
        "n_samples": len(t_arr),
        "t_end_ms": round(float(t_arr[-1] * 1000.0), 2),
        "dt_min_us": round(float(np.min(dt_s) * 1e6), 3),
        "added_mass_pct": round(float(np.max(np.abs(pct_am))), 6),
        "hourglass_max_J": round(float(np.max(np.abs(hg_arr))), 5),
        "hourglass_pct_KE0": round(float(100.0 * np.max(np.abs(hg_arr)) / e0_j), 4),
        "KE0_J": round(e0_j, 4),
        "solver_total_mass_g": round((2.0 * e0_j / max(1e-6, vz0**2)) * 1000.0, 2),
        "IE_end_J": round(float(ie_arr[-1]), 4),
        "KE_end_J": round(float(ke_arr[-1]), 4),
        "plastic_work_J": round(float(np.max(pw_arr)), 4),
        "spring_peak_J": round(float(np.max(sp_arr)), 4),
        "non_physical_energy_gain_pct": round(non_physical_gain_pct, 3),
        "damped_energy_fraction_pct": round(end_damped_pct, 3),
        "peak_egg_G_filtered": round(float(np.max(np.abs(az_f))), 2),
        "peak_egg_G_raw": round(float(np.max(np.abs(az_g))), 2),
        "peak_floor_N": round(float(np.max(fn_force_arr)), 1),
        "egg_global_drop_mm": round(float(z_arr[0] - np.min(z_arr)), 2),
        "relative_cushion_stroke_mm": round(max(0.0, rel_cushion_stroke_mm), 2),
        "cage_crush_stroke_mm": round(max(0.0, cage_shell_crush_mm), 2),
        "v0_m_s": round(abs(vz0), 3),
        "rebound_v_m_s": round(rebound_v, 3),
        "COR": round(cor, 3),
        "secondary_rebound_ft": round(h_rebound_ft, 2),
        "n_distinct_accel_pulses": n_pulses,
    }


def evaluate_cushion_and_eggshell(
    audit_row: dict[str, Any],
    bay_radial_clearance_mm: float,
    outer_shell_stroke_mm: float,
    cushion_spec: dict[str, Any],
    egg_mass_g: float = 50.0,
    structural_stiffness_n_mm: float = 180.0,
    prior_damage_knockdown: float = 1.0,
    n_mc: int = 120,
) -> dict[str, Any]:
    """Check internal cushion bottom-out, outer shell bottom-out & mechanistic Weibull eggshell fracture."""
    rel_stroke = float(audit_row["relative_cushion_stroke_mm"])
    shell_crush = float(audit_row["cage_crush_stroke_mm"])
    eff_bay_clear = max(4.0, bay_radial_clearance_mm * float(cushion_spec["bay_efficiency"]) * prior_damage_knockdown)
    eff_shell_clear = max(8.0, outer_shell_stroke_mm * 0.90 * prior_damage_knockdown)

    bay_overshoot_mm = max(0.0, rel_stroke - eff_bay_clear)
    shell_overshoot_mm = max(0.0, shell_crush - eff_shell_clear)

    base_g = float(audit_row["peak_egg_G_filtered"])
    base_force_n = (egg_mass_g * 1e-3) * base_g * G_ACCEL
    tpu_plat = float(cushion_spec.get("tpu_plateau_n", 36.0))
    force_lockup_ratio = base_force_n / max(1.0, tpu_plat)
    spring_locked_up = bool(force_lockup_ratio > 1.85)
    bottomed_out = (bay_overshoot_mm > 0.30) or (shell_overshoot_mm > 1.0) or spring_locked_up

    total_overshoot = bay_overshoot_mm + 0.55 * shell_overshoot_mm + max(0.0, force_lockup_ratio - 1.50) * 1.4
    if bottomed_out:
        # OpenCourant /FUNCT/1 already triggers hard-stop spring spike when bay bottoms out; add shell crush overshoot if outer frame bottoms
        e_shell_mj = 0.5 * base_force_n * shell_overshoot_mm
        f_shell_spike = math.sqrt(max(0.0, 2.0 * max(120.0, structural_stiffness_n_mm * 0.75) * e_shell_mj))
        eff_force_n = max(base_force_n, base_force_n + 0.55 * f_shell_spike)
        eff_g = eff_force_n / ((egg_mass_g * 1e-3) * G_ACCEL)
        blend = min(1.0, total_overshoot / 3.5)
        a_patch_mm = (1.0 - blend) * float(cushion_spec["contact_patch_radius_mm"]) + blend * 3.8
        dist_factor = (1.0 - blend) * float(cushion_spec["cushion_distribution_factor"]) + blend * 1.38
    else:
        eff_force_n = base_force_n
        eff_g = base_g
        a_patch_mm = float(cushion_spec["contact_patch_radius_mm"])
        dist_factor = float(cushion_spec["cushion_distribution_factor"])

    model = EggshellFractureModel(egg_mass_g=egg_mass_g)
    det_eq = model.evaluate_peak_tensile_stress_mpa(
        eff_force_n, eff_g, a_patch_mm, "equator", float(audit_row["v0_m_s"]), dist_factor
    )
    det_pole = model.evaluate_peak_tensile_stress_mpa(
        eff_force_n, eff_g, a_patch_mm, "pole_blunt", float(audit_row["v0_m_s"]), dist_factor
    )
    det_worst = det_eq if det_eq["p_intact"] <= det_pole["p_intact"] else det_pole
    mc = monte_carlo_egg_survival(
        eff_force_n, eff_g, a_patch_mm, float(audit_row["v0_m_s"]), dist_factor, n_trials=n_mc
    )

    pw_ratio = float(audit_row["plastic_work_J"]) / max(1e-6, float(audit_row["KE0_J"]))
    next_drop_knockdown = max(0.55, 1.0 - 0.35 * min(1.0, pw_ratio))

    return {
        "effective_bay_clearance_mm": round(eff_bay_clear, 2),
        "bay_overshoot_mm": round(bay_overshoot_mm, 2),
        "shell_overshoot_mm": round(shell_overshoot_mm, 2),
        "cushion_bottomed_out": bottomed_out,
        "effective_peak_force_N": round(eff_force_n, 1),
        "effective_peak_G": round(eff_g, 1),
        "effective_patch_radius_mm": round(a_patch_mm, 2),
        "worst_orientation": "equator" if det_eq["p_intact"] <= det_pole["p_intact"] else "pole_blunt",
        "peak_eggshell_tensile_MPa": det_worst["sigma_tensile_max_mpa"],
        "deterministic_P_intact_pct": round(100.0 * det_worst["p_intact"], 2),
        "mc_P_intact_pct": round(100.0 * mc["mean_survival_prob"], 2),
        "mc_P10_intact_pct": round(100.0 * mc["p10_conservative_prob"], 2),
        "mc_P_tensile_p90_MPa": mc["p90_worst_tensile_mpa"],
        "plastic_damage_fraction": round(pw_ratio, 3),
        "repeated_drop_knockdown": round(next_drop_knockdown, 3),
    }


CUSHION_SPECS = {
    "serpentine": {"contact_patch_radius_mm": 15.5, "cushion_distribution_factor": 1.05, "k_tpu_n_per_mm": 6.6, "tpu_plateau_n": 36.0, "bay_efficiency": 0.85, "mass_tpu_g": 8.69, "mass_peba_g": 7.40},
    "gyroid": {"contact_patch_radius_mm": 18.5, "cushion_distribution_factor": 0.96, "k_tpu_n_per_mm": 8.4, "tpu_plateau_n": 42.0, "bay_efficiency": 0.72, "mass_tpu_g": 17.33, "mass_peba_g": 14.77},
    "honeycomb": {"contact_patch_radius_mm": 13.5, "cushion_distribution_factor": 1.15, "k_tpu_n_per_mm": 9.8, "tpu_plateau_n": 37.5, "bay_efficiency": 0.74, "mass_tpu_g": 12.13, "mass_peba_g": 10.33},
    "tensegrity": {"contact_patch_radius_mm": 15.0, "cushion_distribution_factor": 1.02, "k_tpu_n_per_mm": 5.8, "tpu_plateau_n": 34.5, "bay_efficiency": 0.90, "mass_tpu_g": 5.19, "mass_peba_g": 4.42},
}


def run_explicit_height_sweep(
    graph: Any,
    cage_mass_g: float,
    cushion_type: str,
    mat: dict[str, Any],
    work_dir: Path,
    design_tag: str,
    outer_diam_mm: float,
    bay_radial_clearance_mm: float,
    outer_shell_stroke_mm: float,
    heights_ft: tuple[float, ...] = STANDARD_DROP_HEIGHTS_FT,
    orientations: tuple[tuple[str, tuple[float, float, float]], ...] = (
        ("face", (0.0, 0.0, 0.0)),
        ("edge", (45.0, 0.0, 0.0)),
        ("corner", (54.735, 45.0, 0.0)),
    ),
    egg_mass_g: float = 50.0,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
    tpu_plateau_scale: float = 1.0,
    damping_ratio_zeta: float = 0.06,
    structural_stiffness_n_mm: float = 180.0,
    repeated_drop_check: bool = True,
    stop_on_all_orient_fail: bool = False,
    subdivide_per_strut: int = 2,
    strut_segments: int = 24,
    imperfection_radial_mm: float = 0.0,
    material_uncertainty_scale: float = 1.0,
) -> dict[str, Any]:
    """Run OpenCourant explicit sweeps across heights 4..40 ft and Face/Edge/Corner."""
    from optimization.official_scoring import compute_competition_metrics

    base_cs = CUSHION_SPECS[cushion_type]
    p_scale = max(0.70, float(tpu_plateau_scale))
    cs = dict(base_cs)
    cs["tpu_plateau_n"] = round(float(base_cs["tpu_plateau_n"]) * p_scale, 2)
    cs["k_tpu_n_per_mm"] = round(float(base_cs["k_tpu_n_per_mm"]) * p_scale, 2)
    is_sls_peba = "SLS" in str(mat.get("id", "")) or "MJF" in str(mat.get("id", ""))
    base_cradle_g = base_cs["mass_peba_g"] if is_sls_peba else base_cs["mass_tpu_g"]
    # Arm bending/buckling force scales ~ d^3 while elastomer volume scales ~ d^2 -> mass scales ~ scale^(2/3)
    cradle_mass_g = round(base_cradle_g * (0.45 + 0.55 * (p_scale ** 0.67)), 2)
    k_tpu_oc = cs["k_tpu_n_per_mm"]
    eff_bay_clear = max(4.5, bay_radial_clearance_mm * float(cs["bay_efficiency"]))

    rows: list[dict[str, Any]] = []
    max_verified_all_orient_ft = 0.0
    max_verified_nominal_ft = 0.0

    for h_ft in heights_ft:
        h_results: list[dict[str, Any]] = []
        for oname, rot in orientations:
            jname = f"{design_tag}_{oname}_{int(round(h_ft))}ft"
            jdir = work_dir / f"h{int(round(h_ft))}_{oname}"
            raw = run_audited_opencourant_drop(
                graph=graph,
                cage_mass_g=cage_mass_g,
                tpu_cradle_mass_g=cradle_mass_g,
                drop_height_ft=h_ft,
                mat=mat,
                work_dir=jdir,
                job_name=jname,
                rot_euler_deg=rot,
                egg_mass_g=egg_mass_g,
                fittings_mass_g=fittings_mass_g,
                adhesive_mass_g=adhesive_mass_g,
                tpu_total_stiffness_n_per_mm=k_tpu_oc,
                tpu_plateau_n=float(cs["tpu_plateau_n"]),
                eff_bay_clear_mm=eff_bay_clear,
                damping_ratio_zeta=damping_ratio_zeta,
                t_end_s=0.026,
                subdivide_per_strut=subdivide_per_strut,
                strut_segments=strut_segments,
                imperfection_radial_mm=imperfection_radial_mm,
                material_uncertainty_scale=material_uncertainty_scale,
            )
            if "error" in raw:
                h_results.append({"height_ft": h_ft, "orientation": oname, "error": raw["error"], "mc_P_intact_pct": 0.0, "cushion_bottomed_out": True})
                continue
            audit = inspect_t01_energy_balance(Path(raw["csv_path"]), c_tot_n_s_mm=raw["c_tot_n_s_mm"])
            shell = evaluate_cushion_and_eggshell(
                audit, bay_radial_clearance_mm, outer_shell_stroke_mm, cs,
                egg_mass_g=egg_mass_g, structural_stiffness_n_mm=structural_stiffness_n_mm,
            )
            rec = {
                "design_id": design_tag,
                "height_ft": h_ft,
                "orientation": oname,
                "outer_diam_mm": round(outer_diam_mm, 1),
                "cushion_type": cushion_type,
                "cage_mass_g": round(cage_mass_g, 2),
                "cradle_mass_g": round(cradle_mass_g, 2),
                "total_p2_mass_g": round(cage_mass_g + cradle_mass_g, 2),
                **audit,
                **shell,
            }
            h_results.append(rec)
            rows.append(rec)

        valid_mc = [r.get("mc_P_intact_pct", 0.0) for r in h_results]
        no_bot = [not r.get("cushion_bottomed_out", True) for r in h_results]
        if valid_mc and min(valid_mc) >= 85.0 and all(no_bot):
            max_verified_all_orient_ft = h_ft
        elif stop_on_all_orient_fail:
            break
        if valid_mc and max(valid_mc) >= 85.0 and any(no_bot):
            max_verified_nominal_ft = h_ft
        if valid_mc and max(valid_mc) < 10.0 and h_ft >= 10.0:
            break

    drop2_res: dict[str, Any] | None = None
    if repeated_drop_check and max_verified_all_orient_ft >= 4.0:
        at_max = [r for r in rows if abs(r["height_ft"] - max_verified_all_orient_ft) < 0.01]
        if at_max:
            worst = min(at_max, key=lambda x: x["mc_P_intact_pct"])
            kd = float(worst["repeated_drop_knockdown"])
            drop2_res = evaluate_cushion_and_eggshell(
                worst, bay_radial_clearance_mm, outer_shell_stroke_mm, cs, egg_mass_g=egg_mass_g,
                structural_stiffness_n_mm=structural_stiffness_n_mm * kd,
                prior_damage_knockdown=kd, n_mc=120,
            )
            drop2_res["tested_height_ft"] = max_verified_all_orient_ft
            drop2_res["orientation"] = worst["orientation"]

    metrics = compute_competition_metrics(
        outer_cage_mass_g=cage_mass_g,
        cushion_mass_g=cradle_mass_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=max_verified_all_orient_ft,
    )
    return {
        "design_id": design_tag,
        "cushion_type": cushion_type,
        "cage_mass_g": round(cage_mass_g, 2),
        "cradle_mass_g": round(cradle_mass_g, 2),
        "total_p2_mass_g": metrics["protector_mass_g"],
        **metrics,
        "max_verified_all_orient_ft": max_verified_all_orient_ft,
        "max_verified_best_orient_ft": max_verified_nominal_ft,
        "cage_only_efficiency_diagnostic": metrics["cage_only_efficiency"],
        "impact_efficiency_ft_per_g_cage": metrics["cage_only_efficiency"],
        "impact_efficiency_ft_per_g_with_egg": metrics["official_competition_score"],
        "repeated_drop_2_at_max": drop2_res,
        "sweep_rows": rows,
    }
