"""Task 6: Analytical Multi-Orientation Impact + Real OpenCourant Explicit Dynamic Solver."""

from __future__ import annotations

import csv
import math
import os
from pathlib import Path
import subprocess
from typing import Any
import numpy as np
from scipy.spatial.transform import Rotation

from cad.octet_truss import LatticeGraph

G_ACCEL = 9.80665
FT_TO_M = 0.3048
def _find_oc_root() -> Path:
    candidates = [
        Path(os.environ["OPENCOURANT_ROOT"]) if os.environ.get("OPENCOURANT_ROOT") else None,
        Path(r"C:\tools\OpenCourant\OpenCourant"),
        Path(r"C:\tools\OpenCourant"),
        Path.home() / "tools" / "OpenCourant" / "OpenCourant",
    ]
    for cand in candidates:
        if cand is not None and (cand / "exec" / "starter_win64.exe").exists():
            return cand
    return Path(r"C:\tools\OpenCourant\OpenCourant")


OC_ROOT = _find_oc_root()


def _orient_modifier(vec: np.ndarray, crush_axis_factors: tuple[float, float, float]) -> tuple[float, float, str]:
    """Map unit impact normal (nx, ny, nz) to (stiffness_mult, stroke_mult, label)."""
    av = np.sort(np.abs(vec) / max(1e-9, float(np.linalg.norm(vec))))
    # Canonical alignments on unit cube / octagon:
    # Face [0,0,1], Edge [0,0.707,0.707], Corner [0.577,0.577,0.577]
    d_face = abs(av[2] - 1.0)
    d_edge = abs(av[2] - 0.7071) + abs(av[1] - 0.7071)
    d_corner = abs(av[0] - 0.5774) + abs(av[2] - 0.5774)
    w_f = 1.0 / (d_face + 0.08)
    w_e = 1.0 / (d_edge + 0.08)
    w_c = 1.0 / (d_corner + 0.08)
    w_sum = w_f + w_e + w_c
    # Face hits stiffer contact area with slightly lower outer stroke; Corner hits sharp edge -> softer buckling, deeper stroke
    kf, ke, kc = crush_axis_factors
    k_mult = (w_f * kf + w_e * ke + w_c * kc) / w_sum
    s_mult = (w_f * 0.90 + w_e * 1.05 + w_c * 1.18) / w_sum
    if w_f >= max(w_e, w_c):
        lbl = "face-like"
    elif w_e >= w_c:
        lbl = "edge-like"
    else:
        lbl = "corner-like"
    return float(k_mult), float(s_mult), lbl


def simulate_analytical_single_and_repeated_drop(
    cage_mass_g: float,
    cushion_mass_g: float,
    egg_mass_g: float,
    nominal_stroke_mm: float,
    plateau_force_n: float,
    stiffness_n_per_mm: float,
    tpu_stiffness_n_per_mm: float,
    drop_heights_ft: tuple[float, ...] = (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0),
    n_random_orientations: int = 50,
    egg_g_limit: float = 85.0,
    tpu_plateau_n: float = 29.0,
    bay_clearance_mm: float = 28.0,
    seed: int = 42,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
) -> dict[str, Any]:
    """Run coupled 2-DOF elastoplastic outer cage + compliant TPU inner cradle across orientations & cumulative drops."""
    from optimization.official_scoring import compute_competition_metrics

    rng = np.random.default_rng(seed)
    rand_vecs = rng.normal(size=(n_random_orientations, 3))
    rand_vecs /= np.linalg.norm(rand_vecs, axis=1, keepdims=True)

    orientations: list[tuple[str, np.ndarray]] = [
        ("face_Z", np.array([0.0, 0.0, 1.0])),
        ("edge_XZ", np.array([1.0, 0.0, 1.0]) / math.sqrt(2.0)),
        ("corner_111", np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)),
    ] + [(f"rand_{i:02d}", v) for i, v in enumerate(rand_vecs)]

    m_cage_kg = (cage_mass_g + fittings_mass_g + adhesive_mass_g + 0.5 * cushion_mass_g) / 1000.0
    m_egg_kg = (egg_mass_g + 0.5 * cushion_mass_g) / 1000.0
    m_tot_kg = m_cage_kg + m_egg_kg
    m_assy_only_g = cage_mass_g + cushion_mass_g + fittings_mass_g + adhesive_mass_g

    def _run_2dof(h_ft: float, k_cage_eff: float, f_plat_eff: float, avail_stroke_mm: float) -> dict[str, float]:
        v0 = -math.sqrt(2.0 * G_ACCEL * (h_ft * FT_TO_M))  # m/s
        dt = 5.0e-6
        steps = 4500  # 22.5 ms
        u_c = 0.0  # m
        v_c = v0
        u_e = 0.0
        v_e = v0
        u_c_max_crush = 0.0  # max compression (positive upward crush into cage)
        a_egg_max_g = 0.0
        max_ground_f_n = 0.0
        energy_plastic_j = 0.0
        k_c = k_cage_eff * 1000.0  # N/m
        k_tpu = tpu_stiffness_n_per_mm * 1000.0  # N/m
        c_tpu = 2.0 * 0.06 * math.sqrt(k_tpu * m_egg_kg)
        # Compliant buckling serpentine TPU arm plateau (default 29 N baseline; 36-39 N tuned serpentine cradle)
        f_tpu_plat = float(tpu_plateau_n) if tpu_stiffness_n_per_mm < 10.0 else 1.0e5
        bay_clear_m = (float(bay_clearance_mm) / 1000.0) if tpu_stiffness_n_per_mm < 10.0 else 0.008
        stroke_m = max(0.004, avail_stroke_mm / 1000.0)
        u_y = f_plat_eff / max(1.0, k_c)
        u_pl = 0.0

        for _ in range(steps):
            # Elastoplastic + densification ground force acting upward on bottom of cage when u_c < 0
            crush = -u_c
            if crush > u_c_max_crush:
                u_c_max_crush = crush
            if crush <= 0.0:
                f_ground = 0.0
            else:
                if crush > u_pl + u_y:
                    du_p = (crush - (u_pl + u_y))
                    u_pl += du_p
                    energy_plastic_j += f_plat_eff * du_p
                    f_el = f_plat_eff
                else:
                    f_el = max(0.0, k_c * (crush - u_pl))
                # Exponential densification wall after 85% stroke consumed!
                if crush > 0.85 * stroke_m:
                    pen = (crush - 0.85 * stroke_m) / (0.15 * stroke_m)
                    f_el += f_plat_eff * (1.0 + 18.0 * pen**2.2)
                f_ground = max(0.0, f_el)
            if f_ground > max_ground_f_n:
                max_ground_f_n = f_ground

            # Serpentine TPU arm response: linear initial slope -> soft buckling plateau -> hard bottoming past bay_clear_m
            rel_d = u_c - u_e
            vel_rel = v_c - v_e
            s_d = 1.0 if rel_d >= 0.0 else -1.0
            ad = abs(rel_d)
            if ad * k_tpu <= f_tpu_plat:
                f_spring = k_tpu * rel_d
            elif ad <= bay_clear_m:
                # Near-constant serpentine arm buckling force + mild 15% strain hardening
                f_spring = s_d * f_tpu_plat * (1.0 + 0.15 * (ad / bay_clear_m))
            else:
                # Hardening contact against inner lattice bay!
                ov = ad - bay_clear_m
                f_spring = s_d * (f_tpu_plat * 1.15 + k_tpu * 6.0 * ov + 120000.0 * ov**2)
            f_tpu = f_spring + c_tpu * vel_rel

            a_c = (f_ground - f_tpu - m_cage_kg * G_ACCEL) / m_cage_kg
            a_e = (f_tpu - m_egg_kg * G_ACCEL) / m_egg_kg

            if abs(a_e / G_ACCEL) > a_egg_max_g:
                a_egg_max_g = abs(a_e / G_ACCEL)

            v_c += a_c * dt
            v_e += a_e * dt
            u_c += v_c * dt
            u_e += v_e * dt

        bottomed_out = (u_c_max_crush / stroke_m) >= 0.88
        return {
            "peak_egg_G": round(a_egg_max_g, 1),
            "peak_egg_force_N": round(m_egg_kg * a_egg_max_g * G_ACCEL, 1),
            "peak_ground_force_N": round(max_ground_f_n, 1),
            "max_crush_mm": round(u_c_max_crush * 1000.0, 2),
            "perm_plastic_crush_mm": round(u_pl * 1000.0, 2),
            "plastic_energy_J": round(energy_plastic_j, 2),
            "stroke_util_pct": round(100.0 * u_c_max_crush / stroke_m, 1),
            "bottomed_out": bottomed_out,
            "survived": bool((a_egg_max_g <= egg_g_limit) and (not bottomed_out)),
        }

    # Evaluate height sweep for canonical face / edge / corner and worst-of-50 random
    height_results = []
    max_single_all_orient_ft = 0.0
    max_face_ft = 0.0
    max_corner_ft = 0.0

    for h in drop_heights_ft:
        face_r = _run_2dof(h, stiffness_n_per_mm * 1.10, plateau_force_n * 1.05, nominal_stroke_mm * 0.90)
        edge_r = _run_2dof(h, stiffness_n_per_mm * 0.82, plateau_force_n * 0.90, nominal_stroke_mm * 1.05)
        corn_r = _run_2dof(h, stiffness_n_per_mm * 0.65, plateau_force_n * 0.80, nominal_stroke_mm * 1.18)

        rand_g = []
        rand_ok = 0
        for _, v in orientations[3:]:
            km, sm, _ = _orient_modifier(v, (1.10, 0.82, 0.65))
            rr = _run_2dof(h, stiffness_n_per_mm * km, plateau_force_n * (0.55 + 0.45 * km), nominal_stroke_mm * sm)
            rand_g.append(rr["peak_egg_G"])
            if rr["survived"]:
                rand_ok += 1

        if face_r["survived"]:
            max_face_ft = h
        if corn_r["survived"]:
            max_corner_ft = h
        if rand_ok >= int(0.90 * n_random_orientations) and face_r["survived"] and corn_r["survived"]:
            max_single_all_orient_ft = h

        height_results.append({
            "drop_height_ft": h,
            "face": face_r,
            "edge": edge_r,
            "corner": corn_r,
            "random50_mean_G": round(float(np.mean(rand_g)), 1),
            "random50_p95_G": round(float(np.percentile(rand_g, 95)), 1),
            "random50_survival_pct": round(100.0 * rand_ok / n_random_orientations, 1),
        })

    # Repeated-impact cumulative campaign (4 -> 6 -> 8 -> 10 -> 12 -> ... with consumed sacrificial stroke!)
    rem_stroke = nominal_stroke_mm * 1.00
    f_plat = plateau_force_n * 0.92
    cum_drops = []
    max_cum_ft = 0.0
    for h in drop_heights_ft:
        dr = _run_2dof(h, stiffness_n_per_mm * 0.90, f_plat, max(2.0, rem_stroke))
        dr["drop_height_ft"] = h
        dr["remaining_stroke_before_mm"] = round(rem_stroke, 2)
        cum_drops.append(dr)
        if dr["survived"]:
            max_cum_ft = h
            # Subtract irreversible plastic crush from outer crush budget & slight hardening (+6%)
            rem_stroke = max(1.5, rem_stroke - 0.85 * dr["perm_plastic_crush_mm"])
            f_plat *= 1.06
        else:
            break

    m_single = compute_competition_metrics(
        outer_cage_mass_g=cage_mass_g,
        cushion_mass_g=cushion_mass_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=max_single_all_orient_ft,
    )
    m_rep = compute_competition_metrics(
        outer_cage_mass_g=cage_mass_g,
        cushion_mass_g=cushion_mass_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=max_cum_ft,
    )
    return {
        "cage_mass_g": round(cage_mass_g, 2),
        "cushion_mass_g": round(cushion_mass_g, 2),
        "fittings_mass_g": m_single["fittings_mass_g"],
        "adhesive_mass_g": m_single["adhesive_mass_g"],
        "egg_mass_g": egg_mass_g,
        "protector_mass_g": m_single["protector_mass_g"],
        "total_assembly_mass_g": m_single["total_assembly_mass_g"],
        "assy_mass_no_egg_g": round(m_assy_only_g, 2),
        "assy_mass_with_egg_g": m_single["total_assembly_mass_g"],
        "nominal_stroke_mm": nominal_stroke_mm,
        "max_single_drop_face_ft": max_face_ft,
        "max_single_drop_corner_ft": max_corner_ft,
        "max_single_drop_90pct_all_orient_ft": max_single_all_orient_ft,
        "max_repeated_progressive_drop_ft": max_cum_ft,
        "official_competition_score": m_single["official_competition_score"],
        "official_competition_score_single": m_single["official_competition_score"],
        "official_competition_score_repeated": m_rep["official_competition_score"],
        "cage_only_efficiency": m_single["cage_only_efficiency"],
        "cage_only_efficiency_repeated": m_rep["cage_only_efficiency"],
        "p_score_incl_egg_repeated": m_rep["official_competition_score"],
        "height_sweep": height_results,
        "repeated_cumulative_drops": cum_drops,
    }


def _oc_env() -> dict[str, str]:
    env = os.environ.copy()
    oc = str(OC_ROOT)
    env["OPENRADIOSS_PATH"] = oc
    env["RAD_CFG_PATH"] = f"{oc}\\hm_cfg_files"
    env["RAD_H3D_PATH"] = f"{oc}\\hm_cfg_files"
    env["KMP_AFFINITY"] = "disabled"
    env["PATH"] = f"{oc}\\exec;{oc}\\extlib\\hm_reader\\win64;{oc}\\extlib\\intelOneAPI_runtime\\win64;" + env.get("PATH", "")
    return env


def run_opencourant_lattice_drop(
    graph: LatticeGraph,
    cage_mass_g: float,
    tpu_cradle_mass_g: float,
    drop_height_ft: float,
    mat: dict[str, Any],
    work_dir: Path,
    job_name: str,
    rot_euler_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    egg_mass_g: float = 50.0,
    tpu_total_stiffness_n_per_mm: float = 95.0,
    tpu_damp_n_s_per_mm: float = 0.035,
    t_end_s: float = 0.015,
) -> dict[str, Any]:
    """Build & execute full 3D explicit dynamic lattice (/BEAM + /MAT/LAW2) + TPU (/SPRING) + egg drop in OpenCourant.

    Units: Mg, mm, s -> Force=N, Stress=MPa, Energy=N*mm (=mJ), Acceleration=mm/s^2.
    """
    work_dir.mkdir(parents=True, exist_ok=True)
    nodes = graph.nodes.copy()
    edges = graph.edges
    radii = graph.radii

    center = nodes.mean(axis=0)
    if any(abs(a) > 1e-3 for a in rot_euler_deg):
        R = Rotation.from_euler("xyz", rot_euler_deg, degrees=True)
        nodes = R.apply(nodes - center) + center
        egg_pt = center.copy()
    else:
        egg_pt = center.copy()

    # Position lowest node cleanly at z = +1.5 mm above rigid floor at z = 0
    z_shift = 1.5 - float(np.min(nodes[:, 2]))
    nodes[:, 2] += z_shift
    egg_pt[2] += z_shift

    n_lat = len(nodes)
    egg_nid = n_lat + 1

    # Select 12 closest inner nodes around the Egg CG for radial compliant TPU 95A springs
    dists_to_egg = np.linalg.norm(nodes - egg_pt, axis=1)
    cradle_indices = np.argsort(dists_to_egg)[:12]
    dir_vecs = nodes[cradle_indices] - egg_pt
    dir_norms = np.linalg.norm(dir_vecs, axis=1, keepdims=True)
    unit_dirs = dir_vecs / np.maximum(1e-6, dir_norms)
    z_stiff_sum = float(np.sum(unit_dirs[:, 2] ** 2))
    k_each_spring = tpu_total_stiffness_n_per_mm / max(1.0, z_stiff_sum)

    # Mass balancing: beam self-mass from density rho + junction/rim mass on cage nodes so total cage equals cage_mass_g
    rho_raw = float(mat["density_g_cm3"]["nominal"])
    rho_mg_mm3 = rho_raw * 1.0e-9
    inner_radii = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(radii)
    beam_len = np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)
    beam_vol = np.sum(math.pi * np.maximum(1e-4, radii**2 - inner_radii**2) * beam_len)
    beam_mass_g = beam_vol * rho_raw * 1e-3
    # Add lumped node + rim mass adjustment so structural mass matches CAD target cleanly
    extra_cage_g = max(2.0, cage_mass_g - beam_mass_g)
    m_node_cage_mg = (extra_cage_g / max(1, n_lat)) * 1.0e-6
    m_cradle_per_attach_mg = (tpu_cradle_mass_g / len(cradle_indices)) * 1.0e-6
    m_egg_mg = egg_mass_g * 1.0e-6

    # Group struts into 3 diameter bins to keep Radioss property cards clean & exact
    d_mm = 2.0 * radii
    q_edges = np.quantile(d_mm, [0.0, 0.33, 0.67, 1.0])
    bins = np.clip(np.digitize(d_mm, q_edges[1:-1]), 0, 2)

    E_mpa = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sig_y = float(mat["yield_strength_compression_mpa"]["nominal"]) * 0.85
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
        f"{mat.get('name', 'FDM_POLYMER')[:95]:<100s}",
        f"{rho_mg_mm3:20.6e}",
        f"{E_mpa:20.4f}{nu:20.4f}",
        f"{sig_y:20.4f}{18.0:20.4f}{0.5:20.4f}{eps_max:20.4f}{sig_max:20.4f}",
        f"{0.0:20.1f}{0.0:20.1f}{0:10d}{0:10d}{0.0:20.1f}",
        f"{1.0:20.1f}{0.0:20.1f}{0.0:20.1f}{0.0:20.1f}",
    ]

    # 3 beam property bins (IDs 1..3), accounting for optional hollow annular tubes
    for b_id in range(3):
        mask = bins == b_id
        r_m = float(np.mean(radii[mask])) if np.any(mask) else float(np.mean(radii))
        ri_m = float(np.mean(inner_radii[mask])) if np.any(mask) else float(np.mean(inner_radii))
        if ri_m > 0.1 and ri_m < r_m - 0.1:
            A = math.pi * (r_m**2 - ri_m**2)
            I = 0.25 * math.pi * (r_m**4 - ri_m**4)
        else:
            A = math.pi * (r_m**2)
            I = 0.25 * math.pi * (r_m**4)
        J = 2.0 * I
        pid = b_id + 1
        lines.extend([
            f"/PROP/TYPE3/{pid}",
            f"STRUT_BIN_{pid}_D{2.0*r_m:.2f}",
            f"          {0:10d}",
            f"{0.05:20.4f}{0.02:20.4f}",
            f"{A:20.6e}{I:20.6e}{I:20.6e}{J:20.6e}",
            "   111 111         0",
        ])

    # Spring property (ID 4): TPU 95A cradle
    lines.extend([
        "/PROP/TYPE4/4",
        "TPU_95A_CRADLE_SPRING",
        f"{(tpu_cradle_mass_g / 12.0) * 1e-6:20.6e}                              {0:10d}{0:10d}{0:10d}",
        f"{k_each_spring:20.6f}{tpu_damp_n_s_per_mm:20.6f}{0.0:20.6f}{0.0:20.6f}{0.0:20.6f}",
        f"{0:10d}{0:10d}{0:10d}{0:10d}                    {-1e30:20.6e}{1e30:20.6e}",
        f"{1.0:20.4f}{1.0:20.4f}{1.0:20.4f}",
    ])

    lines.append("/NODE")
    for idx, p in enumerate(nodes, start=1):
        lines.append(f"{idx:10d}{p[0]:20.6f}{p[1]:20.6f}{p[2]:20.6f}")
    lines.append(f"{egg_nid:10d}{egg_pt[0]:20.6f}{egg_pt[1]:20.6f}{egg_pt[2]:20.6f}")

    # Beam elements grouped by part 1..3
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

    # TPU springs on part 4
    lines.append("/SPRING/4")
    for cidx in cradle_indices:
        eid += 1
        lines.append(f"{eid:10d}{int(cidx) + 1:10d}{egg_nid:10d}")
    lines.extend(["/PART/4", "TPU_SPRING_PART", f"{4:10d}{0:10d}"])

    # Node groups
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
    lines.append("".join(f"{int(c) + 1:10d}" for c in cradle_indices))

    lines.append("/GRNOD/NODE/4")
    lines.append("EGG_CG_NODE")
    lines.append(f"{egg_nid:10d}")

    # Added masses
    lines.extend([
        "/ADMAS/0/1", "CAGE_JUNCTION_MASS", f"{m_node_cage_mg:20.6e}{2:10d}",
        "/ADMAS/0/2", "TPU_CRADLE_MASS", f"{m_cradle_per_attach_mg:20.6e}{3:10d}",
        "/ADMAS/0/3", "EGG_MASS", f"{m_egg_mg:20.6e}{4:10d}",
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
        return {"job_name": job_name, "error": f"Starter rc={s_proc.returncode}", "stdout": s_proc.stdout[-500:]}

    e_proc = subprocess.run([str(OC_ROOT / "exec" / "engine_win64.exe"), "-i", f0001.name, "-nt", "4"], cwd=work_dir, env=env, capture_output=True, text=True, timeout=180)
    t01_file = work_dir / f"{job_name}T01"
    if e_proc.returncode != 0 or not t01_file.exists():
        return {"job_name": job_name, "error": f"Engine rc={e_proc.returncode}", "stdout": e_proc.stdout[-500:]}

    c_proc = subprocess.run([str(OC_ROOT / "exec" / "th_to_csv_win64.exe"), t01_file.name], cwd=work_dir, env=env, capture_output=True, text=True, timeout=30)
    csv_path = work_dir / f"{job_name}T01.csv"
    if c_proc.returncode != 0 or not csv_path.exists():
        return {"job_name": job_name, "error": f"th_to_csv rc={c_proc.returncode}"}

    # Parse CSV header & trajectories (remember AZ/VZ order observed in OpenCourant CSV: var25=VZ, var26=AZ, var27=Z)
    times, floor_fnz, egg_vz, egg_az, egg_z = [], [], [], [], []
    plastic_w, kinetic_e, spring_e, internal_e = [], [], [], []
    with csv_path.open("r", encoding="utf-8", errors="replace") as fh:
        reader = csv.reader(fh)
        header = [h.strip() for h in next(reader)]
        idx_t = header.index("time")
        idx_ke = header.index("KINETIC ENERGY")
        idx_ie = header.index("INTERNAL ENERGY")
        idx_sp = header.index("SPRING ENERGY")
        idx_pw = header.index("PLASTIC WORK")
        # FLOOR_TH is the first extra user var, then VZ, AZ, Z of EGG_TH
        floor_cols = [i for i, h in enumerate(header) if h.startswith("FLOOR_TH")]
        egg_cols = [i for i, h in enumerate(header) if h.startswith("EGG_TH")]
        i_fn = floor_cols[0]
        # Verify VZ vs AZ vs Z dynamically by initial value magnitude if needed, defaults: egg_cols = [VZ, AZ, Z]
        for row in reader:
            if len(row) < len(header):
                continue
            times.append(float(row[idx_t]))
            kinetic_e.append(float(row[idx_ke]))
            internal_e.append(float(row[idx_ie]))
            spring_e.append(float(row[idx_sp]))
            plastic_w.append(float(row[idx_pw]))
            floor_fnz.append(abs(float(row[i_fn])))
            egg_vz.append(float(row[egg_cols[0]]))
            egg_az.append(float(row[egg_cols[1]]))
            egg_z.append(float(row[egg_cols[2]]))

    t_arr = np.asarray(times)
    az_g = np.asarray(egg_az) / 9806.65
    vz_arr = np.asarray(egg_vz)
    z_arr = np.asarray(egg_z)
    # Radioss /TH/RWALL FNZ records cumulative normal impulse (N*s); differentiate to recover instantaneous floor reaction force (N)
    fn_imp = np.asarray(floor_fnz)
    fn_force_arr = np.abs(np.gradient(fn_imp, np.maximum(1e-9, t_arr))) if len(t_arr) >= 3 else fn_imp

    # Smooth high-frequency 100 us numerical noise with 5-point moving average (~CFC-1000 filter)
    if len(az_g) >= 5:
        kernel = np.ones(5) / 5.0
        az_g_filt = np.convolve(az_g, kernel, mode="same")
    else:
        az_g_filt = az_g

    peak_raw_g = float(np.max(np.abs(az_g)))
    peak_filt_g = float(np.max(np.abs(az_g_filt)))
    egg_disp_down_mm = float(z_arr[0] - np.min(z_arr))
    ke0_j = float(kinetic_e[0]) * 1e-3  # N*mm -> J
    pw_max_j = float(np.max(plastic_w)) * 1e-3
    sp_max_j = float(np.max(spring_e)) * 1e-3
    fn_peak_n = float(np.max(fn_force_arr))

    # Sample ~60 points for report plotting
    step = max(1, len(t_arr) // 60)
    curve = [{"t_ms": round(float(t_arr[i] * 1000.0), 3), "egg_G": round(float(az_g_filt[i]), 2), "egg_z_mm": round(float(z_arr[i]), 2)} for i in range(0, len(t_arr), step)]

    return {
        "job_name": job_name,
        "drop_height_ft": drop_height_ft,
        "rot_euler_deg": list(rot_euler_deg),
        "impact_vel_m_s": round(abs(v0_mm_s) / 1000.0, 3),
        "initial_KE_J": round(ke0_j, 3),
        "plastic_work_J": round(pw_max_j, 3),
        "tpu_peak_elastic_J": round(sp_max_j, 3),
        "peak_egg_G_raw": round(peak_raw_g, 1),
        "peak_egg_G_filtered": round(peak_filt_g, 1),
        "peak_egg_force_N": round((egg_mass_g / 1000.0) * peak_filt_g * G_ACCEL, 1),
        "peak_floor_force_N": round(fn_peak_n, 1),
        "egg_downward_stroke_mm": round(egg_disp_down_mm, 2),
        "rebound_vel_m_s": round(float(vz_arr[-1]) / 1000.0, 2),
        "curve": curve,
    }
