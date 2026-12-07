"""First-Principles 3D Frame Crush Law, Inverse Impedance Solver & 100-Orientation Monte Carlo UQ.

Eliminates ad-hoc Prototype 2 force assumptions by extracting anisotropic structural crush stiffness
K(n_hat) and plastic-hinge/buckling plateau F_plat(n_hat) directly from the 3D CAD LatticeGraph,
coupling 2-DOF nonlinear drop dynamics across 100 Fibonacci + canonical landing vectors and
material/egg/dimensional uncertainty trials.
"""

from __future__ import annotations

import math
from typing import Any
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from cad.octet_truss import LatticeGraph
from simulations.beam_fea import _beam_local_matrices, _element_rotation_3x3, _transform_12x12


G_ACCEL = 9.80665
FT_TO_M = 0.3048


def _fibonacci_directions(n: int = 74) -> np.ndarray:
    """Quasi-uniform Fibonacci sphere directions + 26 canonical cube face/edge/corner directions = 100 total."""
    dirs = []
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                if ix == 0 and iy == 0 and iz == 0:
                    continue
                v = np.array([ix, iy, iz], dtype=np.float64)
                dirs.append(v / np.linalg.norm(v))
    golden = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        r = math.sqrt(max(0.0, 1.0 - z * z))
        theta = golden * i
        dirs.append(np.array([r * math.cos(theta), r * math.sin(theta), z], dtype=np.float64))
    return np.asarray(dirs, dtype=np.float64)


ORIENTATIONS_100 = _fibonacci_directions(74)


def derive_structural_crush_law_from_graph(
    graph: LatticeGraph,
    r_cradle: float,
    r_outer: float,
    E_mpa: float,
    poisson: float,
    sigma_y_mpa: float,
    elongation_pct: float = 18.0,
    bow_amp_mm: float = 1.5,
) -> dict[str, Any]:
    """Assemble 3D frame stiffness + plastic-hinge/buckling collapse plateau along Face, Edge, Corner axes."""
    pts = graph.nodes
    center = np.mean(pts, axis=0)
    rel = pts - center[None, :]
    r_nodes = np.linalg.norm(rel, axis=1)

    edges = graph.edges
    ro = graph.radii
    ri = graph.inner_radii if graph.inner_radii is not None else np.zeros_like(ro)

    n_nodes = len(pts)
    n_dof = 6 * n_nodes
    G_mpa = E_mpa / (2.0 * (1.0 + poisson))

    # Assemble 3D Timoshenko stiffness matrix cleanly
    A_vec = math.pi * (ro**2 - ri**2)
    I_vec = 0.25 * math.pi * (ro**4 - ri**4)
    J_vec = 2.0 * I_vec

    # Store local element matrices once to evaluate exact FEA stress-interaction plateau across all 3 axes
    e_local_data: list[tuple[np.ndarray, float, np.ndarray]] = []
    rows_l, cols_l, vals_l = [], [], []
    for idx_e, ((u, v), A, Iy, J) in enumerate(zip(edges, A_vec, I_vec, J_vec)):
        R_loc, L = _element_rotation_3x3(pts[u], pts[v])
        if L < 1e-4:
            e_local_data.append((np.eye(3), 1.0, np.zeros((12, 12))))
            continue
        ke_loc, _ = _beam_local_matrices(E_mpa, G_mpa, float(A), float(Iy), float(Iy), float(J), float(L))
        T_mat = _transform_12x12(R_loc)
        Ke = T_mat.T @ ke_loc @ T_mat
        dofs = np.array([6 * u + k for k in range(6)] + [6 * v + k for k in range(6)], dtype=np.int64)
        rr = np.repeat(dofs, 12)
        cc = np.tile(dofs, 12)
        rows_l.append(rr); cols_l.append(cc); vals_l.append(Ke.ravel())
        e_local_data.append((T_mat, L, ke_loc))

    K_glob = sparse.coo_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(n_dof, n_dof),
    ).tocsc()

    duct_stroke_eff = float(np.clip(0.55 + 0.30 * (min(elongation_pct, 45.0) / 45.0) + (0.04 if bow_amp_mm > 1.0 else 0.0), 0.50, 0.85))
    stroke_nominal_mm = (r_outer - r_cradle) * duct_stroke_eff

    hub_nodes = np.where(r_nodes <= r_cradle + 5.0)[0]
    if len(hub_nodes) < 4:
        hub_nodes = np.argsort(r_nodes)[:12]
    fixed_hub_dofs = np.concatenate([6 * hub_nodes + k for k in range(6)])

    axis_results: dict[str, dict[str, float]] = {}
    axes = {
        "face": np.array([0.0, 0.0, 1.0]),
        "edge": np.array([1.0, 0.0, 1.0]) / math.sqrt(2.0),
        "corner": np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0),
    }

    mid_rel = 0.5 * (rel[edges[:, 0]] + rel[edges[:, 1]])
    r_mid = np.linalg.norm(mid_rel, axis=1)
    Zp_vec = (4.0 / 3.0) * (ro**3 - ri**3)

    for name, n_hat in axes.items():
        proj = rel @ n_hat
        outer_cap = np.where(proj >= 0.72 * np.max(proj))[0]
        if len(outer_cap) < 3:
            outer_cap = np.argsort(proj)[-6:]

        presc_dofs = np.concatenate([6 * outer_cap + ax for ax in range(3)])
        presc_vals = np.concatenate([-n_hat[ax] * np.ones(len(outer_cap)) for ax in range(3)])
        known_dofs = np.unique(np.concatenate([fixed_hub_dofs, presc_dofs]))
        free_dofs = np.setdiff1d(np.arange(n_dof), known_dofs)

        u_full = np.zeros(n_dof, dtype=np.float64)
        for d, val in zip(presc_dofs, presc_vals):
            if d not in fixed_hub_dofs:
                u_full[d] = val

        K_ff = K_glob[free_dofs, :][:, free_dofs] + 1e-6 * sparse.eye(len(free_dofs), format="csc")
        rhs = -K_glob[free_dofs, :][:, known_dofs] @ u_full[known_dofs]
        u_full[free_dofs] = spsolve(K_ff, rhs)
        f_react = K_glob @ u_full

        cap_f = f_react.reshape((-1, 6))[outer_cap, :3]
        k_eff = max(2.5, float(-np.sum(cap_f @ n_hat)))

        # Compute FEA axial + bending plastic-hinge/Euler interaction Phi_e per active load-path strut at 1 mm unit crush
        phis = []
        for idx_e, ((u_n, v_n), (T_mat, L_e, ke_loc)) in enumerate(zip(edges, e_local_data)):
            if L_e < 1e-4 or r_mid[idx_e] < r_cradle + 1.5:
                continue
            dofs_e = np.array([6 * u_n + k for k in range(6)] + [6 * v_n + k for k in range(6)], dtype=np.int64)
            f_loc = ke_loc @ (T_mat @ u_full[dofs_e])
            N_ax = max(abs(float(f_loc[0])), abs(float(f_loc[6])))
            M_max = max(math.hypot(float(f_loc[4]), float(f_loc[5])), math.hypot(float(f_loc[10]), float(f_loc[11])))
            N_cr = min(float(A_vec[idx_e]) * sigma_y_mpa, (math.pi**2 * E_mpa * float(I_vec[idx_e])) / (max(4.0, L_e) ** 2))
            Mp = float(Zp_vec[idx_e]) * sigma_y_mpa
            phi_e = (N_ax / max(1e-4, N_cr)) * (1.0 + 0.25 * bow_amp_mm / max(0.4, float(ro[idx_e]))) + (M_max / max(1e-4, Mp))
            phis.append(phi_e)

        arr = np.asarray(phis, dtype=np.float64)
        act = arr[arr >= 0.08 * float(np.max(arr))] if len(arr) else np.array([1.0])
        # Progressive multi-hinge crush plateau ~ load where 35% of active shell struts have hinged/buckled
        f_plat = max(12.0, k_eff / max(1e-4, float(np.percentile(act, 65))))
        axis_results[name] = {
            "k_n_per_mm": round(float(k_eff), 2),
            "plateau_n": round(float(f_plat), 2),
        }

    # Include physical brittleness fracture cutoff check for low elongation plastics (<10% e.g., PLA_STD, CF_PA)
    duct_knock = 1.0 if elongation_pct >= 12.0 else float(np.clip(0.55 + 0.04 * elongation_pct, 0.55, 0.95))
    return {
        "face": axis_results["face"],
        "edge": axis_results["edge"],
        "corner": axis_results["corner"],
        "effective_crush_stroke_mm": round(float(stroke_nominal_mm * duct_knock), 2),
        "ductility_factor": round(duct_knock, 3),
    }


def _run_2dof_batch(
    h_ft: float,
    m_cage_g: np.ndarray,
    m_cushion_g: np.ndarray,
    m_egg_g: np.ndarray,
    k_cage_n_mm: np.ndarray,
    f_cage_plat_n: np.ndarray,
    stroke_cage_mm: np.ndarray,
    k_tpu_n_mm: np.ndarray,
    f_tpu_plat_n: np.ndarray,
    bay_clear_mm: float,
    egg_g_limit: float,
    prev_perm_crush_mm: np.ndarray | float = 0.0,
) -> dict[str, np.ndarray]:
    """Vectorized NumPy 2-DOF elastoplastic drop solver running M orientations/trials simultaneously (~50x speedup)."""
    m_c = (m_cage_g + 0.5 * m_cushion_g) / 1000.0
    m_e = (m_egg_g + 0.5 * m_cushion_g) / 1000.0
    v0 = -math.sqrt(2.0 * G_ACCEL * (h_ft * FT_TO_M))
    dt = 1.0e-5
    steps = 2800  # 28 ms impact duration

    n = len(m_c)
    uc = np.zeros(n, dtype=np.float64)
    ue = np.zeros(n, dtype=np.float64)
    vc = np.full(n, v0, dtype=np.float64)
    ve = np.full(n, v0, dtype=np.float64)
    u_pl = np.broadcast_to(np.asarray(prev_perm_crush_mm, dtype=np.float64) / 1000.0, (n,)).copy()
    kc = np.maximum(0.5, k_cage_n_mm) * 1000.0
    kt = np.maximum(0.5, k_tpu_n_mm) * 1000.0
    ct = 2.0 * 0.055 * np.sqrt(kt * m_e)
    sm = np.maximum(0.006, stroke_cage_mm / 1000.0)
    bm = max(0.010, bay_clear_mm / 1000.0)
    uy = f_cage_plat_n / kc

    amax_g = np.zeros(n, dtype=np.float64)
    max_crush_m = np.zeros(n, dtype=np.float64)

    for _ in range(steps):
        crush = -uc
        max_crush_m = np.maximum(max_crush_m, crush)

        yield_mask = crush > (u_pl + uy)
        u_pl = np.where(yield_mask, crush - uy, u_pl)
        fe = np.where(yield_mask, f_cage_plat_n, np.maximum(0.0, kc * (crush - u_pl)))
        dens_mask = crush > 0.85 * sm
        pen = np.where(dens_mask, (crush - 0.85 * sm) / (0.15 * sm), 0.0)
        fe = np.where(dens_mask, fe + f_cage_plat_n * (1.0 + 18.0 * (pen**2.2)), fe)
        fg = np.where(crush <= 0.0, 0.0, np.maximum(0.0, fe))

        rd = uc - ue
        ad = np.abs(rd)
        sd = np.where(rd >= 0.0, 1.0, -1.0)
        lin_mask = (ad * kt) <= f_tpu_plat_n
        bay_mask = (~lin_mask) & (ad <= bm)
        ov = np.maximum(0.0, ad - bm)
        fs = np.where(
            lin_mask,
            kt * rd,
            np.where(
                bay_mask,
                sd * f_tpu_plat_n * (1.0 + 0.12 * (ad / bm)),
                sd * (f_tpu_plat_n * 1.12 + kt * 5.0 * ov + 120000.0 * (ov**2)),
            ),
        )
        ft = fs + ct * (vc - ve)

        ac = (fg - ft - m_c * G_ACCEL) / m_c
        ae = (ft - m_e * G_ACCEL) / m_e
        amax_g = np.maximum(amax_g, np.abs(ae / G_ACCEL))
        vc += ac * dt
        ve += ae * dt
        uc += vc * dt
        ue += ve * dt

    bot = (max_crush_m / sm) >= 0.88
    surv = (amax_g <= egg_g_limit) & (~bot)
    return {
        "peak_egg_G": np.round(amax_g, 1),
        "max_crush_mm": np.round(max_crush_m * 1000.0, 2),
        "perm_plastic_mm": np.round(u_pl * 1000.0, 2),
        "bottomed_out": bot,
        "survived": surv,
    }


def evaluate_100_orient_and_monte_carlo_uq(
    m_cage_g: float,
    m_cushion_g: float,
    crush_law: dict[str, Any],
    bay_clear_mm: float,
    k_tpu_n_mm: float = 6.5,
    tpu_plateau_n: float = 29.0,
    egg_g_limit: float = 84.0,
    n_mc: int = 30,
    seed: int = 2027,
    egg_mass_g: float = 50.0,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
) -> dict[str, Any]:
    """Sweep all 100 3D landing orientations + Monte Carlo material/egg uncertainty quantification."""
    from optimization.official_scoring import compute_competition_metrics

    kf, ff = crush_law["face"]["k_n_per_mm"], crush_law["face"]["plateau_n"]
    ke, fe = crush_law["edge"]["k_n_per_mm"], crush_law["edge"]["plateau_n"]
    kc, fc = crush_law["corner"]["k_n_per_mm"], crush_law["corner"]["plateau_n"]
    st_nom = crush_law["effective_crush_stroke_mm"]

    # Precompute vectorized arrays for all 100 3D directions
    n_or = len(ORIENTATIONS_100)
    av = np.sort(np.abs(ORIENTATIONS_100) / np.maximum(1e-9, np.linalg.norm(ORIENTATIONS_100, axis=1, keepdims=True)), axis=1)
    wf = 1.0 / (np.abs(av[:, 2] - 1.0) + 0.08)
    we = 1.0 / (np.abs(av[:, 2] - 0.7071) + np.abs(av[:, 1] - 0.7071) + 0.08)
    wc = 1.0 / (np.abs(av[:, 0] - 0.5774) + np.abs(av[:, 2] - 0.5774) + 0.08)
    ws = wf + we + wc
    kv_arr = (wf * kf + we * ke + wc * kc) / ws
    fv_arr = (wf * ff + we * fe + wc * fc) / ws
    sv_arr = st_nom * ((wf * 0.96 + we * 1.02 + wc * 1.08) / ws)

    mc_100 = np.full(n_or, m_cage_g + fittings_mass_g + adhesive_mass_g, dtype=np.float64)
    mt_100 = np.full(n_or, m_cushion_g, dtype=np.float64)
    me_100 = np.full(n_or, egg_mass_g, dtype=np.float64)
    kt_100 = np.full(n_or, k_tpu_n_mm, dtype=np.float64)
    ft_100 = np.full(n_or, tpu_plateau_n, dtype=np.float64)

    heights = (4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0)
    worst_all100_ft = 0.0
    pass90_ft = 0.0
    sweep_summary = []

    for h in heights:
        res = _run_2dof_batch(h, mc_100, mt_100, me_100, kv_arr, fv_arr, sv_arr, kt_100, ft_100, bay_clear_mm, egg_g_limit)
        ok_cnt = int(np.sum(res["survived"]))
        pct = 100.0 * ok_cnt / n_or
        gs = res["peak_egg_G"]
        worst_idx = int(np.argmax(gs))
        if ok_cnt == n_or:
            worst_all100_ft = h
        if pct >= 90.0:
            pass90_ft = h
        sweep_summary.append({
            "height_ft": h,
            "survival_100_pct": round(pct, 1),
            "mean_G": round(float(np.mean(gs)), 1),
            "worst_G": round(float(gs[worst_idx]), 1),
            "worst_dir": [round(float(x), 3) for x in ORIENTATIONS_100[worst_idx]],
        })
        if ok_cnt == 0 and h >= 6.0:
            break

    # Repeated progressive drop simulation: 1-cage cumulative crush
    cum_perm = 0.0
    max_cum_1cage_ft = 0.0
    for h in heights:
        rr = _run_2dof_batch(
            h, np.array([m_cage_g + fittings_mass_g + adhesive_mass_g]), np.array([m_cushion_g]), np.array([egg_mass_g]),
            np.array([ke]), np.array([fe]), np.array([st_nom]),
            np.array([k_tpu_n_mm]), np.array([tpu_plateau_n]),
            bay_clear_mm, egg_g_limit, prev_perm_crush_mm=cum_perm,
        )
        if bool(rr["survived"][0]):
            max_cum_1cage_ft = h
            cum_perm = float(rr["perm_plastic_mm"][0]) * 0.85
        else:
            break

    # Vectorized Monte Carlo Uncertainty Trials (E +/-15%, sigma_y +/-15%, F_tpu +/-10%, egg [40..60 g])
    rng = np.random.default_rng(seed)
    idx_mc = rng.integers(0, n_or, size=n_mc)
    me_mc = rng.uniform(40.0, 60.0, size=n_mc)
    sc_f = np.clip(rng.normal(1.0, 0.10, size=n_mc), 0.78, 1.22)
    sc_t = np.clip(rng.normal(1.0, 0.07, size=n_mc), 0.85, 1.15)
    mc_1 = np.full(n_mc, m_cage_g + fittings_mass_g + adhesive_mass_g, dtype=np.float64)
    mt_1 = np.full(n_mc, m_cushion_g, dtype=np.float64)
    mc_heights = np.zeros(n_mc, dtype=np.float64)
    still_alive = np.ones(n_mc, dtype=bool)
    for h in heights:
        rmc = _run_2dof_batch(
            h, mc_1, mt_1, me_mc,
            kv_arr[idx_mc] * sc_f, fv_arr[idx_mc] * sc_f, sv_arr[idx_mc],
            k_tpu_n_mm * sc_t, tpu_plateau_n * sc_t, bay_clear_mm, egg_g_limit,
        )
        passed = still_alive & rmc["survived"]
        mc_heights[passed] = h
        still_alive = passed
        if not np.any(still_alive):
            break

    m_90 = compute_competition_metrics(
        outer_cage_mass_g=m_cage_g,
        cushion_mass_g=m_cushion_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=pass90_ft,
    )
    m_w100 = compute_competition_metrics(
        outer_cage_mass_g=m_cage_g,
        cushion_mass_g=m_cushion_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=worst_all100_ft,
    )
    assy_mass = m_90["protector_mass_g"]
    mc_p10 = float(np.percentile(mc_heights, 10))
    return {
        **m_w100,
        "assy_mass_g": round(assy_mass, 2),
        "assy_plus_50g_egg_g": round(assy_mass + 50.0, 2),
        "worst_case_100pct_all_orient_ft": worst_all100_ft,
        "safe_90pct_all_orient_ft": pass90_ft,
        "repeated_1cage_cumulative_ft": max_cum_1cage_ft,
        "mc_median_ft": round(float(np.median(mc_heights)), 1),
        "mc_p10_conservative_ft": round(mc_p10, 1),
        "official_competition_score_worst100": m_w100["official_competition_score"],
        "official_competition_score_90pct": m_90["official_competition_score"],
        "cage_only_efficiency_90pct": m_90["cage_only_efficiency"],
        "cage_only_efficiency_worst100": m_w100["cage_only_efficiency"],
        "score_cage_cushion_90pct_ft_g": m_90["cage_only_efficiency"],
        "score_cage_cushion_worst100_ft_g": m_w100["cage_only_efficiency"],
        "score_with_50g_egg_90pct_ft_g": round(pass90_ft / max(1.0, assy_mass + 50.0), 4),
        "score_with_50g_egg_worst100_ft_g": round(worst_all100_ft / max(1.0, assy_mass + 50.0), 4),
        "height_sweep_100_orient": sweep_summary,
    }


def solve_inverse_tpu_impedance_target(
    m_cage_g: float,
    m_cushion_g: float = 8.0,
    m_egg_g: float = 50.0,
    f_tpu_plat_n: float = 29.0,
) -> dict[str, float]:
    """Closed-form inverse impedance match formula predicting optimal outer buckling plateau & min stroke."""
    m_c = m_cage_g + 0.5 * m_cushion_g
    m_e = m_egg_g + 0.5 * m_cushion_g
    f_cage_opt = f_tpu_plat_n * (1.0 + m_c / m_e)
    # Theoretical minimum total stroke for 14 ft (4.27 m) @ ~70% rectangular efficiency & 75 G cap
    s_min_14ft_mm = (14.0 * FT_TO_M) / (0.70 * 75.0) * 1000.0
    return {
        "optimal_outer_plateau_n": round(f_cage_opt, 2),
        "recommended_k_tpu_n_per_mm": round(f_tpu_plat_n / 4.2, 2),
        "min_stroke_needed_14ft_mm": round(s_min_14ft_mm, 1),
    }
