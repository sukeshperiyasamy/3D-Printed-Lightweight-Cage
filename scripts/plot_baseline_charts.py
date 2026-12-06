"""Generate publication-quality engineering summary charts for OCT-BASE-001."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from cad.octet_truss import build_octet_graph
from simulations.beam_fea import run_beam_compression_fea


def main() -> int:
    fea_sum = json.loads(
        (PROJECT_ROOT / "simulations" / "compression" / "OCT-BASE-001_fea_summary.json").read_text(encoding="utf-8")
    )
    cfg = json.loads((PROJECT_ROOT / "configs" / "baseline_octet.json").read_text(encoding="utf-8"))
    mat = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"][
        cfg["material_id"]
    ]

    plots_dir = PROJECT_ROOT / "outputs" / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    # 1. Solver & Mesh Convergence Stiffness Comparison
    labels = [
        "Analytical\n(Deshpande-Fleck)",
        "Python Beam\n(Frictionless, Ez)",
        "Python Beam\n(Bonded, Ez)",
        "CalculiX B32\n(3D Beam, Ez)",
        "CalculiX C3D8I\n(1.00mm Hex)",
        "CalculiX C3D8I\n(0.80mm Hex)",
        "CalculiX C3D8\n(0.625mm Hex)",
    ]
    stiff_vals = [
        fea_sum["analytical_benchmark"]["analytical_stiffness_n_per_mm"],
        fea_sum["beam_fea_Ez_frictionless"]["effective_stiffness_n_per_mm"],
        fea_sum["beam_fea_Ez_bonded"]["effective_stiffness_n_per_mm"],
        fea_sum["calculix_B32_verification"]["effective_stiffness_n_per_mm"],
        fea_sum["calculix_C3D8I_coarse_100"]["effective_stiffness_n_per_mm"],
        fea_sum["calculix_C3D8I_med_080"]["effective_stiffness_n_per_mm"],
        fea_sum["calculix_C3D8_fine_0625"]["effective_stiffness_n_per_mm"],
    ]

    fig, ax = plt.subplots(figsize=(11, 5.2), dpi=160)
    colors = ["#7D8597", "#2A9D8F", "#264653", "#E9C46A", "#F4A261", "#E76F51", "#9B2226"]
    bars = ax.bar(labels, stiff_vals, color=colors, edgecolor="#222222", linewidth=0.8)
    for b, val in zip(bars, stiff_vals):
        ax.text(b.get_x() + b.get_width() / 2.0, val + 150, f"{val:,.0f}", ha="center", va="bottom", fontsize=9)
    ax.set_ylabel("Effective Axial Stiffness (N/mm)")
    ax.set_title("OCT-BASE-001 (PLA_STD, Ez = 2600 MPa): Solver & Mesh Convergence Benchmark")
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_ylim(0, max(stiff_vals) * 1.18)
    plt.tight_layout()
    plt.savefig(plots_dir / "OCT-BASE-001_solver_comparison.png")
    plt.close(fig)

    # 2. Strut Diameter Sweep (1.6 mm -> 3.0 mm) via fast Python 3D Frame FEA
    diameters = [1.6, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0]
    sweep_rows = []
    E_z = float(mat["youngs_modulus_z_mpa"]["nominal"])
    nu = float(mat["poisson_ratio"])
    sigma_c = float(mat["yield_strength_compression_mpa"]["nominal"])
    sigma_tz = float(mat["tensile_strength_z_mpa"]["nominal"])
    rho = float(mat["density_g_cm3"]["nominal"])

    # Use body volume scaling factor calibrated from baseline CAD vs graph total strut volume
    geom_sum = json.loads((PROJECT_ROOT / "geometry" / "OCT-BASE-001_summary.json").read_text(encoding="utf-8"))
    base_d = float(cfg["strut_diameter_mm"])
    base_mass = float(geom_sum["estimated_total_mass_g"])

    for d in diameters:
        c_tmp = dict(cfg)
        c_tmp["strut_diameter_mm"] = d
        g_tmp = build_octet_graph(c_tmp)
        # Analytical strut volume + 1.6mm top/bot plates (~29 cm^3 approx) adjusted with baseline overlap factor
        L_tot = float(np.sum(np.linalg.norm(g_tmp.nodes[g_tmp.edges[:, 1]] - g_tmp.nodes[g_tmp.edges[:, 0]], axis=1)))
        strut_vol = L_tot * np.pi * (0.5 * d) ** 2
        # Baseline plate/overlap offset = exact baseline vol - baseline raw strut vol
        base_strut_vol = geom_sum["graph_stats"]["total_strut_length_mm"] * np.pi * (0.5 * base_d) ** 2
        offset_vol = geom_sum["total_volume_mm3"] - base_strut_vol
        est_mass_g = ((strut_vol + offset_vol) / 1000.0) * rho * float(cfg.get("print_fill_factor", 0.97))

        res = run_beam_compression_fea(
            g_tmp, E_mpa=E_z, poisson=nu, sigma_yield_comp_mpa=sigma_c, sigma_tensile_z_mpa=sigma_tz,
            platen_friction="frictionless", estimated_mass_g=est_mass_g,
        )
        sweep_rows.append(
            {
                "d_mm": d,
                "mass_g": round(est_mass_g, 2),
                "euler_pin_n": res["load_local_euler_pin_k1_n"],
                "euler_k07_n": res["load_local_euler_k07_n"],
                "comp_yield_n": res["load_first_comp_yield_n"],
                "global_buckle_n": res["load_global_eigen_buckle_n"],
                "conservative_onset_n": res["conservative_failure_onset_n"],
                "specific_onset_n_per_g": res["specific_onset_n_per_g"],
            }
        )

    sweep_path = PROJECT_ROOT / "simulations" / "compression" / "OCT-BASE-001_diameter_sweep.json"
    sweep_path.write_text(json.dumps(sweep_rows, indent=2), encoding="utf-8")

    ds = [r["d_mm"] for r in sweep_rows]
    masses = [r["mass_g"] for r in sweep_rows]
    spec_n = [r["specific_onset_n_per_g"] for r in sweep_rows]
    eul_k07 = [r["euler_k07_n"] / r["mass_g"] for r in sweep_rows]
    yld_spec = [r["comp_yield_n"] / r["mass_g"] for r in sweep_rows]

    fig, ax1 = plt.subplots(figsize=(9.5, 5.2), dpi=160)
    ax1.plot(ds, spec_n, "o-", color="#E76F51", linewidth=2.2, label="Conservative Onset (Euler K=1.0) [N/g]")
    ax1.plot(ds, eul_k07, "s--", color="#2A9D8F", linewidth=1.8, label="Bonded-Joint Euler (K=0.7) [N/g]")
    ax1.plot(ds, yld_spec, "^:", color="#264653", linewidth=1.8, label="First Compressive Fiber Yield [N/g]")
    ax1.set_xlabel("Strut Diameter d (mm)")
    ax1.set_ylabel("Specific Load-to-Mass Metric (N/g)")
    ax1.grid(True, linestyle="--", alpha=0.4)

    ax2 = ax1.twinx()
    ax2.plot(ds, masses, "d-", color="#6C757D", alpha=0.75, label="Estimated Total Mass (g)")
    ax2.axhline(200.0, color="#D62828", linestyle="-.", linewidth=1.4, label="Rule Mass Limit (200 g)")
    ax2.set_ylabel("Estimated Total Mass (g)", color="#495057")

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8.5)
    ax1.set_title("OCT-BASE-001 Strut Diameter Parametric Sweep (4x4x4 Octet-Truss, PLA_STD)")
    plt.tight_layout()
    plt.savefig(plots_dir / "OCT-BASE-001_diameter_sweep.png")
    plt.close(fig)
    print("Saved charts to outputs/plots/.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
