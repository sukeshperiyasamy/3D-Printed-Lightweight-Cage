"""Analytical egg-drop impact physics & competition score estimator for Prototype 2."""

from __future__ import annotations

import math
from typing import Any

from optimization.official_scoring import compute_competition_metrics

G_ACCEL = 9.80665
FT_TO_M = 0.3048


def analyze_egg_drop_case(
    drop_height_ft: float,
    cage_mass_g: float,
    cushion_mass_g: float = 10.0,
    egg_mass_g: float = 50.0,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
    effective_crush_stroke_mm: float = 20.0,
    rebound_coeff_e: float = 0.25,
    triangular_pulse_factor: float = 2.0,
) -> dict[str, Any]:
    """Compute free-fall impact kinematics, required energy absorption, and official ICAMC 2027 P-score."""
    h_m = drop_height_ft * FT_TO_M
    metrics = compute_competition_metrics(
        outer_cage_mass_g=cage_mass_g,
        cushion_mass_g=cushion_mass_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=egg_mass_g,
        survived_drop_height_ft=drop_height_ft,
    )
    m_assy_incl_egg_g = metrics["total_assembly_mass_g"]
    m_total_kg = m_assy_incl_egg_g / 1000.0

    v_impact = math.sqrt(2.0 * G_ACCEL * h_m)
    energy_total_j = m_total_kg * G_ACCEL * h_m
    energy_egg_j = (egg_mass_g / 1000.0) * G_ACCEL * h_m
    momentum_kg_m_s = m_total_kg * v_impact * (1.0 + rebound_coeff_e)

    d_m = effective_crush_stroke_mm / 1000.0
    a_avg_m_s2 = (v_impact**2) / (2.0 * d_m)
    a_avg_g = a_avg_m_s2 / G_ACCEL
    a_peak_g = a_avg_g * triangular_pulse_factor
    f_peak_egg_n = (egg_mass_g / 1000.0) * a_peak_g * G_ACCEL
    f_peak_total_n = m_total_kg * a_peak_g * G_ACCEL

    return {
        "drop_height_ft": drop_height_ft,
        "drop_height_m": round(h_m, 3),
        "impact_velocity_m_s": round(v_impact, 3),
        "cage_mass_g": cage_mass_g,
        "assembly_mass_incl_egg_g": m_assy_incl_egg_g,
        **metrics,
        "total_impact_energy_J": round(energy_total_j, 3),
        "egg_kinetic_energy_J": round(energy_egg_j, 3),
        "impulse_with_rebound_Ns": round(momentum_kg_m_s, 3),
        "effective_crush_stroke_mm": effective_crush_stroke_mm,
        "mean_deceleration_G": round(a_avg_g, 1),
        "estimated_peak_deceleration_G": round(a_peak_g, 1),
        "estimated_peak_egg_contact_force_N": round(f_peak_egg_n, 1),
        "estimated_peak_cage_ground_force_N": round(f_peak_total_n, 1),
        "score_P_official_ft_per_g": metrics["official_competition_score"],
        "score_P_ft_per_g_incl_egg": metrics["official_competition_score"],
        "cage_only_efficiency_diagnostic_ft_per_g": metrics["cage_only_efficiency"],
    }


if __name__ == "__main__":
    import json

    samples = [analyze_egg_drop_case(h, cage_mass_g=60.0, cushion_mass_g=10.0) for h in (4.0, 8.0, 12.0, 16.0)]
    print(json.dumps(samples, indent=2))
