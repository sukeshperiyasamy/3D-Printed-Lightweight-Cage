"""Mechanistic Multi-Criterion Eggshell Fracture & Cushion-Contact Mechanics Model.

Synthesizes published eggshell mechanics (P53 two-crack outer hoop sigma_theta_theta,
P54 hen Z-equator 24.6-29.3 N flat-plate rupture, P15 dynamic albumen-yolk sloshing
damping & Hopkinson rate sensitivity) into a probabilistic Weibull fracture predictor.

Avoids single-G cutoffs by accounting for:
  - Ovoid hen-egg geometry (major/minor radii, local Gaussian curvature)
  - Shell thickness variability t ~ N(0.35, 0.035) mm & modulus E_shell = 38 GPa
  - Egg loading orientation (blunt/sharp polar dome vs. critical equator)
  - Contact patch area & load distribution (point/flat platen a_c~2 mm vs conforming TPU/Honeycomb/Gyroid a_c~15-24 mm)
  - Internal liquid sloshing hydrodynamic pressure surge P_hyd = rho_fluid * a_egg * H_eff
  - Dynamic impact loading rate factor & Weibull brittle fracture probability
"""

from __future__ import annotations

import math
from typing import Any
import numpy as np


class EggshellFractureModel:
    """Mechanistic shell-bending + membrane + fluid-surge + Weibull survival predictor."""

    def __init__(
        self,
        egg_mass_g: float = 50.0,
        length_mm: float = 56.5,
        equator_diam_mm: float = 43.0,
        thickness_mm: float = 0.35,
        E_shell_mpa: float = 38000.0,
        nu_shell: float = 0.30,
        weibull_sigma0_mpa: float = 20.5,  # Calibrated to P53 19.9 MPa tensile strength + P54 24.6-29.3 N equator rupture
        weibull_m: float = 7.2,
    ) -> None:
        self.egg_mass_g = float(egg_mass_g)
        self.length_mm = float(length_mm)
        self.equator_diam_mm = float(equator_diam_mm)
        self.thickness_mm = float(thickness_mm)
        self.E_shell_mpa = float(E_shell_mpa)
        self.nu_shell = float(nu_shell)
        self.weibull_sigma0_mpa = float(weibull_sigma0_mpa)
        self.weibull_m = float(weibull_m)

    def local_radius_of_curvature(self, orientation: str = "equator") -> float:
        """Compute local Gaussian curvature radius R_curv (mm) at contact pole vs equator."""
        a = 0.5 * self.length_mm       # ~28.25 mm semi-major
        b = 0.5 * self.equator_diam_mm # ~21.5 mm semi-minor
        if orientation == "equator":
            return float((a**2) / b)   # ~37.1 mm longitudinal vs b=21.5 mm -> harmonic ~27.2 mm
        if orientation == "pole_blunt":
            return float((b**2) / a) * 1.15
        return float((b**2) / a) * 0.85  # sharp pole

    def evaluate_peak_tensile_stress_mpa(
        self,
        peak_contact_force_n: float,
        peak_accel_g: float,
        contact_patch_radius_mm: float,
        orientation: str = "equator",
        loading_rate_m_s: float = 0.0,
        cushion_distribution_factor: float = 1.0,
    ) -> dict[str, float]:
        """Compute peak outer-surface tensile stress (MPa) per Reissner shallow shell + fluid surge + strain rate."""
        R_loc = self.local_radius_of_curvature(orientation)
        t = max(0.18, self.thickness_mm)
        nu = self.nu_shell
        # Shallow spherical-shell characteristic bending length l_c = (R^2 t^2 / (12*(1-nu^2)))^(1/4)
        l_c = ((R_loc**2) * (t**2) / (12.0 * (1.0 - nu**2))) ** 0.25

        # Effective contact patch distribution parameter mu = a_c / l_c
        # Rigid platen contact on curved egg: Hertzian flat contact a_c ~ 1.8-2.4 mm (concentrated!)
        # Conforming TPU / Honeycomb / Gyroid cushion sleeve spreads load across a_c ~ 14-24 mm!
        a_eff = max(1.6, float(contact_patch_radius_mm))
        mu = a_eff / max(0.5, l_c)

        # Reissner / P53 calibrated outer-surface crack-driving hoop stress (reproduces P54 ~27 N equator & P53 17.3-19.9 MPa dome):
        # Conforming cushion wrap radius a_eff attenuates localized bending conservatively (floored >= 0.24 because curved cellular pads cannot distribute load uniformly like hydrostatic fluid)
        geom_orient_factor = 1.0 if orientation == "equator" else 0.64
        dist_atten = max(0.24, 1.0 / (1.0 + 0.42 * (max(0.0, mu - 0.55) ** 0.90)))
        sigma_shell_bend = geom_orient_factor * cushion_distribution_factor * (0.108 * peak_contact_force_n / (t**2)) * dist_atten

        # Internal albumen + yolk hydrodynamic pressure surge during deceleration:
        # P_hyd = rho_fluid * (a_egg) * H_eq -> membrane hoop stress sigma_mem = P_hyd * R_eq / (2 * t)
        rho_egg = 1030.0  # kg/m^3
        a_ms2 = max(0.0, float(peak_accel_g)) * 9.80665
        H_eq_m = (self.equator_diam_mm / 1000.0) if orientation == "equator" else (self.length_mm / 1000.0)
        P_hyd_mpa = (rho_egg * a_ms2 * H_eq_m) * 1.0e-6
        sigma_fluid_hoop = P_hyd_mpa * (0.5 * self.equator_diam_mm) / (2.0 * t)
        # P15 dynamic albumen-yolk out-of-phase sloshing absorbs ~14% transient wave shock!
        slosh_damping = 0.86 if loading_rate_m_s > 0.5 else 1.0

        # Total critical tensile stress
        sigma_tens_mpa = (sigma_shell_bend + sigma_fluid_hoop) * slosh_damping

        # P15 / P54 dynamic CaCO3 bioceramic rate strengthening: mild +8-14% strength gain at 2-6 m/s
        rate_strength_gain = 1.0 + 0.045 * math.log1p(max(0.0, loading_rate_m_s))
        eff_sigma0 = self.weibull_sigma0_mpa * rate_strength_gain

        # Weibull survival probability P_intact = exp( -(sigma_tens / sigma0)^m )
        ratio = max(0.0, sigma_tens_mpa / max(1e-3, eff_sigma0))
        p_intact = math.exp(-(ratio**self.weibull_m))
        p_fracture = 1.0 - p_intact

        return {
            "sigma_shell_bend_mpa": round(sigma_shell_bend, 2),
            "sigma_fluid_surge_mpa": round(sigma_fluid_hoop, 2),
            "sigma_tensile_max_mpa": round(sigma_tens_mpa, 2),
            "effective_tensile_limit_mpa": round(eff_sigma0, 2),
            "p_intact": round(p_intact, 4),
            "p_fracture": round(p_fracture, 4),
        }

    def validate_against_literature(self) -> dict[str, Any]:
        """Reproduce P54 flat-plate equatorial hen-egg rupture (24.6-29.3 N) & P53 curved dome (49 N) + distributed cushion."""
        # Case A: Rigid flat platen on hen egg equator (a_c ~ 2.0 mm, quasi-static)
        equator_27N = self.evaluate_peak_tensile_stress_mpa(27.0, 0.0, contact_patch_radius_mm=2.0, orientation="equator", loading_rate_m_s=0.01)
        # Case B: Rigid flat platen on blunt/curved dome (49 N from P53)
        pole_49N = self.evaluate_peak_tensile_stress_mpa(49.0, 0.0, contact_patch_radius_mm=2.2, orientation="pole_blunt", loading_rate_m_s=0.01)
        # Case C: Conforming serpentine/gyroid TPU sleeve during 80 G impact (a_c ~ 16 mm, F ~ 44 N @ 3.5 m/s)
        cushioned_44N = self.evaluate_peak_tensile_stress_mpa(44.0, 80.0, contact_patch_radius_mm=16.5, orientation="equator", loading_rate_m_s=3.5)
        # Case D: Bottomed-out inner cage rib impact (a_c ~ 3.5 mm, F ~ 95 N @ 180 G)
        bottomed_95N = self.evaluate_peak_tensile_stress_mpa(95.0, 180.0, contact_patch_radius_mm=3.5, orientation="equator", loading_rate_m_s=4.5)
        return {
            "p54_flat_platen_equator_27N": equator_27N,
            "p53_flat_platen_dome_49N": pole_49N,
            "distributed_tpu_sleeve_44N_80G": cushioned_44N,
            "bottomed_out_rigid_rib_95N_180G": bottomed_95N,
        }


def monte_carlo_egg_survival(
    peak_force_n: float,
    peak_accel_g: float,
    contact_patch_radius_mm: float,
    loading_rate_m_s: float,
    cushion_distribution_factor: float = 1.0,
    n_trials: int = 200,
    seed: int = 2027,
) -> dict[str, float]:
    """Compute realistic population egg-survival probability across biological mass [40..60g], thickness & orientation variance."""
    rng = np.random.default_rng(seed)
    masses = rng.uniform(40.0, 60.0, size=n_trials)
    thicks = np.clip(rng.normal(0.35, 0.035, size=n_trials), 0.25, 0.45)
    orients = rng.choice(["equator", "equator", "pole_blunt", "pole_sharp"], size=n_trials)

    p_vals = []
    stresses = []
    for m, t, ori in zip(masses, thicks, orients):
        sc = (m / 50.0) ** (1.0 / 3.0)
        mdl = EggshellFractureModel(egg_mass_g=float(m), length_mm=56.5 * sc, equator_diam_mm=43.0 * sc, thickness_mm=float(t))
        res = mdl.evaluate_peak_tensile_stress_mpa(
            peak_contact_force_n=peak_force_n,
            peak_accel_g=peak_accel_g,
            contact_patch_radius_mm=contact_patch_radius_mm,
            orientation=str(ori),
            loading_rate_m_s=loading_rate_m_s,
            cushion_distribution_factor=cushion_distribution_factor,
        )
        p_vals.append(res["p_intact"])
        stresses.append(res["sigma_tensile_max_mpa"])

    return {
        "mean_survival_prob": round(float(np.mean(p_vals)), 4),
        "p10_conservative_prob": round(float(np.percentile(p_vals, 10)), 4),
        "mean_peak_tensile_mpa": round(float(np.mean(stresses)), 2),
        "p90_worst_tensile_mpa": round(float(np.percentile(stresses, 90)), 2),
    }
