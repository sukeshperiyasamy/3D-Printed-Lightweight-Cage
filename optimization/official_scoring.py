"""Canonical ICAMC 2027 Official Competition Scoring Module.

Official rule definition for Stage 3 Prototype 2 (Egg-Drop):
    P = survived_drop_height_ft / total_assembly_mass_g

where total_assembly_mass_g includes EVERY component dropped:
    protector_mass_g = outer_cage_mass_g + cushion_mass_g + fittings_mass_g + adhesive_mass_g
    total_assembly_mass_g = protector_mass_g + egg_mass_g

`cage_only_efficiency = survived_drop_height_ft / protector_mass_g` is computed
strictly as a secondary mass-efficiency diagnostic and MUST NEVER be labeled or
used as the official competition score.
"""

from __future__ import annotations

from typing import Any

EGG_MASS_GRID_G: tuple[float, ...] = (40.0, 45.0, 50.0, 55.0, 60.0)
NOMINAL_EGG_MASS_G: float = 50.0


def compute_competition_metrics(
    outer_cage_mass_g: float,
    cushion_mass_g: float,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
    egg_mass_g: float = NOMINAL_EGG_MASS_G,
    survived_drop_height_ft: float = 0.0,
    height_cap_ft: float | None = None,
) -> dict[str, float]:
    """Compute canonical ICAMC 2027 mass breakdown and official competition score.

    ``height_cap_ft`` (optional) models a venue maximum drop height: the scored
    height becomes min(survived, cap). Default None keeps the uncapped behaviour.
    """
    outer_cage = max(0.0, float(outer_cage_mass_g))
    cushion = max(0.0, float(cushion_mass_g))
    fittings = max(0.0, float(fittings_mass_g))
    adhesive = max(0.0, float(adhesive_mass_g))
    egg = max(0.0, float(egg_mass_g))
    height_ft = max(0.0, float(survived_drop_height_ft))
    if height_cap_ft is not None:
        height_ft = min(height_ft, max(0.0, float(height_cap_ft)))

    protector_mass_g = outer_cage + cushion + fittings + adhesive
    total_assembly_mass_g = protector_mass_g + egg

    cage_only_efficiency = height_ft / protector_mass_g if protector_mass_g > 1e-9 else 0.0
    official_competition_score = height_ft / total_assembly_mass_g if total_assembly_mass_g > 1e-9 else 0.0

    return {
        "outer_cage_mass_g": round(outer_cage, 3),
        "cushion_mass_g": round(cushion, 3),
        "fittings_mass_g": round(fittings, 3),
        "adhesive_mass_g": round(adhesive, 3),
        "egg_mass_g": round(egg, 3),
        "protector_mass_g": round(protector_mass_g, 3),
        "total_assembly_mass_g": round(total_assembly_mass_g, 3),
        "survived_drop_height_ft": round(height_ft, 3),
        "cage_only_efficiency": round(cage_only_efficiency, 4),
        "official_competition_score": round(official_competition_score, 4),
    }


def evaluate_egg_mass_grid(
    outer_cage_mass_g: float,
    cushion_mass_g: float,
    fittings_mass_g: float = 0.0,
    adhesive_mass_g: float = 0.0,
    height_by_egg_mass_g: dict[float, float] | float = 0.0,
    egg_masses_g: tuple[float, ...] = EGG_MASS_GRID_G,
    height_cap_ft: float | None = None,
) -> dict[str, Any]:
    """Evaluate official competition score across egg masses {40, 45, 50, 55, 60} g."""
    per_egg: dict[str, dict[str, float]] = {}
    scores: list[float] = []
    heights: list[float] = []

    for m_e in egg_masses_g:
        if isinstance(height_by_egg_mass_g, dict):
            # Support float or int string keys cleanly
            h_ft = float(
                height_by_egg_mass_g.get(
                    m_e,
                    height_by_egg_mass_g.get(int(m_e), height_by_egg_mass_g.get(str(int(m_e)), 0.0)),
                )
            )
        else:
            h_ft = float(height_by_egg_mass_g)
        metrics = compute_competition_metrics(
            outer_cage_mass_g=outer_cage_mass_g,
            cushion_mass_g=cushion_mass_g,
            fittings_mass_g=fittings_mass_g,
            adhesive_mass_g=adhesive_mass_g,
            egg_mass_g=float(m_e),
            survived_drop_height_ft=h_ft,
            height_cap_ft=height_cap_ft,
        )
        key = f"{int(m_e)}g"
        per_egg[key] = metrics
        scores.append(metrics["official_competition_score"])
        heights.append(h_ft)

    mean_score = sum(scores) / len(scores) if scores else 0.0
    worst_score = min(scores) if scores else 0.0
    worst_height = min(heights) if heights else 0.0
    nominal = per_egg.get("50g") or compute_competition_metrics(
        outer_cage_mass_g=outer_cage_mass_g,
        cushion_mass_g=cushion_mass_g,
        fittings_mass_g=fittings_mass_g,
        adhesive_mass_g=adhesive_mass_g,
        egg_mass_g=NOMINAL_EGG_MASS_G,
        survived_drop_height_ft=float(heights[0] if heights else 0.0),
        height_cap_ft=height_cap_ft,
    )
    if height_cap_ft is not None:
        heights = [min(h, float(height_cap_ft)) for h in heights]
    worst_height = min(heights) if heights else 0.0
    return {
        "nominal_50g": nominal,
        "per_egg_mass": per_egg,
        "official_score_40g": per_egg.get("40g", {}).get("official_competition_score", 0.0),
        "official_score_45g": per_egg.get("45g", {}).get("official_competition_score", 0.0),
        "official_score_50g": nominal["official_competition_score"],
        "official_score_55g": per_egg.get("55g", {}).get("official_competition_score", 0.0),
        "official_score_60g": per_egg.get("60g", {}).get("official_competition_score", 0.0),
        "official_score_mean_40_60": round(mean_score, 4),
        "official_score_worst_40_60": round(worst_score, 4),
        "worst_survived_height_ft": round(worst_height, 3),
    }


def rank_candidates_by_official_score(candidates: list[dict[str, Any]], score_key: str = "official_competition_score") -> list[dict[str, Any]]:
    """Return a copy of candidates sorted strictly descending by official competition score."""
    ranked = [dict(c) for c in candidates]
    ranked.sort(key=lambda r: (float(r.get(score_key, 0.0)), float(r.get("survived_drop_height_ft", 0.0))), reverse=True)
    for idx, row in enumerate(ranked, start=1):
        row["official_rank"] = idx
    return ranked
