"""Compute Ashby structural efficiency indices from materials_db.json."""

from __future__ import annotations

import json
import math
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def main() -> int:
    db = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    rows = []
    for mid, m in db.items():
        rho = float(m["density_g_cm3"]["nominal"])
        ez = float(m["youngs_modulus_z_mpa"]["nominal"])
        exy = float(m["youngs_modulus_xy_mpa"]["nominal"])
        sc = float(m["yield_strength_compression_mpa"]["nominal"])
        tz = float(m["tensile_strength_z_mpa"]["nominal"])
        elong = float(m["elongation_at_break_pct"]["nominal"])
        rows.append(
            {
                "material_id": mid,
                "density_g_cm3": rho,
                "Ez_mpa": ez,
                "Exy_mpa": exy,
                "anisotropy_Exy_Ez": round(exy / ez, 2),
                "sigma_comp_mpa": sc,
                "sigma_tens_z_mpa": tz,
                "elongation_pct": elong,
                "ashby_buckling_Ez_sqrt_over_rho": round(math.sqrt(ez) / rho, 2),
                "ashby_stiffness_Ez_over_rho": round(ez / rho, 1),
                "ashby_comp_strength_over_rho": round(sc / rho, 2),
                "ashby_interlayer_tens_over_rho": round(tz / rho, 2),
                "printability_10": m["printability_score_10"],
            }
        )
    rows.sort(key=lambda r: r["ashby_buckling_Ez_sqrt_over_rho"], reverse=True)
    out = PROJECT_ROOT / "materials" / "ashby_material_ranking.json"
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(json.dumps(rows, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
