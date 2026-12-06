"""Task 5: Headless OrcaSlicer G-code slicing, filament mass, print time, and DfAM audit."""

from __future__ import annotations

import json
import re
import subprocess
import zipfile
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parent.parent
ORCA_EXE = Path(r"C:\Users\LOKIKENDE\tools\OrcaSlicer\orca-slicer.exe")


def slice_stl_in_orcaslicer(
    stl_path: Path,
    out_3mf: Path,
    material_id: str = "PLA_STD",
    layer_height_mm: float = 0.20,
    nozzle_mm: float = 0.40,
    wall_loops: int = 4,
    infill_pct: int = 100,
    enable_support: bool = False,
) -> dict[str, Any]:
    """Slice an STL using OrcaSlicer CLI and parse real G-code mass, volume, time, and cost."""
    if not ORCA_EXE.exists():
        raise FileNotFoundError(f"OrcaSlicer executable not found at {ORCA_EXE}")

    mat_db = json.loads((PROJECT_ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    mat = mat_db.get(material_id, mat_db["PLA_STD"])
    density = float(mat["density_g_cm3"]["nominal"])
    cost_mid = 0.5 * (float(mat["cost_inr_per_kg"]["min"]) + float(mat["cost_inr_per_kg"]["max"]))

    cfg_dir = PROJECT_ROOT / "configs" / "slicer"
    cfg_dir.mkdir(parents=True, exist_ok=True)
    out_3mf.parent.mkdir(parents=True, exist_ok=True)

    # Dynamic machine/process/filament JSONs per material & nozzle
    mach_json = cfg_dir / f"machine_{nozzle_mm:.2f}.json"
    mach_json.write_text(
        json.dumps(
            {
                "type": "machine",
                "name": f"ICAMC_Generic_{nozzle_mm:.2f}",
                "from": "system",
                "nozzle_diameter": [f"{nozzle_mm:.2f}"],
                "printable_area": ["0x0", "256x0", "256x256", "0x256"],
                "printable_height": "256",
                "use_relative_e_distances": "1",
                "before_layer_change_gcode": "G92 E0\n",
                "machine_start_gcode": "G28\nG92 E0\n",
                "machine_end_gcode": "M104 S0\nM140 S0\nM84\n",
                "gcode_flavor": "marlin2",
                "machine_max_acceleration_x": ["10000", "10000"],
                "machine_max_acceleration_y": ["10000", "10000"],
                "machine_max_acceleration_z": ["500", "500"],
                "machine_max_acceleration_e": ["5000", "5000"],
                "machine_max_speed_x": ["500", "500"],
                "machine_max_speed_y": ["500", "500"],
                "machine_max_speed_z": ["20", "20"],
                "machine_max_speed_e": ["45", "45"],
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    lw = round(nozzle_mm * 1.05, 2)
    proc_json = cfg_dir / f"process_{layer_height_mm:.2f}_{infill_pct}.json"
    proc_json.write_text(
        json.dumps(
            {
                "type": "process",
                "name": f"ICAMC_{layer_height_mm:.2f}",
                "from": "system",
                "layer_height": f"{layer_height_mm:.2f}",
                "initial_layer_print_height": f"{layer_height_mm:.2f}",
                "line_width": f"{lw:.2f}",
                "outer_wall_line_width": f"{lw:.2f}",
                "inner_wall_line_width": f"{round(nozzle_mm * 1.12, 2):.2f}",
                "wall_generator": "classic",
                "wall_loops": str(wall_loops),
                "top_shell_layers": "4",
                "bottom_shell_layers": "4",
                "sparse_infill_density": f"{infill_pct}%",
                "sparse_infill_pattern": "rectilinear",
                "enable_support": "1" if enable_support else "0",
                "detect_overhang_wall": "1",
                "outer_wall_speed": "120",
                "inner_wall_speed": "180",
                "sparse_infill_speed": "200",
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    ftype_map = {"PLA_STD": "PLA", "PLA_PLUS": "PLA", "PETG": "PETG", "CF_PETG": "PETG-CF", "CF_PA": "PA-CF", "TPU_95A": "TPU"}
    nozzle_temp = {"PLA_STD": "210", "PLA_PLUS": "215", "PETG": "240", "CF_PETG": "255", "CF_PA": "280", "TPU_95A": "225"}.get(material_id, "215")
    bed_temp = {"PLA_STD": "60", "PLA_PLUS": "60", "PETG": "80", "CF_PETG": "80", "CF_PA": "100", "TPU_95A": "50"}.get(material_id, "60")
    fan_spd = "100" if "PLA" in material_id else ("40" if "PETG" in material_id else "20")

    fil_json = cfg_dir / f"filament_{material_id}.json"
    fil_json.write_text(
        json.dumps(
            {
                "type": "filament",
                "name": f"ICAMC_{material_id}",
                "from": "system",
                "filament_type": [ftype_map.get(material_id, "PLA")],
                "filament_density": [f"{density:.2f}"],
                "filament_diameter": ["1.75"],
                "filament_flow_ratio": ["0.98"],
                "nozzle_temperature": [nozzle_temp],
                "nozzle_temperature_initial_layer": [nozzle_temp],
                "hot_plate_temp": [bed_temp],
                "hot_plate_temp_initial_layer": [bed_temp],
                "fan_max_speed": [fan_spd],
                "fan_min_speed": [fan_spd],
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    cmd = [
        str(ORCA_EXE),
        "--load-settings", f"{mach_json};{proc_json}",
        "--load-filaments", str(fil_json),
        "--arrange", "1",
        "--slice", "0",
        "--export-3mf", str(out_3mf),
        str(stl_path),
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=240)
    if proc.returncode != 0 or not out_3mf.exists():
        return {"stl": str(stl_path), "error": f"OrcaSlicer failed (rc={proc.returncode}): {proc.stderr[-400:]}"}

    with zipfile.ZipFile(out_3mf) as zf:
        gcode = zf.read("Metadata/plate_1.gcode").decode("utf-8", errors="replace")
        model_cfg = zf.read("Metadata/model_settings.config").decode("utf-8", errors="replace")

    def _find(pattern: str, default: str = "") -> str:
        m = re.search(pattern, gcode)
        return m.group(1).strip() if m else default

    fil_mm = float(_find(r"filament used \[mm\]\s*=\s*([0-9.]+)", "0"))
    fil_cm3 = float(_find(r"filament used \[cm3\]\s*=\s*([0-9.]+)", "0"))
    fil_g = float(_find(r"filament used \[g\]\s*=\s*([0-9.]+)", "0"))
    layers = int(_find(r"total layers count\s*=\s*([0-9]+)", "0"))
    time_str = _find(r"estimated printing time \(normal mode\)\s*=\s*([^\r\n]+)", "unknown")

    # Convert print time string like "1d 0h 34m 12s" or "21h 56m 26s" to hours
    d_m = re.search(r"(\d+)d", time_str)
    h_m = re.search(r"(\d+)h", time_str)
    m_m = re.search(r"(\d+)m", time_str)
    s_m = re.search(r"(\d+)s", time_str)
    print_hours = (
        (24.0 * int(d_m.group(1)) if d_m else 0.0)
        + (int(h_m.group(1)) if h_m else 0)
        + (int(m_m.group(1)) if m_m else 0) / 60.0
        + (int(s_m.group(1)) if s_m else 0) / 3600.0
    )

    # Mesh defect check from OrcaSlicer model_settings
    defects_m = re.search(r'edges_fixed="(\d+)" degenerate_facets="(\d+)" facets_removed="(\d+)"', model_cfg)
    mesh_repairs = defects_m.groups() if defects_m else ("0", "0", "0")

    return {
        "stl_file": stl_path.name,
        "output_3mf": str(out_3mf),
        "material_id": material_id,
        "nozzle_mm": nozzle_mm,
        "layer_height_mm": layer_height_mm,
        "filament_used_m": round(fil_mm / 1000.0, 2),
        "filament_used_cm3": round(fil_cm3, 2),
        "slicer_mass_g": round(fil_g, 2),
        "total_layers": layers,
        "estimated_print_time": time_str,
        "estimated_print_hours": round(print_hours, 2),
        "estimated_material_cost_inr": round((fil_g / 1000.0) * cost_mid, 1),
        "slicer_mesh_repairs": {"edges_fixed": int(mesh_repairs[0]), "degenerate": int(mesh_repairs[1]), "removed": int(mesh_repairs[2])},
    }
