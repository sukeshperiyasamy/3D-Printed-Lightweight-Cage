"""WS-B Step 1: diagnose the P1_TOPO_DUAL_PA12 compression failure mode.

Reads the existing quarter-symmetry C3D8I NL run (inp + final-increment frd) and
prints a compact JSON summary:
  * per-z-slice solid area (full cube) -> weakest-slice yield load sigma_y * A_min
  * plastic-zone (von Mises >= initial yield) distribution by z band and region
  * lateral displacement per z band (buckling signature)
Never loads the frd into LLM context; writes simulations/p1_redesign/p1_failure_map.json.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from simulations.calculix_fea import _parse_frd_nodal_disp_and_stress  # noqa: E402

RUN_DIR = ROOT / "simulations" / "impact" / "reconciliation_audit" / "p1_topo_dual_nl"
JOB = "P1_TOPO_DUAL_PA12_NL"
OUT = ROOT / "simulations" / "p1_redesign" / "p1_failure_map.json"


def parse_inp(inp: Path) -> tuple[np.ndarray, np.ndarray]:
    nodes: list[tuple[float, float, float]] = []
    elems: list[list[int]] = []
    mode = None
    for ln in inp.read_text(encoding="utf-8").splitlines():
        if ln.startswith("*"):
            u = ln.upper()
            mode = "N" if u.startswith("*NODE") and "PRINT" not in u and "FILE" not in u else ("E" if u.startswith("*ELEMENT") else None)
            continue
        if mode == "N":
            p = ln.split(",")
            nodes.append((float(p[1]), float(p[2]), float(p[3])))
        elif mode == "E":
            p = [int(v) for v in ln.split(",")]
            elems.append(p[1:9])
    return np.asarray(nodes), np.asarray(elems, dtype=np.int64) - 1


def von_mises(s: np.ndarray) -> np.ndarray:
    sxx, syy, szz, sxy, syz, szx = s.T
    return np.sqrt(0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2) + 3.0 * (sxy**2 + syz**2 + szx**2))


def main() -> int:
    mats = json.loads((ROOT / "materials" / "materials_db.json").read_text(encoding="utf-8"))["materials"]
    sig_y = float(mats["PA12_MJF"]["yield_strength_compression_mpa"]["nominal"])
    sig_y0 = 0.82 * sig_y  # initial yield used in nonlinear_fea *PLASTIC

    coords, hexes = parse_inp(RUN_DIR / f"{JOB}_nl.inp")
    cent = coords[hexes].mean(axis=1)
    d = np.ptp(coords[hexes[0]], axis=0)  # voxel pitch (dx, dy, dz)
    dx, dy, dz = float(d[0]), float(d[1]), float(d[2])

    # --- 1) weakest horizontal slice (full-cube area, x4 symmetry) ---
    zb = np.floor(cent[:, 2] / dz).astype(int)
    nz = int(zb.max()) + 1
    area = np.bincount(zb, minlength=nz) * dx * dy * 4.0  # mm^2
    z_mid = (np.arange(nz) + 0.5) * dz
    interior = (z_mid > 4.0) & (z_mid < 96.0)  # exclude bearing plates
    i_min = int(np.argmin(np.where(interior, area, np.inf)))
    a_min = float(area[i_min])

    # --- 2) final-increment plastic zone + lateral displacement ---
    frd = _parse_frd_nodal_disp_and_stress(RUN_DIR / f"{JOB}_nl.frd")
    n_nodes = len(coords)
    S = np.zeros((n_nodes, 6))
    U = np.zeros((n_nodes, 3))
    for nid, v in frd.get("stress", {}).items():
        if nid <= n_nodes:
            S[nid - 1] = v
    for nid, v in frd.get("disp", {}).items():
        if nid <= n_nodes:
            U[nid - 1] = v
    vm = von_mises(S)
    plastic = vm >= sig_y0

    # regions in quarter model: symmetry planes at x=50, y=50; cube centre (50,50)
    r_axis = np.hypot(coords[:, 0] - 50.0, coords[:, 1] - 50.0)
    region = np.where(r_axis < 30.0, "cavity_ring_r<30",
              np.where((coords[:, 0] < 15.0) & (coords[:, 1] < 15.0), "corner_column",
              np.where((coords[:, 0] < 8.0) | (coords[:, 1] < 8.0), "outer_face_wall", "mid_web")))
    bands = [(0, 10), (10, 30), (30, 50), (50, 70), (70, 90), (90, 100.1)]
    band_rows = []
    for lo, hi in bands:
        m = (coords[:, 2] >= lo) & (coords[:, 2] < hi)
        lat = np.hypot(U[m, 0], U[m, 1]) if m.any() else np.array([0.0])
        band_rows.append({
            "z_band_mm": f"{lo}-{int(hi)}",
            "nodes": int(m.sum()),
            "plastic_frac": round(float(plastic[m].mean()) if m.any() else 0.0, 3),
            "p95_vm_mpa": round(float(np.percentile(vm[m], 95)) if m.any() else 0.0, 1),
            "max_lateral_disp_mm": round(float(lat.max()), 3),
            "min_slice_area_mm2": round(float(area[(z_mid >= lo) & (z_mid < hi)].min()), 1),
        })
    reg_rows = {}
    for r in np.unique(region):
        m = region == r
        reg_rows[str(r)] = {"nodes": int(m.sum()), "plastic_frac": round(float(plastic[m].mean()), 3),
                            "share_of_all_plastic": round(float(plastic[m].sum() / max(1, plastic.sum())), 3)}

    nl = json.loads((ROOT / "optimization" / "cad_fea_reconciliation_results.json").read_text(encoding="utf-8"))["p1_topo_dual_pa12_nonlinear"]
    peak = float(nl["nonlinear"]["peak_nonlinear_load_N"])
    yield_slice_load = sig_y * a_min
    lat_max = max(r["max_lateral_disp_mm"] for r in band_rows)
    verdict = (
        "YIELD-GOVERNED weakest slice (peak within 25% of sigma_y*A_min): thicken the minimum-area z band"
        if peak >= 0.75 * yield_slice_load else
        "STABILITY/BENDING-GOVERNED (peak << sigma_y*A_min): members bend/buckle before the section yields; "
        "raise member slenderness margin (thicker, shorter, straighter vertical load paths)"
    )
    out = {
        "data_class": "solid FEA post-processing (uncalibrated material, PA12_MJF nominal)",
        "mesh": {"pitch_mm": [round(dx, 3), round(dy, 3), round(dz, 3)], "n_hex_quarter": int(len(hexes)),
                 "elements_across_2mm_feature": round(2.0 / dx, 2)},
        "peak_nl_load_N": peak,
        "sigma_y_comp_mpa": sig_y,
        "weakest_interior_slice": {"z_mm": round(float(z_mid[i_min]), 2), "area_mm2": round(a_min, 1),
                                   "yield_load_sigma_y_x_Amin_N": round(yield_slice_load, 1)},
        "peak_over_slice_yield_load": round(peak / yield_slice_load, 3),
        "mean_interior_slice_area_mm2": round(float(area[interior].mean()), 1),
        "slice_area_cov": round(float(area[interior].std() / area[interior].mean()), 3),
        "final_increment_plastic_node_frac": round(float(plastic.mean()), 3),
        "max_lateral_disp_mm_at_4mm_stroke": lat_max,
        "z_bands": band_rows,
        "regions": reg_rows,
        "verdict": verdict,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
