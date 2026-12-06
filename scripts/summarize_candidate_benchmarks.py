"""Fetch full bibliographic metadata via OpenAlex batch filter & summarize candidate benchmark sections from local full texts."""

from __future__ import annotations

import json
import re
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"


def inspect_local_text(path: Path) -> dict:
    txt = path.read_text(encoding="utf-8", errors="ignore")
    # Extract lines with strong numeric / experimental indicators
    hits = []
    kw = re.compile(
        r"(specimen|cell size|strut|thickness|relative density|compression|impact|drop|velocity|mm/min|kN|MPa|J/g|SEA|plateau|hysteresis|cyclic|modulus|PA12|PLA|PETG|TPU|SLS|MJF|FDM|Table \d)",
        re.IGNORECASE,
    )
    for idx, line in enumerate(txt.splitlines(), 1):
        s = line.strip()
        if not s:
            continue
        if kw.search(s) and re.search(r"\d", s) and len(s) < 350:
            hits.append(f"L{idx}: {s}")
            if len(hits) >= 25:
                break
    return {
        "file": path.name,
        "chars": len(txt),
        "lines": len(txt.splitlines()),
        "key_numeric_lines": hits,
    }


def main() -> int:
    # Candidate papers in core set
    cand_files = [
        "P02_ACS_Materials_Au_Porous_Egg.txt",
        "P03_MDPI_Polymers_2025_1476.txt",
        "P04_MDPI_Materials_2026_1823.txt",
        "P06_MDPI_Polymers_2021_TPU_Lattice.txt",
        "P08_PAM_2025_Stochastic_Impact.txt",
        "P09_IJMS_TPMS_Cyclic.txt",
        "P10_SciRep_2026_TPU_Rebound.txt",
        "P12_PMC8622326_Sandwich_Impact.txt",
        "P13_PMC11057531_ABS_TPU_Honeycomb.txt",
        "P15_PMC5059593_Egg_Dynamic_Strength.txt",
        "P16_MDPI_Polymers_2023_Octet_EA.txt",
        "P19_SciRep_2026_Auxetic_Impact.txt",
    ]
    report = {}
    for fname in cand_files:
        p = PAPERS_DIR / fname
        if p.exists():
            info = inspect_local_text(p)
            report[fname] = info
            print(f"\n=== {fname} ({info['chars']} chars, {info['lines']} lines) ===")
            for ln in info["key_numeric_lines"][:12]:
                print(" ", ln[:180])

    (PAPERS_DIR / "benchmark_candidate_scan.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )

    # Fetch verified OpenAlex metadata for ALL core DOIs in 1 batch call
    verified_dois = [
        "10.1016/S0022-5096(01)00010-2",
        "10.1021/acsmaterialsau.1c00017",
        "10.3390/polym17111476",
        "10.3390/ma19091823",
        "10.3390/app14072788",
        "10.3390/polym13172986",
        "10.1016/j.tws.2025.113490",
        "10.1007/s40964-025-01094-5",
        "10.1016/j.ijmecsci.2025.110245",
        "10.1038/s41598-026-36271-1",
        "10.1177/20414196241284296",
        "10.3390/polym13224032",
        "10.1089/3dp.2022.0196",
        "10.1016/j.tws.2024.112192",
        "10.1007/s10867-016-9420-9",
        "10.3390/polym15030713",
        "10.1016/j.compstruct.2021.114606",
        "10.1038/s41598-026-36003-5",
    ]
    s = requests.Session()
    s.headers.update({"User-Agent": "ICAMC2027-AcademicResearch/1.0"})
    flt = "|".join(f"https://doi.org/{d}" for d in verified_dois)
    r = s.get(
        "https://api.openalex.org/works",
        params={"filter": f"doi:{flt}", "per-page": 50},
        timeout=20,
    )
    print(f"\nOpenAlex batch status: {r.status_code}")
    if r.status_code == 200:
        oa_results = r.json().get("results", [])
        print(f"OpenAlex works returned: {len(oa_results)}")
        (PAPERS_DIR / "core_openalex_metadata.json").write_text(
            json.dumps(oa_results, indent=2), encoding="utf-8"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
