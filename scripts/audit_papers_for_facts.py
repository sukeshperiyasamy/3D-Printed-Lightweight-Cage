"""Offline structured evidence extractor scanning all downloaded research full texts for exact verified metrics & citations."""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"


def find_evidence_lines(txt: str, patterns: list[str], max_hits: int = 12) -> list[str]:
    out = []
    rx = re.compile("|".join(patterns), re.IGNORECASE)
    for i, ln in enumerate(txt.splitlines(), 1):
        s = " ".join(ln.split())
        if len(s) < 15 or len(s) > 420:
            continue
        if rx.search(s) and re.search(r"\d", s):
            out.append(f"L{i}: {s}")
            if len(out) >= max_hits:
                break
    return out


def main() -> int:
    # Load OpenAlex metadata for P01..P19
    oa_core = {}
    oa_path = PAPERS_DIR / "core_openalex_metadata.json"
    if oa_path.exists():
        for w in json.loads(oa_path.read_text(encoding="utf-8")):
            doi = (w.get("doi") or "").replace("https://doi.org/", "").lower()
            oa_core[doi] = w

    exp_log = {}
    exp_path = PAPERS_DIR / "expanded_papers_fetch_log.json"
    if exp_path.exists():
        for rec in json.loads(exp_path.read_text(encoding="utf-8")):
            exp_log[rec["id"]] = rec

    evidence = {}
    for p in sorted(PAPERS_DIR.glob("P*.txt")):
        pid = p.name.split("_")[0]
        if pid in ("P17", "P31", "P41", "P42"):
            # Skip known duplicate or irrelevant off-topic hit ("Paper structures")
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        evidence[pid] = {
            "file": p.name,
            "chars": len(txt),
            "meta": exp_log.get(pid, {}),
            "material_process_lines": find_evidence_lines(
                txt,
                [r"\b(PA12|PA-12|PA2200|PLA\+?|PETG|TPU\s*\d*A?|PA-CF|PA6|316L|AlSi10Mg|AlSi7Mg|resin|SLS|MJF|FDM|FFF|SLA|SLM)\b",
                 r"\b(nozzle|layer thickness|layer height|mm/s|Young['’]?s modulus|yield strength|Poisson|density)\b"],
                max_hits=10,
            ),
            "geometry_and_test_lines": find_evidence_lines(
                txt,
                [r"\b(unit cell|cell size|strut diameter|wall thickness|relative density|porosity|specimen|cube|mm/min|strain rate)\b",
                 r"\b(drop height|impactor|striker|g-max|m/s|cyclic|loading-unloading)\b"],
                max_hits=10,
            ),
            "performance_metric_lines": find_evidence_lines(
                txt,
                [r"\b(SEA|specific energy absorption|plateau stress|energy absorption|hysteresis|recovery ratio|modulus|peak stress|MJ/m|kJ/kg|J/g|J/kg)\b"],
                max_hits=12,
            ),
        }

    out = PAPERS_DIR / "extracted_paper_evidence.json"
    out.write_text(json.dumps(evidence, indent=2), encoding="utf-8")
    print(f"Extracted curated evidence across {len(evidence)} distinct full-text papers -> {out}")
    for pid, d in list(evidence.items())[:12]:
        print(f"  {pid:4s} | {d['file'][:42]:42s} | mat={len(d['material_process_lines'])} geom={len(d['geometry_and_test_lines'])} perf={len(d['performance_metric_lines'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
