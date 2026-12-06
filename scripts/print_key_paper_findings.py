"""Print exact verified metadata, abstracts, and empirical findings for newly acquired P20-P55 papers + PA-01..PA-04."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"


def main() -> int:
    catalog = json.loads((PAPERS_DIR / "verified_master_catalog.json").read_text(encoding="utf-8"))
    lines = []
    for rec in catalog:
        pid = rec["id"]
        if pid in ("P31", "P55"):
            continue
        ev = rec.get("evidence") or {}
        lines.append(f"[{pid}] ({rec.get('year')}) | {rec.get('journal')} | {rec.get('doi')} | {rec.get('title')}")
        for k in ("material_process_lines", "geometry_and_test_lines", "performance_metric_lines"):
            for ln in (ev.get(k) or [])[:3]:
                lines.append(f"   ({k[:4]}) {ln[:220]}")
    out = PAPERS_DIR / "key_findings_digest.txt"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote digest: {len(lines)} lines -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
