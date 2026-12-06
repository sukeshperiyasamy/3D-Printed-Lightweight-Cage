"""Clean P09 PDF text, inventory papers, and fetch Crossref/OpenAlex metadata for core papers."""

from __future__ import annotations

import json
import re
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"

DOIS = {
    "P01": "10.1016/S0022-5096(01)00010-2",
    "P02": "10.1021/acsmaterialsau.1c00017",
    "P03": "10.3390/polym17111476",
    "P04": "10.3390/ma19091823",
    "P05": "10.3390/app14072788",
    "P06": "10.3390/polym13172986",
    "P07": "10.1016/j.tws.2025.113490",
    "P08": "10.1007/s40964-025-01094-5",
    "P09": "10.1016/j.ijmecsci.2025.110245",
    "P10": "10.1038/s41598-026-36271-1",
    "P11": "10.1177/20414196241284296",
    "P12": "10.3390/polym13223862",
    "P13": "10.3390/polym16081063",
    "P14": "10.1016/j.tws.2024.112192",
    "P15": "10.1155/2016/4919046",
    "P16": "10.3390/polym15030713",
    "P17": "10.3390/ma19091823",
    "P18": "10.1016/j.compstruct.2021.114606",
    "P19": "10.1038/s41598-026-36003-5",
}


def sanitize_text(s: str) -> str:
    return "".join(ch for ch in s if ch in ("\n", "\r", "\t") or ord(ch) >= 32)


def main() -> int:
    p09 = PAPERS_DIR / "P09_IJMS_TPMS_Cyclic.txt"
    if p09.exists():
        p09.write_text(sanitize_text(p09.read_text(encoding="utf-8", errors="ignore")), encoding="utf-8")

    papers = sorted(PAPERS_DIR.glob("*.txt"))
    print(f"Total .txt full-text files currently present: {len(papers)}")
    for p in papers:
        print(f"  {p.name:50s} {p.stat().st_size:8d} bytes")

    s = requests.Session()
    s.headers.update({"User-Agent": "ICAMC2027-ResearchBot/1.0 (mailto:research@example.org)"})

    meta = {}
    for pid, doi in DOIS.items():
        r = s.get(f"https://api.crossref.org/works/{doi}", timeout=12)
        if r.status_code == 200:
            m = r.json().get("message", {})
            authors = [
                f"{a.get('family', '')}, {a.get('given', '')}".strip(", ")
                for a in m.get("author", [])[:8]
            ]
            dp = (m.get("published-print") or m.get("published-online") or m.get("created") or {}).get(
                "date-parts", [[None]]
            )[0][0]
            abstract_raw = re.sub(r"<[^>]+>", " ", m.get("abstract", "") or "")
            abstract_clean = " ".join(abstract_raw.split())
            meta[pid] = {
                "doi": doi,
                "title": (m.get("title") or [""])[0],
                "authors": authors,
                "author_count": len(m.get("author", [])),
                "year": dp,
                "journal": (m.get("container-title") or [""])[0],
                "volume": m.get("volume"),
                "issue": m.get("issue"),
                "page": m.get("page") or m.get("article-number"),
                "abstract": abstract_clean,
            }
            jname = (meta[pid]["journal"] or "")[:26]
            print(f"CR {pid}: {dp} | {jname:26s} | {meta[pid]['title'][:52]}")
        else:
            print(f"CR {pid}: HTTP {r.status_code} ({doi})")

    (PAPERS_DIR / "core_crossref_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
