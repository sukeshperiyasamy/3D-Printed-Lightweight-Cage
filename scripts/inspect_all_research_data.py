"""Print exact bibliographic metadata and verbatim extracted metrics for all 45+ distinct research papers."""

from __future__ import annotations

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"


def main() -> int:
    # Load OpenAlex core metadata
    oa_core = {}
    oa_p = PAPERS_DIR / "core_openalex_metadata.json"
    if oa_p.exists():
        for w in json.loads(oa_p.read_text(encoding="utf-8")):
            doi = (w.get("doi") or "").replace("https://doi.org/", "").lower()
            oa_core[doi] = w

    cr_p = PAPERS_DIR / "core_crossref_metadata.json"
    cr_core = json.loads(cr_p.read_text(encoding="utf-8")) if cr_p.exists() else {}

    exp_log = {}
    exp_p = PAPERS_DIR / "expanded_papers_fetch_log.json"
    if exp_p.exists():
        for r in json.loads(exp_p.read_text(encoding="utf-8")):
            exp_log[r["id"]] = r

    ev = json.loads((PAPERS_DIR / "extracted_paper_evidence.json").read_text(encoding="utf-8"))

    # Core paper mapping matching verified local files + P01/P05/P07/P11/P14/P18 metadata
    core_dois = {
        "P01": "10.1016/s0022-5096(01)00010-2",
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
        "P12": "10.3390/polym13224032",
        "P13": "10.1089/3dp.2022.0196",
        "P14": "10.1016/j.tws.2024.112192",
        "P15": "10.1007/s10867-016-9420-9",
        "P16": "10.3390/polym15030713",
        "P18": "10.1016/j.compstruct.2021.114606",
        "P19": "10.1038/s41598-026-36003-5",
    }

    summary = []
    # 1) Core papers metadata + files
    for pid, doi in sorted(core_dois.items()):
        w = oa_core.get(doi.lower(), {})
        cr = cr_core.get(pid, {})
        bib = w.get("biblio") or {}
        authors = [a.get("author", {}).get("display_name", "") for a in (w.get("authorships") or [])[:6]]
        if not authors and cr.get("authors"):
            authors = cr["authors"]
        journal = ((w.get("primary_location") or {}).get("source") or {}).get("display_name") or cr.get("journal") or ""
        title = w.get("title") or cr.get("title") or ""
        year = w.get("publication_year") or cr.get("year")
        full_file = ev.get(pid, {}).get("file")
        rec = {
            "id": pid,
            "doi": doi,
            "year": year,
            "journal": journal,
            "volume": bib.get("volume") or cr.get("volume"),
            "issue": bib.get("issue") or cr.get("issue"),
            "pages": f"{bib.get('first_page') or ''}-{bib.get('last_page') or ''}".strip("-") or cr.get("page"),
            "authors": authors,
            "title": title,
            "cited_by": w.get("cited_by_count", 0),
            "full_text_file": full_file,
            "access": "FULL_TEXT_LOCAL" if full_file else "METADATA_ABSTRACT_ONLY",
            "evidence": ev.get(pid, {}),
        }
        summary.append(rec)

    # 2) Expanded papers (P20..P24 via EuropePMC XML headers + P25..P55 via OpenAlex log)
    for pid in sorted(ev.keys()):
        if pid in core_dois:
            continue
        meta = exp_log.get(pid, {})
        fpath = PAPERS_DIR / ev[pid]["file"]
        doi = meta.get("doi")
        title = meta.get("title")
        year = meta.get("year")
        journal = meta.get("journal")
        authors = meta.get("authors")
        if not title:
            # Parse XML metadata cleanly if P20..P24
            xml_candidates = list(PAPERS_DIR.glob(f"{pid}_*.xml"))
            if xml_candidates:
                x = xml_candidates[0].read_text(encoding="utf-8", errors="ignore")[:8000]
                m_t = re.search(r"<article-title>(.*?)</article-title>", x, re.S)
                m_j = re.search(r"<journal-title>(.*?)</journal-title>", x, re.S)
                m_d = re.search(r'pub-id-type="doi">([^<]+)<', x)
                m_y = re.search(r"<pub-date[^>]*>.*?<year>(\d{4})</year>", x, re.S)
                title = " ".join(re.sub(r"<[^>]+>", " ", m_t.group(1)).split()) if m_t else fpath.name
                journal = " ".join(re.sub(r"<[^>]+>", " ", m_j.group(1)).split()) if m_j else ""
                doi = m_d.group(1).strip() if m_d else ""
                year = int(m_y.group(1)) if m_y else None
        summary.append({
            "id": pid,
            "doi": doi or "",
            "year": year,
            "journal": journal or "",
            "volume": meta.get("volume"),
            "issue": meta.get("issue"),
            "pages": meta.get("pages"),
            "authors": authors or [],
            "title": title or "",
            "cited_by": meta.get("cited_by", 0),
            "full_text_file": ev[pid]["file"],
            "access": "FULL_TEXT_LOCAL",
            "topic_tag": meta.get("topic_tag") or pid,
            "evidence": ev[pid],
        })

    out = PAPERS_DIR / "verified_master_catalog.json"
    out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    n_ft = sum(1 for r in summary if r["access"] == "FULL_TEXT_LOCAL")
    print(f"Master verified catalog built: {len(summary)} total records | {n_ft} FULL_TEXT_LOCAL")
    for r in summary:
        print(f"  {r['id']:4s} | {r['access'][:9]:9s} | {str(r['year'] or '?'):4s} | {r['doi'][:28]:28s} | {r['title'][:58]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
