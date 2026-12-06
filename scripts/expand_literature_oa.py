"""Fast OpenAlex OA + EuropePMC/PMC/Institutional PDF harvester to reach >= 32 verified engineering full-text papers."""

from __future__ import annotations

import json
import re
from pathlib import Path
import time
import xml.etree.ElementTree as ET
from bs4 import BeautifulSoup
from pypdf import PdfReader
import requests

ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = ROOT / "research" / "papers"
PAPERS_DIR.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0 (compatible; ICAMC2027-AcademicResearch/1.0; mailto:research@example.org)"}

TOPICS = [
    ("hollow_strut", "hollow strut lattice energy absorption compression additive manufacturing", 4),
    ("geodesic_dome", "geodesic lattice dome shell buckling compression 3D printed", 3),
    ("bccz_truss", "BCCZ FCCZ lattice compression energy absorption additive manufacturing", 4),
    ("pa12_sls_mjf", "PA12 SLS Multi Jet Fusion lattice energy absorption compression", 5),
    ("tpu_impact", "TPU lattice impact cushioning energy absorption 3D printed", 4),
    ("hybrid_hier", "hybrid truss shell hierarchical lattice energy absorption compression", 4),
    ("graded_tpms", "functionally graded gyroid TPMS lattice energy absorption compression", 4),
    ("eggshell_mech", "eggshell dynamic compression fracture quasi-static finite element", 3),
]

BAD_WORDS = (
    "bone", "osteoblast", "osteogenic", "bioprint", "scaffold", "tissue", "tumor",
    "cell proliferation", "chondrocyte", "dental", "implant", "vascular", "in vitro",
    "in vivo", "clinical", "cancer", "protein", "RNA", "DNA", "hatching", "embryo",
    "fertilization", "broiler", "hen housing", "poultry nutrition",
)


def sanitize_text(s: str) -> str:
    return "".join(ch for ch in s if ch in ("\n", "\r", "\t") or ord(ch) >= 32)


def reconstruct_abstract(inv_idx: dict | None) -> str:
    if not inv_idx:
        return ""
    pos_map = {}
    for word, positions in inv_idx.items():
        for pos in positions:
            pos_map[pos] = word
    return " ".join(pos_map[k] for k in sorted(pos_map))


def try_fetch_fulltext(s: requests.Session, work: dict, pid: str, tag: str) -> tuple[str | None, str | None, str | None]:
    """Return (plain_text, source_type, saved_filename_suffix) or (None, None, None)."""
    ids = work.get("ids") or {}
    pmcid_raw = ids.get("pmcid") or ""
    m_pmc = re.search(r"(\d+)$", pmcid_raw)
    pmcid = f"PMC{m_pmc.group(1)}" if m_pmc else None

    # 1) Try EuropePMC fullTextXML if PMCID exists
    if pmcid:
        try:
            r = s.get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML", timeout=(4, 10))
            if r.status_code == 200 and "<article" in r.text[:1500] and len(r.text) < 4_000_000:
                root = ET.fromstring(r.text)
                chunks = []
                for elem in root.iter():
                    if elem.tag.endswith(("title", "label", "caption", "p", "td", "th", "abstract")):
                        txt = " ".join(" ".join(elem.itertext()).split())
                        if txt:
                            chunks.append(f"[{elem.tag}] {txt}")
                plain = sanitize_text("\n".join(chunks))
                if len(plain) >= 12000:
                    xml_path = PAPERS_DIR / f"{pid}_{tag}_{pmcid}.xml"
                    xml_path.write_text(r.text, encoding="utf-8")
                    return plain, "EuropePMC_XML", f"{pid}_{tag}_{pmcid}.txt"
        except Exception:
            pass

        # 2) Fallback: PMC HTML article page
        try:
            r = s.get(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/", timeout=(4, 10))
            if r.status_code == 200 and len(r.text) > 15000 and "Just a moment" not in r.text:
                soup = BeautifulSoup(r.text, "lxml")
                for bad in soup(["script", "style", "noscript", "svg", "nav", "header", "footer"]):
                    bad.decompose()
                plain = sanitize_text("\n".join(ln.strip() for ln in soup.get_text("\n").splitlines() if ln.strip()))
                if len(plain) >= 12000:
                    return plain, "PMC_HTML", f"{pid}_{tag}_{pmcid}.txt"
        except Exception:
            pass

    # 3) Institutional or MDPI/Nature open HTML / PDF URL (skip known Cloudflare/WAF domains)
    candidate_urls = []
    for loc in work.get("locations", []):
        for key in ("pdf_url", "landing_page_url"):
            u = loc.get(key)
            if not u:
                continue
            low = u.lower()
            if any(blk in low for blk in ("sciencedirect.com", "onlinelibrary.wiley", "tandfonline", "sagepub", "springer.com/article")):
                continue
            candidate_urls.append(u)

    # Deduplicate preserving order; prefer non-publisher repos or mdpi html first
    seen_u = set()
    for u in candidate_urls:
        if u in seen_u:
            continue
        seen_u.add(u)
        try:
            r = s.get(u, timeout=(4, 15), allow_redirects=True)
            if r.status_code != 200:
                continue
            ctype = (r.headers.get("Content-Type") or "").lower()
            if "pdf" in ctype or r.content[:4] == b"%PDF":
                pdf_path = PAPERS_DIR / f"{pid}_{tag}.pdf"
                pdf_path.write_bytes(r.content)
                reader = PdfReader(str(pdf_path))
                pages = []
                for idx, pg in enumerate(reader.pages, 1):
                    pages.append(f"--- PAGE {idx} ---\n" + (pg.extract_text() or ""))
                plain = sanitize_text("\n".join(pages))
                if len(plain) >= 12000:
                    return plain, "OA_PDF", f"{pid}_{tag}.txt"
                pdf_path.unlink(missing_ok=True)
            elif "html" in ctype and "Just a moment" not in r.text[:2000]:
                soup = BeautifulSoup(r.text, "lxml")
                for bad in soup(["script", "style", "noscript", "svg"]):
                    bad.decompose()
                plain = sanitize_text("\n".join(ln.strip() for ln in soup.get_text("\n").splitlines() if ln.strip()))
                if len(plain) >= 15000 and ("Method" in plain or "Result" in plain or "Introduction" in plain):
                    return plain, "OA_HTML", f"{pid}_{tag}.txt"
        except Exception:
            continue

    return None, None, None


def main() -> int:
    existing_dois = set()
    existing_pmcids = set()

    cc_path = PAPERS_DIR / "core_crossref_metadata.json"
    if cc_path.exists():
        for rec in json.loads(cc_path.read_text(encoding="utf-8")).values():
            if rec.get("doi"):
                existing_dois.add(rec["doi"].lower())

    for p in PAPERS_DIR.glob("P*PMC*.txt"):
        m = re.search(r"(PMC\d+)", p.name)
        if m:
            existing_pmcids.add(m.group(1).upper())
    # Exclude duplicate P17=P04 from counting toward target
    existing_pmcids.add("PMC13164603")

    s = requests.Session()
    s.headers.update(HEADERS)

    idx_counter = 25
    records = []

    for tag, query, target_n in TOPICS:
        print(f"OpenAlex [{tag}]: {query}", flush=True)
        try:
            r = s.get(
                "https://api.openalex.org/works",
                params={
                    "search": query,
                    "filter": "is_oa:true,type:article|review",
                    "per-page": 18,
                },
                timeout=(5, 12),
            )
            works = r.json().get("results", []) if r.status_code == 200 else []
        except Exception as exc:
            print(f"  Query err: {exc}", flush=True)
            continue

        kept = 0
        for w in works:
            if kept >= target_n:
                break
            doi = (w.get("doi") or "").replace("https://doi.org/", "").strip()
            title = (w.get("title") or "").strip()
            if not doi or not title:
                continue
            if doi.lower() in existing_dois:
                continue
            low_t = title.lower()
            if any(bw in low_t for bw in BAD_WORDS):
                continue
            ids = w.get("ids") or {}
            pmcid_m = re.search(r"(\d+)$", ids.get("pmcid") or "")
            pmcid = f"PMC{pmcid_m.group(1)}" if pmcid_m else None
            if pmcid and pmcid in existing_pmcids:
                continue

            pid = f"P{idx_counter:02d}"
            plain, src_type, txt_name = try_fetch_fulltext(s, w, pid, tag)
            if not plain or not txt_name:
                continue

            txt_path = PAPERS_DIR / txt_name
            txt_path.write_text(plain, encoding="utf-8")
            idx_counter += 1
            existing_dois.add(doi.lower())
            if pmcid:
                existing_pmcids.add(pmcid)

            biblio = w.get("biblio") or {}
            authors = [a.get("author", {}).get("display_name", "") for a in (w.get("authorships") or [])[:8]]
            journal = ((w.get("primary_location") or {}).get("source") or {}).get("display_name", "")
            rec = {
                "id": pid,
                "topic_tag": tag,
                "doi": doi,
                "pmcid": pmcid,
                "title": title,
                "authors": authors,
                "author_count": len(w.get("authorships") or []),
                "year": w.get("publication_year"),
                "journal": journal,
                "volume": biblio.get("volume"),
                "issue": biblio.get("issue"),
                "pages": f"{biblio.get('first_page') or ''}-{biblio.get('last_page') or ''}".strip("-"),
                "cited_by": w.get("cited_by_count", 0),
                "source_type": src_type,
                "txt_file": txt_name,
                "chars": len(plain),
                "abstract": reconstruct_abstract(w.get("abstract_inverted_index")),
            }
            records.append(rec)
            kept += 1
            print(f"  + {pid} | {src_type:13s} | {str(rec['year']):4s} | cit={str(rec['cited_by']):3s} | {title[:65]}", flush=True)
            time.sleep(0.15)

    (PAPERS_DIR / "expanded_papers_fetch_log.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    all_distinct = [p for p in PAPERS_DIR.glob("P*.txt") if not p.name.startswith("P17_")]
    print(f"\nExpanded new papers: {len(records)} | Total distinct .txt full-texts: {len(all_distinct)}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
