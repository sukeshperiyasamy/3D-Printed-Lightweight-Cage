"""Legally fetch open-access full texts (EuropePMC/PMC XML, MDPI/Nature/web HTML, OpenAlex/Crossref) for ICAMC 2027 research."""

from __future__ import annotations

import json
from pathlib import Path
import re
import time
import xml.etree.ElementTree as ET
from bs4 import BeautifulSoup
import requests

PROJECT_ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = PROJECT_ROOT / "research" / "papers"
PRIOR_ART_DIR = PROJECT_ROOT / "research" / "prior_art"
PAPERS_DIR.mkdir(parents=True, exist_ok=True)
PRIOR_ART_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {
    "User-Agent": "ICAMC2027-AcademicResearch/1.0 (https://github.com/sukeshperiyasamy/3D-Printed-Lightweight-Cage; mailto:research@example.org)",
    "Accept": "text/html,application/xhtml+xml,application/xml;q=0.9,*/*;q=0.8",
}

PRIOR_ART_URLS = {
    "PA-01_MOAMMM_3druck": "https://3druck.com/en/press-releases-2/crashing-instead-of-hiding-easter-egg-rescue-at-cirp-gmbh-54107490/",
    "PA-02_MakerGear_PastFoundation": "https://www.pastfoundation.org/post/the-classic-eggdrop-experiment-with-an-applied-stem-twist",
    "PA-03_McMaster_DomesDay": "https://shauryabhushan.me/experience/domesday",
    "PA-04_CADimensions_Thundercone": "https://resources.cadimensions.com/cadimensions-resources/the-cadimensions-egg-drop-challenge",
}

CORE_PAPERS = [
    {"id": "P01", "doi": "10.1016/S0022-5096(01)00010-2", "pmcid": None, "url": "https://doi.org/10.1016/S0022-5096(01)00010-2", "short": "Deshpande_Fleck_Ashby_2001_Octet"},
    {"id": "P02", "doi": "10.1021/acsmaterialsau.1c00017", "pmcid": None, "url": "https://doi.org/10.1021/acsmaterialsau.1c00017", "short": "ACS_Materials_Au_Porous_Egg"},
    {"id": "P03", "doi": "10.3390/polym17111476", "pmcid": None, "url": "https://www.mdpi.com/2073-4360/17/11/1476", "short": "MDPI_Polymers_2025_1476"},
    {"id": "P04", "doi": "10.3390/ma19091823", "pmcid": None, "url": "https://www.mdpi.com/1996-1944/19/9/1823", "short": "MDPI_Materials_2026_1823"},
    {"id": "P05", "doi": "10.3390/app14072788", "pmcid": None, "url": "https://doi.org/10.3390/app14072788", "short": "MDPI_AppSci_2024_Helmet_Graded"},
    {"id": "P06", "doi": "10.3390/polym13172986", "pmcid": None, "url": "https://doi.org/10.3390/polym13172986", "short": "MDPI_Polymers_2021_TPU_Lattice"},
    {"id": "P07", "doi": "10.1016/j.tws.2025.113490", "pmcid": None, "url": "https://doi.org/10.1016/j.tws.2025.113490", "short": "TWS_2025_Impact_Lattice_Review"},
    {"id": "P08", "doi": "10.1007/s40964-025-01094-5", "pmcid": None, "url": "https://doi.org/10.1007/s40964-025-01094-5", "short": "PAM_2025_Stochastic_Impact"},
    {"id": "P09", "doi": "10.1016/j.ijmecsci.2025.110245", "pmcid": None, "url": "https://doi.org/10.1016/j.ijmecsci.2025.110245", "short": "IJMS_2025_TPMS_Cyclic"},
    {"id": "P10", "doi": "10.1038/s41598-026-36271-1", "pmcid": None, "url": "https://doi.org/10.1038/s41598-026-36271-1", "short": "SciRep_2026_TPU_Rebound"},
    {"id": "P11", "doi": "10.1177/20414196241284296", "pmcid": None, "url": "https://doi.org/10.1177/20414196241284296", "short": "IJIE_2024_3D_Auxetic_Elastomeric"},
    {"id": "P12", "doi": None, "pmcid": "PMC8622326", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8622326/", "short": "PMC8622326_Sandwich_Impact"},
    {"id": "P13", "doi": None, "pmcid": "PMC11057531", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC11057531/", "short": "PMC11057531_ABS_TPU_Honeycomb"},
    {"id": "P14", "doi": "10.1016/j.tws.2024.112192", "pmcid": None, "url": "https://www.sciencedirect.com/science/article/pii/S0263823124006347", "short": "TWS_2024_Eggshell_Dynamic"},
    {"id": "P15", "doi": None, "pmcid": "PMC5059593", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC5059593/", "short": "PMC5059593_Egg_Dynamic_Strength"},
    # Additional explicit prior-art papers requested (6-9 from prior-art list)
    {"id": "P16", "doi": "10.3390/polym15030713", "pmcid": None, "url": "https://www.mdpi.com/2073-4360/15/3/713", "short": "MDPI_Polymers_2023_Octet_EA"},
    {"id": "P17", "doi": None, "pmcid": "PMC13164603", "url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC13164603/", "short": "PMC13164603_Truss_vs_TPMS"},
    {"id": "P18", "doi": "10.1016/j.compstruct.2021.114606", "pmcid": None, "url": "https://www.sciencedirect.com/science/article/pii/S0263822321010680", "short": "CompStruct_Gradient_Lattice"},
    {"id": "P19", "doi": "10.1038/s41598-026-36003-5", "pmcid": None, "url": "https://www.nature.com/articles/s41598-026-36003-5", "short": "SciRep_2026_Auxetic_Impact"},
]


def clean_html_text(html: str) -> str:
    soup = BeautifulSoup(html, "lxml")
    for tag in soup(["script", "style", "noscript", "svg"]):
        tag.decompose()
    text = soup.get_text("\n")
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    return "\n".join(lines)


def normalize_pmcid(val: str | None) -> str | None:
    if not val:
        return None
    m = re.search(r"(\d{5,9})", str(val))
    return f"PMC{m.group(1)}" if m else None


def fetch_europepmc_xml(pmcid: str) -> str | None:
    norm = normalize_pmcid(pmcid)
    if not norm:
        return None
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{norm}/fullTextXML"
    try:
        r = requests.get(url, headers=HEADERS, timeout=12)
        if r.status_code == 200 and "<article" in r.text[:1500]:
            return r.text
    except Exception:
        pass
    return None


def fetch_openalex_and_crossref(doi: str) -> dict:
    info = {}
    try:
        r = requests.get(f"https://api.crossref.org/works/{doi}", headers=HEADERS, timeout=10)
        if r.status_code == 200:
            msg = r.json().get("message", {})
            info["title"] = (msg.get("title") or [""])[0]
            info["authors"] = [f"{a.get('family','')}, {a.get('given','')}" for a in msg.get("author", [])]
            info["year"] = (msg.get("issued", {}).get("date-parts", [[None]])[0] or [None])[0]
            info["journal"] = (msg.get("container-title") or [""])[0]
            info["abstract"] = re.sub(r"<[^>]+>", "", msg.get("abstract", "")).strip()
            info["links"] = [lk.get("URL") for lk in msg.get("link", [])]
    except Exception as exc:
        info["crossref_err"] = str(exc)

    try:
        r2 = requests.get(f"https://api.openalex.org/works/https://doi.org/{doi}", headers=HEADERS, timeout=10)
        if r2.status_code == 200:
            oa = r2.json()
            info["oa_is_oa"] = oa.get("open_access", {}).get("is_oa")
            info["oa_url"] = oa.get("open_access", {}).get("oa_url")
            locs = oa.get("locations", [])
            info["pdf_urls"] = [lc.get("pdf_url") for lc in locs if lc.get("pdf_url")]
            info["landing_urls"] = [lc.get("landing_page_url") for lc in locs if lc.get("landing_page_url")]
            pmcid = (oa.get("ids") or {}).get("pmcid")
            if pmcid:
                info["pmcid"] = normalize_pmcid(pmcid)
    except Exception as exc:
        info["openalex_err"] = str(exc)
    return info


def main() -> int:
    print("=== 1. FETCHING PRIOR ART WEB PAGES ===")
    pa_summary = {}
    for k, url in PRIOR_ART_URLS.items():
        try:
            r = requests.get(url, headers=HEADERS, timeout=25)
            txt = clean_html_text(r.text)
            (PRIOR_ART_DIR / f"{k}.txt").write_text(txt, encoding="utf-8")
            pa_summary[k] = {"url": url, "status": r.status_code, "chars": len(txt)}
            print(f"  {k:32s} | HTTP {r.status_code} | {len(txt):6d} chars")
        except Exception as exc:
            pa_summary[k] = {"url": url, "error": str(exc)}
            print(f"  {k:32s} | ERROR: {exc}")

    (PRIOR_ART_DIR / "fetch_status.json").write_text(json.dumps(pa_summary, indent=2), encoding="utf-8")

    print("\n=== 2. FETCHING CORE PAPERS (PMC XML / PUBLISHER OA / OPENALEX / CROSSREF) ===")
    paper_meta = []
    for p in CORE_PAPERS:
        pid = p["id"]
        rec = dict(p)
        doi = p["doi"]
        pmcid = p["pmcid"]

        if doi:
            meta = fetch_openalex_and_crossref(doi)
            rec.update(meta)
            if not pmcid and meta.get("pmcid"):
                pmcid = meta["pmcid"]
                rec["pmcid"] = pmcid

        # Also query EuropePMC search API for PMCID if still missing (e.g. DOI -> PMCID lookup)
        if not pmcid and doi:
            try:
                er = requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:"{doi}"&format=json', headers=HEADERS, timeout=10)
                if er.status_code == 200:
                    hits = er.json().get("resultList", {}).get("result", [])
                    if hits and hits[0].get("pmcid"):
                        pmcid = normalize_pmcid(hits[0]["pmcid"])
                        rec["pmcid"] = pmcid
            except Exception:
                pass

        full_text_saved = None
        # Priority 1: EuropePMC Full Text XML if PMCID available
        if pmcid:
            xml_txt = fetch_europepmc_xml(pmcid)
            if xml_txt:
                xml_path = PAPERS_DIR / f"{pid}_{p['short']}.xml"
                xml_path.write_text(xml_txt, encoding="utf-8")
                root = ET.fromstring(xml_txt)
                # Preserve section & table/fig structure cleanly
                plain_chunks = []
                for elem in root.iter():
                    if elem.tag.endswith(("title", "label", "caption", "p", "td", "th", "abstract")):
                        txt_el = " ".join(" ".join(elem.itertext()).split())
                        if txt_el:
                            plain_chunks.append(f"[{elem.tag}] {txt_el}")
                plain = "\n".join(plain_chunks)
                (PAPERS_DIR / f"{pid}_{p['short']}.txt").write_text(plain, encoding="utf-8")
                full_text_saved = f"EuropePMC XML ({len(plain)} chars)"

        # Priority 2: Direct OA URL / publisher landing HTML / OA PDF
        if not full_text_saved:
            cand_urls = []
            if p.get("url"):
                cand_urls.append(p["url"])
            if rec.get("oa_url"):
                cand_urls.append(rec["oa_url"])
            for lk in rec.get("landing_urls", []) + rec.get("pdf_urls", []):
                if lk and lk not in cand_urls:
                    cand_urls.append(lk)
            # Limit retries to fast 10s
            for cu in cand_urls[:4]:
                try:
                    r = requests.get(cu, headers=HEADERS, timeout=10)
                    if r.status_code == 200:
                        ctype = r.headers.get("Content-Type", "").lower()
                        if "pdf" in ctype or cu.lower().endswith(".pdf"):
                            pdf_path = PAPERS_DIR / f"{pid}_{p['short']}.pdf"
                            pdf_path.write_bytes(r.content)
                            from pypdf import PdfReader
                            reader = PdfReader(str(pdf_path))
                            pages = [f"--- PAGE {idx+1} ---\n" + (pg.extract_text() or "") for idx, pg in enumerate(reader.pages)]
                            txt = "\n".join(pages)
                            (PAPERS_DIR / f"{pid}_{p['short']}.txt").write_text(txt, encoding="utf-8")
                            full_text_saved = f"PDF ({len(reader.pages)} pages, {len(txt)} chars)"
                            break
                        else:
                            txt = clean_html_text(r.text)
                            if len(txt) > 8000 and ("abstract" in txt.lower() or "introduction" in txt.lower()):
                                (PAPERS_DIR / f"{pid}_{p['short']}.txt").write_text(txt, encoding="utf-8")
                                full_text_saved = f"HTML ({len(txt)} chars)"
                                break
                except Exception:
                    continue

        rec["full_text_status"] = full_text_saved or f"Metadata/Abstract only (OA={rec.get('oa_is_oa')})"
        paper_meta.append(rec)
        print(f"  {pid} | DOI={str(rec.get('doi'))[:28]:28s} | PMC={str(pmcid):11s} | {rec['full_text_status']}")
        time.sleep(0.25)

    (PAPERS_DIR / "core_papers_fetch_log.json").write_text(json.dumps(paper_meta, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
