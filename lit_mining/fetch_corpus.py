"""
Stage 1 at scale: fetch EVERY lipidomics paper from the last 5 years and
store it in a local corpus database (corpus.db).

Two phases, both resumable:
  Phase 1  esearch  -> collect ALL matching PMIDs into search_results
  Phase 2  efetch   -> download title/abstract/metadata for PMIDs we
                       don't have yet, in batches, into papers

Resumable: rerun any time; it only fetches what's missing. Safe to Ctrl-C.

Free NCBI E-utilities. Set NCBI_API_KEY in the environment to go from
3 to 10 requests/sec (get a free key at ncbi.nlm.nih.gov/account).
"""
import urllib.request
import urllib.parse
import sqlite3
import time
import os
import sys
import argparse
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "corpus.db")
API_KEY = os.environ.get("NCBI_API_KEY", "")
DELAY = 0.11 if API_KEY else 0.35          # respect rate limits
BATCH = 200                                 # efetch batch size

QUERY_BASE = (
    '(lipidomics[tiab] OR lipidome[tiab] OR lipidomic[tiab] '
    'OR "lipid profiling"[tiab]) AND English[Language]'
)
YEARS = range(2021, 2027)   # 2021-2026 inclusive (last 5 years)

SCHEMA = """
CREATE TABLE IF NOT EXISTS search_results (pmid TEXT PRIMARY KEY);
CREATE TABLE IF NOT EXISTS papers (
    pmid       TEXT PRIMARY KEY,
    title      TEXT,
    abstract   TEXT,
    journal    TEXT,
    year       TEXT,
    doi        TEXT,
    mesh_terms TEXT,
    pub_types  TEXT,
    fetched_at TEXT
);
"""


def _get(endpoint, params):
    if API_KEY:
        params["api_key"] = API_KEY
    url = f"{EUTILS}/{endpoint}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": "TEEP-lit-mining/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception as e:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))


def phase1_collect_pmids(conn):
    """Collect every matching PMID, one year at a time (each < 9999 cap)."""
    import json
    have = conn.execute("SELECT COUNT(*) FROM search_results").fetchone()[0]
    print(f"Phase 1: collecting PMIDs by year. Already have {have}.")
    grand_total = 0
    for year in YEARS:
        term = f'{QUERY_BASE} AND ("{year}"[PDAT] : "{year}"[PDAT])'
        data = json.loads(_get("esearch.fcgi", {
            "db": "pubmed", "term": term, "retmode": "json", "retmax": 0}))
        count = int(data["esearchresult"]["count"])
        grand_total += count
        retstart = 0
        while retstart < count:
            data = json.loads(_get("esearch.fcgi", {
                "db": "pubmed", "term": term, "retmode": "json",
                "retstart": retstart, "retmax": 9000}))
            ids = data["esearchresult"]["idlist"]
            if not ids:
                break
            conn.executemany(
                "INSERT OR IGNORE INTO search_results (pmid) VALUES (?)",
                [(i,) for i in ids])
            conn.commit()
            retstart += len(ids)
            time.sleep(DELAY)
        print(f"  {year}: {count} papers")
    print(f"  total across years: {grand_total}")
    return grand_total


def _text(el, path, default=""):
    node = el.findtext(path)
    return node.strip() if node else default


def parse_articles(xml):
    root = ET.fromstring(xml)
    out = []
    for art in root.findall(".//PubmedArticle"):
        pmid = _text(art, ".//PMID")
        parts = []
        for ab in art.findall(".//Abstract/AbstractText"):
            label = ab.get("Label")
            txt = "".join(ab.itertext()).strip()
            parts.append(f"{label}: {txt}" if label else txt)
        doi = ""
        for idn in art.findall(".//ArticleId"):
            if idn.get("IdType") == "doi":
                doi = (idn.text or "").strip()
        mesh = "; ".join(
            m.text for m in art.findall(".//MeshHeading/DescriptorName") if m.text)
        ptypes = "; ".join(
            p.text for p in art.findall(".//PublicationType") if p.text)
        year = _text(art, ".//JournalIssue/PubDate/Year") or _text(art, ".//ArticleDate/Year")
        out.append((
            pmid, _text(art, ".//ArticleTitle"), " ".join(parts).strip(),
            _text(art, ".//Journal/Title"), year, doi, mesh, ptypes,
            time.strftime("%Y-%m-%d")))
    return out


def phase2_fetch_details(conn, limit=None):
    missing = [r[0] for r in conn.execute(
        "SELECT pmid FROM search_results WHERE pmid NOT IN "
        "(SELECT pmid FROM papers)").fetchall()]
    if limit:
        missing = missing[:limit]
    print(f"Phase 2: {len(missing)} papers to download (batch {BATCH}).")
    done = 0
    for i in range(0, len(missing), BATCH):
        chunk = missing[i:i + BATCH]
        xml = _get("efetch.fcgi", {
            "db": "pubmed", "id": ",".join(chunk), "retmode": "xml"})
        rows = parse_articles(xml)
        conn.executemany(
            "INSERT OR REPLACE INTO papers VALUES (?,?,?,?,?,?,?,?,?)", rows)
        conn.commit()
        done += len(rows)
        print(f"  stored {done}/{len(missing)}")
        time.sleep(DELAY)
    return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=None,
                    help="only fetch details for N papers (for testing)")
    args = ap.parse_args()

    conn = sqlite3.connect(DB)
    conn.executescript(SCHEMA)
    phase1_collect_pmids(conn)
    phase2_fetch_details(conn, limit=args.limit)

    n_pmid = conn.execute("SELECT COUNT(*) FROM search_results").fetchone()[0]
    n_full = conn.execute("SELECT COUNT(*) FROM papers").fetchone()[0]
    n_abs = conn.execute("SELECT COUNT(*) FROM papers WHERE abstract != ''").fetchone()[0]
    print(f"\nCorpus: {DB}")
    print(f"  PMIDs found      : {n_pmid}")
    print(f"  Papers stored    : {n_full}")
    print(f"  With abstracts   : {n_abs}")
    conn.close()


if __name__ == "__main__":
    main()
