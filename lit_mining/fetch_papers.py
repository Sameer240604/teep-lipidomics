"""
Stage 1 of the literature-mining pipeline: search PubMed and fetch
recent lipidomics papers (metadata + abstract).

Uses only the free NCBI E-utilities API (no key required, no paid access).
Output: papers.json  — a list of {pmid, title, abstract, journal, year, doi}.

This is the copyright-safe part: we store bibliographic metadata and the
abstract for local screening only; the shared database keeps just extracted
facts + citations, never the full article text.
"""
import urllib.request
import urllib.parse
import json
import time
import xml.etree.ElementTree as ET

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Broad scope, per supervisor: lipidomics/omics x (plasma/neuron/cell line/
# disease/cellular function), last five years.
QUERY = (
    '(lipidomics[Title/Abstract] OR lipidome[Title/Abstract] '
    'OR "lipid profiling"[Title/Abstract]) '
    'AND (plasma OR serum OR neuron OR "cell line" OR disease '
    'OR ferroptosis OR apoptosis OR "oxidative stress") '
    'AND ("2021"[PDAT] : "2026"[PDAT]) '
    'AND English[Language]'
)


def _get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "TEEP-lit-mining/0.1"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read()


def search(query, retmax=12):
    params = urllib.parse.urlencode({
        "db": "pubmed", "term": query, "retmax": retmax,
        "retmode": "json", "sort": "date",
        "datetype": "pdat", "mindate": "2021", "maxdate": "2026",
    })
    data = json.loads(_get(f"{EUTILS}/esearch.fcgi?{params}"))
    return data["esearchresult"]["idlist"]


def fetch_details(pmids):
    params = urllib.parse.urlencode({
        "db": "pubmed", "id": ",".join(pmids), "retmode": "xml",
    })
    xml = _get(f"{EUTILS}/efetch.fcgi?{params}")
    root = ET.fromstring(xml)
    papers = []
    for art in root.findall(".//PubmedArticle"):
        pmid = art.findtext(".//PMID", default="")
        title = art.findtext(".//ArticleTitle", default="").strip()
        # abstract may be split into labelled sections
        parts = []
        for ab in art.findall(".//Abstract/AbstractText"):
            label = ab.get("Label")
            txt = "".join(ab.itertext()).strip()
            parts.append(f"{label}: {txt}" if label else txt)
        abstract = " ".join(parts).strip()
        journal = art.findtext(".//Journal/Title", default="").strip()
        year = art.findtext(".//JournalIssue/PubDate/Year", default="") \
            or art.findtext(".//ArticleDate/Year", default="")
        doi = ""
        for idn in art.findall(".//ArticleId"):
            if idn.get("IdType") == "doi":
                doi = (idn.text or "").strip()
        papers.append({
            "pmid": pmid, "title": title, "abstract": abstract,
            "journal": journal, "year": year, "doi": doi,
        })
    return papers


def main():
    print("Searching PubMed (last 5 years, broad lipidomics scope)...")
    pmids = search(QUERY, retmax=12)
    print(f"  found {len(pmids)} papers: {', '.join(pmids)}")
    time.sleep(0.4)  # be polite to NCBI
    papers = fetch_details(pmids)
    papers = [p for p in papers if p["abstract"]]  # keep those with abstracts
    with open("papers.json", "w") as f:
        json.dump(papers, f, indent=2)
    print(f"  saved {len(papers)} papers with abstracts -> papers.json")
    for p in papers:
        print(f"\n[{p['pmid']}] ({p['year']}) {p['title'][:90]}")
        print(f"    {p['journal'][:70]}  doi:{p['doi']}")


if __name__ == "__main__":
    main()
