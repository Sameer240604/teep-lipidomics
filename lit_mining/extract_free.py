"""
Stage 2, FREE version: extract structured findings from the 11k-paper corpus
using rules only -- no paid AI.

Signals used (all free):
  * lipid names   : full names + LIPID MAPS shorthand (e.g. "PC 34:1")
  * lipid class   : mapped from the project's 133-class ontology
  * disease/tissue: MeSH terms already fetched from PubMed
  * instrument    : regex over the abstract
  * direction     : up/down keywords in the sentence containing the lipid

Reads  corpus.db  ->  writes  knowledge.db (findings + paper_context tables).
This is the zero-cost baseline; the same schema is later filled more
accurately by the Claude extractor if a budget is approved.
"""
import sqlite3
import re
import os

HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS = os.path.join(HERE, "corpus.db")
OUT = os.path.join(HERE, "knowledge.db")

# --- lipid vocabulary -------------------------------------------------------
# Full spelled-out names (unambiguous) -> (shorthand, superclass)
FULL_NAMES = {
    "phosphatidylcholine": ("PC", "Glycerophospholipids"),
    "phosphatidylethanolamine": ("PE", "Glycerophospholipids"),
    "phosphatidylserine": ("PS", "Glycerophospholipids"),
    "phosphatidylinositol": ("PI", "Glycerophospholipids"),
    "phosphatidylglycerol": ("PG", "Glycerophospholipids"),
    "phosphatidic acid": ("PA", "Glycerophospholipids"),
    "lysophosphatidylcholine": ("LPC", "Lysophospholipids"),
    "lysophosphatidylethanolamine": ("LPE", "Lysophospholipids"),
    "lysophosphatidic acid": ("LPA", "Lysophospholipids"),
    "sphingomyelin": ("SM", "Sphingomyelins"),
    "ceramide": ("Cer", "Ceramides"),
    "hexosylceramide": ("HexCer", "Ceramides"),
    "glucosylceramide": ("HexCer", "Ceramides"),
    "lactosylceramide": ("Hex2Cer", "Ceramides"),
    "sphingosine": ("Sph", "Sphingoid bases"),
    "sphingosine-1-phosphate": ("S1P", "Sphingoid bases"),
    "sulfatide": ("SHexCer", "Glyco/Sulfo/Gangliosides"),
    "ganglioside": ("Ganglioside", "Glyco/Sulfo/Gangliosides"),
    "triacylglycerol": ("TG", "Glycerolipids"),
    "triglyceride": ("TG", "Glycerolipids"),
    "diacylglycerol": ("DG", "Glycerolipids"),
    "monoacylglycerol": ("MG", "Glycerolipids"),
    "cardiolipin": ("CL", "Cardiolipins"),
    "fatty acid": ("FA", "Fatty acids"),
    "acylcarnitine": ("CAR", "Fatty acids"),
    "cholesteryl ester": ("CE", "Sterols"),
    "cholesterol ester": ("CE", "Sterols"),
    "cholesterol": ("ST", "Sterols"),
    "bile acid": ("BileAcid", "Sterols"),
}
# Abbreviations that count as a lipid ONLY when followed by chain notation
# (e.g. "PC 34:1", "TG(52:2)", "Cer d18:1/16:0") -- avoids matching bare "PC".
ABBR_CLASS = {
    "PC": "Glycerophospholipids", "PE": "Glycerophospholipids",
    "PS": "Glycerophospholipids", "PI": "Glycerophospholipids",
    "PG": "Glycerophospholipids", "PA": "Glycerophospholipids",
    "LPC": "Lysophospholipids", "LPE": "Lysophospholipids",
    "LPA": "Lysophospholipids", "LPI": "Lysophospholipids",
    "SM": "Sphingomyelins", "Cer": "Ceramides", "HexCer": "Ceramides",
    "Hex2Cer": "Ceramides", "GlcCer": "Ceramides", "LacCer": "Ceramides",
    "TG": "Glycerolipids", "TAG": "Glycerolipids", "DG": "Glycerolipids",
    "DAG": "Glycerolipids", "MG": "Glycerolipids", "CE": "Sterols",
    "CL": "Cardiolipins", "FA": "Fatty acids", "CAR": "Fatty acids",
    "S1P": "Sphingoid bases", "SHexCer": "Glyco/Sulfo/Gangliosides",
}
ABBR_SHORTHAND = re.compile(
    r"\b(" + "|".join(sorted(ABBR_CLASS, key=len, reverse=True)) +
    r")[\s(]*(?:[dtOP]-?)?\d{1,2}:\d{1,2}")

INSTRUMENTS = [
    ("LC-MS/MS", r"LC[-\s]?MS/MS|liquid chromatography[-\s]tandem mass"),
    ("UPLC-MS", r"UP?LC[-\s]?MS|ultra[-\s]?(high[-\s]?)?performance liquid"),
    ("Orbitrap", r"orbitrap|Q[-\s]?Exactive"),
    ("Q-TOF", r"Q[-\s]?TOF|quadrupole time[-\s]of[-\s]flight"),
    ("MALDI-MSI", r"MALDI|matrix[-\s]assisted laser"),
    ("GC-MS", r"\bGC[-\s]?MS\b|gas chromatography[-\s]mass"),
    ("triple quadrupole", r"triple quadrupole|QqQ"),
]
SAMPLES = ["plasma", "serum", "brain", "liver", "neuron", "kidney", "heart",
           "muscle", "adipose", "intestine", "stomach", "lung", "cerebrospinal",
           "urine", "feces", "cell line", "fibroblast", "hepatocyte"]
# Direction cues as word stems so inflections are caught
# (increase / increased / increasing all match "increas").
_UP = (r"increas|elevat|upregulat|up-regulat|higher|accumulat|enrich|induc|"
       r"raised|\brise\b|greater|augment|enhanc|overproduc|\bexcess|"
       r"more abundant|abundant in|up-regulation|hyperaccumulat")
_DOWN = (r"decreas|reduc|downregulat|down-regulat|\blower|deplet|diminish|"
         r"loss of|declin|suppress|attenuat|deficien|less abundant|fewer|"
         r"\bdrop|down-regulation|diminution|lowered")
UP_RE = re.compile(_UP, re.I)
DOWN_RE = re.compile(_DOWN, re.I)
DISEASE_HINT = re.compile(
    r"disease|cancer|carcinoma|neoplasm|tumou?r|syndrome|disorder|diabetes|"
    r"obesity|steatohepatitis|steatosis|alzheimer|parkinson|injury|"
    r"inflammation|itis\b|sclerosis|fibrosis|ischemia|failure|deficiency",
    re.I)

SCHEMA = """
CREATE TABLE findings (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    pmid TEXT, lipid_name TEXT, lipid_class TEXT, direction TEXT,
    evidence_snippet TEXT, doi TEXT, year TEXT, source TEXT);
CREATE TABLE paper_context (
    pmid TEXT PRIMARY KEY, diseases TEXT, sample_types TEXT,
    instruments TEXT, n_lipids INTEGER);
"""


def split_sentences(text):
    return re.split(r"(?<=[.;])\s+", text)


def direction_in(sentence):
    up = bool(UP_RE.search(sentence))
    down = bool(DOWN_RE.search(sentence))
    if up and not down:
        return "increased"
    if down and not up:
        return "decreased"
    if up and down:
        return "mixed"
    return "unspecified"


def find_lipids(sentence):
    """Return list of (lipid_name, class) found in a sentence."""
    hits = {}
    low = sentence.lower()
    for name, (short, cls) in FULL_NAMES.items():
        if name in low:
            hits[short] = cls
    for m in ABBR_SHORTHAND.finditer(sentence):
        token = m.group(0).strip()
        cls = ABBR_CLASS[m.group(1)]
        hits[token] = cls
    return list(hits.items())


def extract_paper(row):
    pmid, title, abstract, journal, year, doi, mesh, ptypes = row
    text = f"{title}. {abstract}"
    findings = {}
    for sent in split_sentences(text):
        lipids = find_lipids(sent)
        if not lipids:
            continue
        d = direction_in(sent)
        for name, cls in lipids:
            # keep the most informative direction seen for this lipid
            prev = findings.get(name)
            if prev is None or (prev[0] == "unspecified" and d != "unspecified"):
                findings[name] = (d, cls, sent.strip()[:240])
    # paper-level context
    diseases = [t.strip() for t in (mesh or "").split(";")
                if DISEASE_HINT.search(t)]
    samples = [s for s in SAMPLES if re.search(r"\b" + re.escape(s) + r"\b",
                                               text, re.I)]
    instruments = [name for name, pat in INSTRUMENTS
                   if re.search(pat, text, re.I)]
    return findings, diseases, samples, instruments


def main():
    src = sqlite3.connect(CORPUS)
    if os.path.exists(OUT):
        os.remove(OUT)
    out = sqlite3.connect(OUT)
    out.executescript(SCHEMA)

    rows = src.execute(
        "SELECT pmid,title,abstract,journal,year,doi,mesh_terms,pub_types "
        "FROM papers WHERE abstract != ''").fetchall()

    n_find = 0
    papers_with_findings = 0
    for row in rows:
        findings, diseases, samples, instruments = extract_paper(row)
        pmid, doi, year = row[0], row[5], row[4]
        if findings:
            papers_with_findings += 1
            for name, (d, cls, snippet) in findings.items():
                out.execute(
                    "INSERT INTO findings (pmid,lipid_name,lipid_class,"
                    "direction,evidence_snippet,doi,year,source) "
                    "VALUES (?,?,?,?,?,?,?,?)",
                    (pmid, name, cls, d, snippet, doi, year, "rule-based"))
                n_find += 1
        out.execute(
            "INSERT INTO paper_context VALUES (?,?,?,?,?)",
            (pmid, "; ".join(sorted(set(diseases))),
             "; ".join(sorted(set(samples))),
             "; ".join(sorted(set(instruments))), len(findings)))
    out.commit()

    print(f"Free extraction complete -> {OUT}")
    print(f"  Papers processed        : {len(rows)}")
    print(f"  Papers with lipid hits  : {papers_with_findings}")
    print(f"  Total findings extracted: {n_find}")
    src.close()
    out.close()


if __name__ == "__main__":
    main()
