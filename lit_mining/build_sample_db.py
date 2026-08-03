"""
Stages 2, 4 & 5 (demonstrated on real data): screening decisions and
structured findings extracted from the 12 fetched abstracts, written into
a SQLite database.

The findings below were extracted by reading each real abstract (papers.json).
In production this extraction is produced automatically by extract.py, which
sends each abstract to Claude and receives the same structured JSON. Here we
store the result so the database can be demonstrated end-to-end.

Two tables:
  screening_log        -- stage 2: which papers were useful, and why
  literature_findings  -- stages 4-5: one row per lipid finding + citation
"""
import sqlite3
import os

DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "literature_findings.db")

SCHEMA = """
CREATE TABLE screening_log (
    pmid      TEXT PRIMARY KEY,
    title     TEXT,
    journal   TEXT,
    year      TEXT,
    relevant  INTEGER,      -- 1 = useful lipid findings, 0 = screened out
    reason    TEXT
);
CREATE TABLE literature_findings (
    id                   INTEGER PRIMARY KEY AUTOINCREMENT,
    pmid                 TEXT,
    lipid_name           TEXT,
    lipid_class          TEXT,
    direction            TEXT,      -- increased / decreased / unchanged / altered
    pathway              TEXT,
    disease_or_condition TEXT,
    sample_type          TEXT,
    cell_line            TEXT,
    instrument           TEXT,
    evidence_quote       TEXT,
    doi                  TEXT,
    year                 TEXT,
    confidence           REAL,
    FOREIGN KEY (pmid) REFERENCES screening_log(pmid)
);
"""

# Stage 2 -- relevance screening of all 12 fetched papers
SCREENING = [
    ("42437038", "HPLC-HRMS and interpretable ML decipher serum lipidomic signatures in NSCLC", "PeerJ", "2026", 1, "Serum lipidomics with named discriminant lipids in lung cancer"),
    ("42436009", "Community-driven advances in computational mass spectrometry (EuBIC-MS)", "J Proteomics", "2026", 0, "Commentary on computational MS; no specific lipid findings"),
    ("42435726", "Subchronic effects of PFAS mixtures in blue mussels", "Mar Pollut Bull", "2026", 0, "Only 'limited' lipidome changes reported; no specific lipids named"),
    ("42434406", "Methionine restriction improves lipid metabolism in obese mice", "Front Nutr", "2026", 1, "Named up/down glycerophospholipids in liver lipidomics"),
    ("42433703", "Inhibition of acid sphingomyelinase links sphingolipid remodeling to necroptosis", "RSC Chem Biol", "2026", 1, "Ceramide dynamics quantified in a cell-death model"),
    ("42431517", "IgE-sensitized mast cells release extracellular vesicles", "J Allergy Clin Immunol", "2026", 0, "Lipidomics performed but no specific lipids reported in abstract"),
    ("42431471", "ASAP3 deficiency alleviates hepatic senescence", "Free Radic Biol Med", "2026", 1, "Serum lipidomics pathway enrichment (bile acid biosynthesis)"),
    ("42431285", "FS herb pair ameliorates alcohol-induced liver injury", "J Ethnopharmacol", "2026", 1, "Serum lipidomics; TG reduced, pathways restored; Orbitrap platform"),
    ("42429485", "Multi-omics microbiome-metabolome signatures in obesity", "J Appl Microbiol", "2026", 0, "Findings are amino-acid/amine metabolites, not lipids"),
    ("42427763", "Kinetic Lipidomics: quantifying lipid turnover", "bioRxiv", "2026", 0, "Method paper (turnover modelling); no up/down lipid findings"),
    ("42427685", "Age-dependent brain sphingolipid remodeling in neuroinflammation (MALDI-MSI)", "bioRxiv", "2026", 1, "Fold-change quantified sphingomyelins and sulfatides in brain"),
    ("42425491", "B4GALT5 deficiency impairs glycosphingolipid biosynthesis", "J Lipid Res", "2026", 1, "~80% glycosphingolipid reduction in patient plasma"),
]

# Stages 4-5 -- structured findings extracted from the relevant abstracts.
# (pmid, lipid_name, lipid_class, direction, pathway, disease, sample, cell_line,
#  instrument, evidence_quote, doi, year, confidence)
FINDINGS = [
    # --- NSCLC serum (42437038) ---
    ("42437038", "LPC(O-18:1)", "Lysophospholipids", "altered", "Glycerophospholipid metabolism",
     "Non-small cell lung cancer", "serum", None, "HPLC-HRMS",
     "Key discriminant lipids included lysophosphatidylcholine (LPC(O-18:1))",
     "10.7717/peerj", "2026", 0.80),
    ("42437038", "SL 38:5 (sulfatide)", "Glyco/Sulfo/Gangliosides", "altered", "Sphingolipid metabolism",
     "Non-small cell lung cancer", "serum", None, "HPLC-HRMS",
     "Key discriminant lipids included ... sulfatide (SL) (SL 38:5)",
     "10.7717/peerj", "2026", 0.78),
    ("42437038", "Decanoylcarnitine", "Fatty acids (acylcarnitine)", "altered", "Fatty acid metabolism",
     "Non-small cell lung cancer", "serum", None, "HPLC-HRMS",
     "Key discriminant lipids included ... decanoylcarnitine",
     "10.7717/peerj", "2026", 0.72),
    ("42437038", "Glycerophospholipids (class)", "Glycerophospholipids", "decreased", "Glycerophospholipid metabolism",
     "Non-small cell lung cancer", "serum", None, "HPLC-HRMS",
     "NSCLC exhibited broad decreases in glycerophospholipids, sphingolipids, and triacylglycerols",
     "10.7717/peerj", "2026", 0.85),

    # --- Methionine restriction, obese mouse liver (42434406) ---
    ("42434406", "PE", "Glycerophospholipids", "increased", "Glycerophospholipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "increased phosphatidylethanolamine and phosphatidylserine", "10.3389/fnut", "2026", 0.85),
    ("42434406", "PS", "Glycerophospholipids", "increased", "Glycerophospholipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "increased phosphatidylethanolamine and phosphatidylserine", "10.3389/fnut", "2026", 0.85),
    ("42434406", "PA", "Glycerophospholipids", "decreased", "Glycerophospholipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "decreased phosphatidic acid, lysophosphatidylcholine, and diacylglycerol", "10.3389/fnut", "2026", 0.85),
    ("42434406", "LPC", "Lysophospholipids", "decreased", "Glycerophospholipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "decreased phosphatidic acid, lysophosphatidylcholine, and diacylglycerol", "10.3389/fnut", "2026", 0.85),
    ("42434406", "DG", "Glycerolipids", "decreased", "Glycerolipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "decreased phosphatidic acid, lysophosphatidylcholine, and diacylglycerol", "10.3389/fnut", "2026", 0.85),
    ("42434406", "PC", "Glycerophospholipids", "unchanged", "Glycerophospholipid metabolism",
     "Obesity (methionine restriction)", "liver", None, "LC-MS",
     "total phosphatidylcholine remained largely unchanged", "10.3389/fnut", "2026", 0.80),

    # --- ASMase / necroptosis (42433703) ---
    ("42433703", "Ceramide", "Ceramides", "increased", "Sphingolipid metabolism",
     "Necroptosis (programmed cell death)", "cultured cells", None, "LC-MS (lipidomics)",
     "ARC39 treatment prevented ceramide accumulation in necroptosis", "10.1039/rsccb", "2026", 0.82),

    # --- ASAP3 hepatic senescence (42431471) ---
    ("42431471", "Bile acids (pathway)", "Sterols / bile acids", "altered", "Sterol / bile acid metabolism",
     "Hepatic senescence / aging", "serum", None, "LC-MS (lipidomics)",
     "serum lipidomics revealed significant enrichment of ... primary bile acid biosynthesis",
     "10.1016/j.freeradbiomed", "2026", 0.65),

    # --- FS herb pair, alcoholic liver injury (42431285) ---
    ("42431285", "TG", "Glycerolipids", "decreased", "Glycerolipid metabolism",
     "Alcoholic liver injury", "serum", None, "UPLC-QE-Orbitrap-MS",
     "reduced ALT, AST, and lipid accumulation (TC, TG)", "10.1016/j.jep", "2026", 0.72),
    ("42431285", "Glycerophospholipids (class)", "Glycerophospholipids", "altered", "Glycerophospholipid metabolism",
     "Alcoholic liver injury", "serum", None, "UPLC-QE-Orbitrap-MS",
     "restored glycerophospholipid and fatty acid metabolism homeostasis", "10.1016/j.jep", "2026", 0.70),

    # --- Brain sphingolipids, neuroinflammation (42427685) ---
    ("42427685", "SM(d36:1)", "Sphingomyelins", "decreased", "Sphingolipid metabolism",
     "LPS neuroinflammation (aging)", "brain (white matter)", None, "MALDI-MSI",
     "~10-fold reduction in SM(d36:1)", "10.1101/2026.06.26.734865", "2026", 0.90),
    ("42427685", "SM(d42:2)", "Sphingomyelins", "decreased", "Sphingolipid metabolism",
     "LPS neuroinflammation (aging)", "brain (white matter)", None, "MALDI-MSI",
     "~4-fold reduction in SM(d42:2)", "10.1101/2026.06.26.734865", "2026", 0.90),
    ("42427685", "C24:1-sulfatide", "Glyco/Sulfo/Gangliosides", "increased", "Sphingolipid metabolism",
     "LPS neuroinflammation (aging)", "brain (white matter)", None, "MALDI-MSI",
     "2.12-fold increase in C24:1-sulfatide", "10.1101/2026.06.26.734865", "2026", 0.90),
    ("42427685", "C24(OH)-sulfatide", "Glyco/Sulfo/Gangliosides", "increased", "Sphingolipid metabolism",
     "LPS neuroinflammation (aging)", "brain (white matter)", None, "MALDI-MSI",
     "1.45-fold increase in C24(OH)-sulfatide", "10.1101/2026.06.26.734865", "2026", 0.88),
    ("42427685", "Ceramide", "Ceramides", "increased", "Sphingolipid metabolism",
     "LPS neuroinflammation (aging)", "brain (white matter)", None, "MALDI-MSI",
     "generates excess ceramide that promotes Drp1-mediated mitochondrial fission", "10.1101/2026.06.26.734865", "2026", 0.80),

    # --- B4GALT5 deficiency, glycosphingolipid CDG (42425491) ---
    ("42425491", "Glycosphingolipids (lactosylceramide)", "Glyco/Sulfo/Gangliosides", "decreased", "Sphingolipid metabolism",
     "Congenital disorder of glycosylation", "plasma / fibroblasts", "patient fibroblasts", "LC-MS (lipidomics)",
     "patient plasma and fibroblasts exhibited an approximately 80% reduction in glycosphingolipid levels",
     "10.1016/j.jlr", "2026", 0.85),
]


def build():
    if os.path.exists(DB):
        os.remove(DB)
    conn = sqlite3.connect(DB)
    conn.executescript(SCHEMA)
    conn.executemany(
        "INSERT INTO screening_log VALUES (?,?,?,?,?,?)", SCREENING)
    conn.executemany(
        "INSERT INTO literature_findings "
        "(pmid,lipid_name,lipid_class,direction,pathway,disease_or_condition,"
        "sample_type,cell_line,instrument,evidence_quote,doi,year,confidence) "
        "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", FINDINGS)
    conn.commit()

    n_screened = conn.execute("SELECT COUNT(*) FROM screening_log").fetchone()[0]
    n_useful = conn.execute("SELECT COUNT(*) FROM screening_log WHERE relevant=1").fetchone()[0]
    n_find = conn.execute("SELECT COUNT(*) FROM literature_findings").fetchone()[0]
    print(f"Built {DB}")
    print(f"  Papers screened : {n_screened}  (useful: {n_useful}, screened out: {n_screened-n_useful})")
    print(f"  Findings stored : {n_find}")
    conn.close()


if __name__ == "__main__":
    build()
