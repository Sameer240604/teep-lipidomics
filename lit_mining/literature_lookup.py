"""
Step 3: literature lookup — the bridge between the analysis pipeline and the
knowledge database.

Given a biomarker lipid (e.g. "PG 38:2" or a class like "Cer"), it returns the
diseases that lipid is associated with in the literature, how many papers
support each, the consensus direction, and citations.

The pipeline calls `format_evidence(lipid)` for each top biomarker and appends
the returned line to its report. Read-only; safe to call from anywhere
(including Streamlit).
"""
import sqlite3
import re
import os

DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "knowledge.db")
SYN = {"TAG": "TG", "DAG": "DG", "MAG": "MG", "GlcCer": "HexCer",
       "LacCer": "Hex2Cer"}
ARROW = {"increased": "↑", "decreased": "↓",
         "mixed": "↕", "unspecified": "·"}


def head_group(name):
    """'PG 38:2' -> 'PG', 'Cer' -> 'Cer', 'TAG 52:2' -> 'TG'."""
    tok = re.split(r"[\s(]", str(name).strip())[0]
    return SYN.get(tok, tok)


def lookup_lipid(lipid, min_papers=3, top_n=5, db=DB):
    """Return the literature evidence for one lipid as a dict."""
    hg = head_group(lipid)
    conn = sqlite3.connect(db)
    try:
        total = conn.execute(
            "SELECT COUNT(DISTINCT pmid) FROM findings "
            "WHERE lipid_name = ? OR lipid_name LIKE ? OR lipid_name LIKE ?",
            (hg, hg + " %", hg + "(%")).fetchone()[0]
        rows = conn.execute(
            "SELECT disease, n_papers, consensus, example_pmids "
            "FROM lipid_disease_assoc "
            "WHERE lipid_class = ? AND n_papers >= ? "
            "ORDER BY n_papers DESC LIMIT ?",
            (hg, min_papers, top_n)).fetchall()
    finally:
        conn.close()
    return {
        "query": lipid, "head_group": hg, "total_papers": total,
        "associations": [
            {"disease": d, "n_papers": n, "consensus": c, "pmids": p}
            for d, n, c, p in rows],
    }


def format_evidence(lipid, **kw):
    """One-line, human-readable evidence string for a pipeline report."""
    r = lookup_lipid(lipid, **kw)
    if not r["associations"]:
        return (f"{lipid}: no strong literature association "
                f"({r['total_papers']} papers mention {r['head_group']}).")
    tops = "; ".join(
        f"{a['disease']} {ARROW.get(a['consensus'], '')} ({a['n_papers']})"
        for a in r["associations"])
    return (f"{lipid}  —  literature: {r['total_papers']} papers on "
            f"{r['head_group']}; top associations → {tops}")


if __name__ == "__main__":
    # Demo on a set of biomarker lipids (incl. the project's top biomarker).
    biomarkers = ["PG 38:2", "FA", "Cer", "PC 34:1", "SM", "TG",
                  "LPC 18:1", "PE"]
    print("LITERATURE EVIDENCE FOR BIOMARKERS\n" + "=" * 70)
    for b in biomarkers:
        print("\n" + format_evidence(b))
        r = lookup_lipid(b)
        for a in r["associations"][:3]:
            print(f"      - {a['disease']}: {a['consensus']}, "
                  f"{a['n_papers']} papers  [PMIDs: {a['pmids'][:40]}...]")
