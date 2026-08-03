"""
Keeping the database current (automated).

Fetches newly published lipidomics papers, screens them with the trained
relevance classifier, extracts findings from the ones it keeps, appends them to
the knowledge database, and rebuilds the lipid<->disease associations.

Run manually, or on a schedule (e.g. monthly cron) for hands-off updating:

    python update_database.py --days 30

Reuses the same fetch and extraction code as the initial build, so new papers
are processed identically to the original corpus.
"""
import os
import sys
import json
import time
import argparse
import sqlite3

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fetch_corpus as fc
import extract_free as ef
import build_associations as ba

CORPUS = os.path.join(HERE, "corpus.db")
KNOW = os.path.join(HERE, "knowledge.db")
MODEL = os.path.join(HERE, "relevance_classifier.joblib")


def search_recent(days):
    """PMIDs added to PubMed in the last `days` days for the lipidomics query."""
    data = json.loads(fc._get("esearch.fcgi", {
        "db": "pubmed", "term": fc.QUERY_BASE, "retmode": "json",
        "reldate": days, "datetype": "edat", "retmax": 500}))
    return data["esearchresult"]["idlist"]


def fetch_details(pmids):
    rows = []
    for i in range(0, len(pmids), fc.BATCH):
        chunk = pmids[i:i + fc.BATCH]
        xml = fc._get("efetch.fcgi", {"db": "pubmed", "id": ",".join(chunk),
                                      "retmode": "xml"})
        rows.extend(fc.parse_articles(xml))
        time.sleep(fc.DELAY)
    return rows


def main(days=30, threshold=0.5):
    if not os.path.exists(MODEL):
        print("No trained classifier found; run train_classifier.py first.")
        return
    import joblib
    clf = joblib.load(MODEL)

    corpus = sqlite3.connect(CORPUS)
    corpus.executescript(fc.SCHEMA)
    have = {r[0] for r in corpus.execute("SELECT pmid FROM papers").fetchall()}

    print(f"Checking PubMed for papers from the last {days} days ...")
    recent = search_recent(days)
    new = [p for p in recent if p not in have]
    print(f"  {len(recent)} recent candidates, {len(new)} new.")
    if not new:
        print("Database already current. Nothing to add.")
        corpus.close()
        return

    rows = fetch_details(new)
    corpus.executemany(
        "INSERT OR REPLACE INTO papers VALUES (?,?,?,?,?,?,?,?,?)", rows)
    corpus.commit()

    know = sqlite3.connect(KNOW)
    kept, added_findings = 0, 0
    for row in rows:
        pmid, title, abstract = row[0], row[1], row[2]
        if not abstract:
            continue
        # STEP: screen with the trained classifier
        score = float(clf.predict_proba([f"{title}. {abstract}"])[0, 1])
        if score < threshold:
            continue
        kept += 1
        # STEP: extract findings (same rules as the initial build)
        findings, diseases, samples, instruments = ef.extract_paper(row[:8])
        know.execute("DELETE FROM findings WHERE pmid=?", (pmid,))
        for name, (d, cls, snippet) in findings.items():
            know.execute(
                "INSERT INTO findings (pmid,lipid_name,lipid_class,direction,"
                "evidence_snippet,doi,year,source) VALUES (?,?,?,?,?,?,?,?)",
                (pmid, name, cls, d, snippet, row[5], row[4], "rule-based"))
            added_findings += 1
        know.execute(
            "INSERT OR REPLACE INTO paper_context VALUES (?,?,?,?,?)",
            (pmid, "; ".join(sorted(set(diseases))),
             "; ".join(sorted(set(samples))),
             "; ".join(sorted(set(instruments))), len(findings)))
    know.commit()
    know.close()
    corpus.close()

    print(f"  classifier kept {kept}/{len(new)} new papers as relevant")
    print(f"  added {added_findings} findings")
    print("Rebuilding lipid-disease associations ...")
    ba.main()
    print("Update complete.")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--days", type=int, default=30,
                    help="look back this many days for new papers")
    ap.add_argument("--threshold", type=float, default=0.5,
                    help="classifier score cutoff to keep a paper")
    args = ap.parse_args()
    main(days=args.days, threshold=args.threshold)
