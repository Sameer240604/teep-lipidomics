"""
Step 2: normalise lipid names and build the lipid<->disease association table.

Reads knowledge.db (findings + paper_context), collapses lipid names to a
standard head-group class, pairs each lipid with the diseases of the papers it
appears in, and records how many papers support each pairing and the consensus
direction. Output: lipid_disease_assoc table in knowledge.db.

This is what the pipeline queries in Step 3 to attach evidence to a biomarker.
"""
import sqlite3
import re
import os
from collections import defaultdict

DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "knowledge.db")

# Normalise a few name variants to one standard shorthand (LIPID MAPS style).
SYN = {"TAG": "TG", "DAG": "DG", "MAG": "MG", "GlcCer": "HexCer",
       "LacCer": "Hex2Cer"}

# MeSH terms that match the disease filter but are not actual diseases.
STOP = {"Disease Models, Animal", "Disease Progression", "Cell Line, Tumor",
        "Disease Susceptibility", "Disease Resistance", "Biomarkers, Tumor"}


def head_group(name):
    """'PC 34:1' -> 'PC', 'phosphatidyl...' already shorthand, 'Cer' -> 'Cer'."""
    tok = re.split(r"[\s(]", name.strip())[0]
    return SYN.get(tok, tok)


def consensus(up, down):
    if up == 0 and down == 0:
        return "unspecified"
    if up > 2 * down:
        return "increased"
    if down > 2 * up:
        return "decreased"
    return "mixed"


def main():
    conn = sqlite3.connect(DB)
    conn.executescript("""
        DROP TABLE IF EXISTS lipid_disease_assoc;
        CREATE TABLE lipid_disease_assoc (
            lipid_class  TEXT,
            disease      TEXT,
            n_papers     INTEGER,
            n_increased  INTEGER,
            n_decreased  INTEGER,
            consensus    TEXT,
            example_pmids TEXT
        );
    """)

    rows = conn.execute("""
        SELECT f.pmid, f.lipid_name, f.direction, c.diseases
        FROM findings f JOIN paper_context c ON f.pmid = c.pmid
        WHERE c.diseases != ''
    """).fetchall()

    agg = defaultdict(lambda: {"pmids": set(), "up": 0, "down": 0})
    for pmid, name, direction, diseases in rows:
        hg = head_group(name)
        for dis in (d.strip() for d in diseases.split(";")):
            if not dis or dis in STOP:
                continue
            key = (hg, dis)
            a = agg[key]
            a["pmids"].add(pmid)
            if direction == "increased":
                a["up"] += 1
            elif direction == "decreased":
                a["down"] += 1

    out = []
    for (hg, dis), a in agg.items():
        out.append((hg, dis, len(a["pmids"]), a["up"], a["down"],
                    consensus(a["up"], a["down"]),
                    ",".join(sorted(a["pmids"])[:8])))
    conn.executemany(
        "INSERT INTO lipid_disease_assoc VALUES (?,?,?,?,?,?,?)", out)
    conn.commit()

    n_pairs = len(out)
    n_strong = conn.execute(
        "SELECT COUNT(*) FROM lipid_disease_assoc WHERE n_papers >= 3").fetchone()[0]
    n_lipids = conn.execute(
        "SELECT COUNT(DISTINCT lipid_class) FROM lipid_disease_assoc").fetchone()[0]
    n_dis = conn.execute(
        "SELECT COUNT(DISTINCT disease) FROM lipid_disease_assoc").fetchone()[0]
    print(f"Built lipid_disease_assoc in {DB}")
    print(f"  lipid-disease pairs      : {n_pairs}")
    print(f"  pairs with >= 3 papers   : {n_strong}")
    print(f"  distinct lipid classes   : {n_lipids}")
    print(f"  distinct diseases        : {n_dis}")
    conn.close()


if __name__ == "__main__":
    main()
