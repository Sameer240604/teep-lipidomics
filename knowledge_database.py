"""
Knowledge database interface for the lipidomics pipeline.

Provides SQLite-backed lookups that replace hardcoded dictionaries.
The database is read-only during analysis — built once by populate_database.py.

Every function opens a fresh connection and closes it before returning,
so the module is safe to use from any thread (including Streamlit).
"""
import sqlite3
import os
import csv

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lipid_knowledge.db')


def _open(db_path=None):
    path = db_path or DB_PATH
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"Knowledge database not found at {path}. "
            f"Run 'python populate_database.py' to create it."
        )
    conn = sqlite3.connect(path)
    conn.row_factory = sqlite3.Row
    return conn


def connect_database(db_path=None):
    conn = _open(db_path)
    conn.close()


def lookup_ontology(ontology_value):
    """Look up a single ontology value. Returns dict or None."""
    if not ontology_value or ontology_value in ('Unknown', 'Others', ''):
        return None
    conn = _open()
    try:
        row = conn.execute(
            "SELECT * FROM ontology_mapping WHERE ontology = ?",
            (ontology_value,)
        ).fetchone()
        return dict(row) if row else None
    finally:
        conn.close()


def get_superclass(ontology_value):
    """Get the superclass for an ontology value. Returns string or None."""
    result = lookup_ontology(ontology_value)
    return result['superclass'] if result else None


def get_pathway(ontology_value):
    """Get the pathway for an ontology value. Returns string or None."""
    result = lookup_ontology(ontology_value)
    return result['pathway'] if result else None


def get_mechanism(ontology_value):
    """Get the mechanism(s) for an ontology value. Returns string or None."""
    result = lookup_ontology(ontology_value)
    return result['mechanism'] if result else None


def get_biological_role(ontology_value):
    """Get the biological role description. Returns string or None."""
    result = lookup_ontology(ontology_value)
    return result['biological_role'] if result else None


def list_unknown_ontologies(ontology_values):
    """Given a list of ontology values, return those not in the database."""
    conn = _open()
    try:
        rows = conn.execute("SELECT ontology FROM ontology_mapping").fetchall()
        known = {r['ontology'] for r in rows}
    finally:
        conn.close()
    unknown = set()
    for v in ontology_values:
        if v and v not in ('Unknown', 'Others', '') and v not in known:
            unknown.add(v)
    return sorted(unknown)


def get_all_mappings():
    """Return the full ontology-superclass-pathway mapping as dicts (for pipeline compatibility)."""
    conn = _open()
    try:
        rows = conn.execute("SELECT ontology, superclass, pathway, mechanism FROM ontology_mapping").fetchall()
    finally:
        conn.close()

    ontology_to_superclass = {}
    superclass_to_pathway = {}
    pathway_to_mechanisms = {}

    for r in rows:
        ontology_to_superclass[r['ontology']] = r['superclass']
        if r['superclass'] and r['pathway']:
            superclass_to_pathway[r['superclass']] = r['pathway']
        if r['pathway'] and r['mechanism']:
            mechs = [m.strip() for m in r['mechanism'].split(',')]
            pathway_to_mechanisms[r['pathway']] = mechs

    return ontology_to_superclass, superclass_to_pathway, pathway_to_mechanisms


def export_database_summary(output_path=None):
    """Export a summary of the database contents."""
    if output_path is None:
        output_path = os.path.join(os.path.dirname(DB_PATH), 'database_summary.csv')

    conn = _open()
    try:
        cur = conn.execute("""
            SELECT superclass, COUNT(*) as count,
                   GROUP_CONCAT(DISTINCT pathway) as pathways,
                   GROUP_CONCAT(DISTINCT source_database) as sources
            FROM ontology_mapping
            GROUP BY superclass
            ORDER BY count DESC
        """)

        with open(output_path, 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(['Superclass', 'Ontology_Count', 'Pathways', 'Source_Databases'])
            for row in cur:
                w.writerow([row['superclass'], row['count'], row['pathways'], row['sources']])

        total = conn.execute("SELECT COUNT(*) FROM ontology_mapping").fetchone()[0]
        mapped = conn.execute("SELECT COUNT(*) FROM ontology_mapping WHERE pathway IS NOT NULL").fetchone()[0]
    finally:
        conn.close()

    return {'total': total, 'mapped': mapped, 'output': output_path}
