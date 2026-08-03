# Lipidomics Literature Knowledge Base

A citation-backed lipid knowledge database mined from recent PubMed literature,
and integrated into the analysis pipeline so that each biomarker is reported
with supporting evidence. Built with open tools and data (no KEGG).

## Pipeline

| Step | Script | Output |
|------|--------|--------|
| 1. Fetch | `fetch_corpus.py` | `corpus.db` — every lipidomics paper, 2021–2026 |
| 2. Extract | `extract_free.py` | `knowledge.db` — structured findings (lipid · direction · disease · instrument · citation) |
| 3. Associate | `build_associations.py` | `lipid_disease_assoc` table (lipid ↔ disease, consensus direction, citations) |
| 4. Integrate | `literature_lookup.py` | used by the pipeline report and the Streamlit app |
| 5. Train | `train_classifier.py` | `relevance_classifier.joblib` — screens new papers |

Run the whole thing:

```bash
pip install -r requirements.txt
python run_pipeline.py            # or: --skip-fetch to reuse corpus.db
```

## Keeping it current

```bash
python update_database.py --days 30
```

Fetches newly published papers, screens them with the trained classifier,
extracts findings, appends them, and rebuilds the associations. Schedule it
(e.g. monthly cron) for hands-off updating.

## How it connects to the analysis pipeline

`literature_lookup.lookup_lipid(lipid)` returns the disease associations and
citations for a lipid. The pipeline calls it for each top biomarker, so both
`REPORT.md` and the Streamlit **Biomarkers** tab show a *Literature Evidence*
section. If `knowledge.db` is absent, the pipeline runs unchanged.

## Data & copyright

Sources: PubMed (NCBI E-utilities) and LIPID MAPS (CC-BY). The database stores
extracted facts, a short evidence snippet, and the citation — never full
article text.

## Optional: higher-accuracy extraction

`extract.py` performs the same extraction with Claude for sharper up/down
direction calls. It needs `anthropic` installed and an `ANTHROPIC_API_KEY`.
The rest of the pipeline is unchanged.

## Files

- `corpus.db` — raw papers (metadata + abstracts)
- `knowledge.db` — findings, paper_context, lipid_disease_assoc
- `relevance_classifier.joblib` — trained screening model
- `papers.json` — small sample from the initial prototype
