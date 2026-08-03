# TEEP Lipidomics Analysis Pipeline

An automated pipeline for analysing **MS-DIAL lipidomics data** — from raw feature
tables to statistics, machine-learning biomarker discovery, pathway mapping, and
literature-backed biological interpretation. Includes a **Streamlit web app** so
non-programmers can run the full analysis in the browser.

> Developed during the TEEP internship (NTU College of Medicine), 2026.

---

## What it does

1. **Reads MS-DIAL exports** (CSV/Excel), auto-detects sample groups, removes blanks/background.
2. **Statistics** — Mann–Whitney U tests, Benjamini–Hochberg FDR correction, log2 fold changes, volcano plots.
3. **Dimensionality reduction** — PCA (log-transform + z-score) score plots.
4. **Machine learning** — Random Forest (feature importance) and linear SVM (classification), validated with stratified 5-fold cross-validation.
5. **Composite biomarker score** — ranks lipids by `0.40·significance + 0.30·fold-change + 0.20·RF-importance + 0.10·ID-confidence`.
6. **Pathway mapping** — every lipid is mapped to its metabolic pathway via a curated **LIPID MAPS** table (133 classes → 8 pathways), then Fisher's-exact enrichment flags disrupted pathways. *(This replaces KEGG, which is licence-restricted.)*
7. **Disease mapping** — a literature knowledge base built by text-mining **~11,300 PubMed papers** links lipids to diseases with citations.
8. **Reports** — per-dataset markdown/figures, plus the interactive web dashboard.

---

## Project structure

```
TEEP PROJECT/
├── app.py                      # Streamlit web app entry point
├── pages/                      # Web app pages (Upload, Results, Downloads, Help)
├── lipidomics_ml_pipeline.py   # MAIN pipeline (stats, PCA, ML, scoring, enrichment)
├── knowledge_database.py       # Loads pathway mappings from lipid_knowledge.db
├── populate_database.py        # Builds lipid_knowledge.db (LIPID MAPS ontology table)
├── verify_database.py          # Verifies the pathway-mapping database
├── explore_lipidomics.py       # Standalone exploration script
├── lipid_knowledge.db          # Pathway-mapping reference (133 classes, LIPID MAPS)
├── requirements.txt            # Python dependencies
├── .streamlit/config.toml      # Streamlit configuration
│
├── lit_mining/                 # Literature knowledge database (disease mapping)
│   ├── fetch_corpus.py         #   1. download PubMed lipidomics papers -> corpus.db
│   ├── extract_free.py         #   2. rule-based finding extraction  -> knowledge.db
│   ├── build_associations.py   #   3. build lipid<->disease associations
│   ├── train_classifier.py     #   4. TF-IDF + logistic-regression relevance model
│   ├── literature_lookup.py    #   query helper used by the pipeline
│   ├── run_pipeline.py         #   runs the whole lit-mining flow
│   └── knowledge.db            #   20,581 findings, 3,058 associations, 431 diseases
│
└── data/                       # Raw MS-DIAL CSVs  (NOT in git — see Handover)
```

---

## Installation

```bash
# Python 3.11+ recommended
pip install -r requirements.txt
```

Dependencies: streamlit, pandas, numpy, scikit-learn, scipy, statsmodels, matplotlib, seaborn.

---

## How to run

### A) Web app (easiest — no coding)
```bash
streamlit run app.py
```
Then open the URL it prints (default http://localhost:8501). Upload an MS-DIAL CSV
on the **Upload & Analyze** page and view results on the dashboard.

### B) Command-line pipeline
```bash
python lipidomics_ml_pipeline.py            # runs on files in data/
```

### C) Rebuild the databases (optional)
```bash
python populate_database.py                 # rebuild lipid_knowledge.db (pathways)
python lit_mining/run_pipeline.py           # rebuild the literature database
```

---

## Input format

Standard **MS-DIAL** alignment export (CSV or Excel) with columns including
`Alignment ID`, `Metabolite name`, `Ontology`, `MS/MS assigned`, and one column per sample.
Sample groups are auto-detected from the column headers.

---

## The two databases (how mapping works)

| | **Pathway mapping** | **Disease mapping** |
|---|---|---|
| File | `lipid_knowledge.db` | `lit_mining/knowledge.db` |
| Source | LIPID MAPS (fixed reference) | ~11,300 PubMed papers (2021–2026) |
| Method | Ontology → LIPID MAPS ID → super-class → pathway | Text-mine abstracts for lipid + direction + disease (MeSH) |
| Output | 133 classes → 12 super-classes → 8 pathways | 20,581 findings → 3,058 lipid–disease links (431 diseases) |
| Replaces KEGG for… | classification | biological interpretation |

---

## Datasets analysed

4 tissue types × positive/negative ionisation = **8 datasets**, ~70,000 lipid features, 165 samples.
Chemical-exposure comparison (1-NP / BaP / NPYR vs DMSO control) was run in **bacteria** and **intestine**;
**mouse serum** and **neuron** (N2A) were profiled as baselines.

## Status & future work

- ✅ Full pipeline, web app, pathway + disease databases complete.
- 🔜 Time-course exposure studies; larger n for intestine/serum; proteomics integration;
  optional higher-accuracy (LLM-based) literature extraction.
