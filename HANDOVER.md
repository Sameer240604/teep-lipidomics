# Project Handover — TEEP Lipidomics Analysis Pipeline

**From:** Sameer Srivastava (TEEP intern)
**To:** [Supervisor / Teacher]
**Date:** August 2026

This document is the single starting point for taking over the project.

---

## 1. What this project is

An automated pipeline that turns raw **MS-DIAL lipidomics** exports into statistics,
machine-learning biomarker rankings, pathway maps, and literature-backed biological
interpretation — usable both as a **command-line tool** and a **web app**. It also
includes a **literature knowledge database** (built from ~11,300 PubMed papers) that
replaces KEGG for biological interpretation, avoiding KEGG's licensing restrictions.

---

## 2. Where everything is

| Item | Location |
|---|---|
| **Source code + README** | GitHub: `https://github.com/Sameer240604/teep-lipidomics` |
| **How to install & run** | See `README.md` in the repo |
| **Pathway database** | `lipid_knowledge.db` (in the repo) |
| **Literature database** | `lit_mining/knowledge.db` (in the repo) |
| **Raw experimental data** | In the offline bundle (see §4) — *not on GitHub, kept private* |
| **Analysis results / figures** | In the offline bundle (§4) |
| **Presentation** | `TEEP_Presentation_updated 4.pptx` / `.pdf` (offline bundle) |
| **Progress reports** | PDF reports (offline bundle) |

> The **code is on GitHub (public)**; the **raw data, results, and documents are in the
> offline bundle** so unpublished lab data is not exposed online.

---

## 3. How to run it (quick start)

```bash
git clone https://github.com/Sameer240604/teep-lipidomics.git
cd teep-lipidomics
pip install -r requirements.txt

# Web app (no coding needed):
streamlit run app.py           # open the printed localhost URL, upload an MS-DIAL CSV

# Or command line:
python lipidomics_ml_pipeline.py
```

To use the raw datasets, copy the `data/` folder from the offline bundle into the repo folder.

---

## 4. Offline bundle contents

A single ZIP (`TEEP_Handover_Bundle.zip`) delivered separately (email / drive / USB) contains
everything that is **not** on GitHub:

- `data/` — the 8 raw MS-DIAL datasets (bacteria, intestine, mouse serum, neuron × pos/neg)
- analysis results and figures
- the final presentation (`.pptx` + `.pdf`)
- all progress reports (PDFs)
- the internship report (`.docx`)

---

## 5. Current status

- ✅ Statistical analysis, PCA, ML (Random Forest + SVM), cross-validation
- ✅ Composite biomarker scoring (40/30/20/10)
- ✅ Pathway mapping via LIPID MAPS (133 classes → 8 pathways) — KEGG removed
- ✅ Literature database: 11,300 papers → 20,581 findings → 3,058 lipid–disease links
- ✅ Streamlit web app (Upload / Results / Downloads / Help)

## 6. Suggested next steps

- Deploy the web app to Streamlit Community Cloud for a permanent shareable link.
- Time-course exposure studies; larger sample sizes for intestine / mouse serum.
- Integrate proteomics data.
- Optional: higher-accuracy (LLM-based) literature extraction to refine the 20,581 findings.

---

## 7. Contact

Sameer Srivastava — ssrivastava060.btech2023@bt.nitrr.ac.in
