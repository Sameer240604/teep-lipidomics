import streamlit as st

st.title("Help & Documentation")

st.markdown("""
## Accepted Input Format

This tool accepts **MS-DIAL alignment result** exports in CSV or Excel format.

The file must contain:
- **4 metadata rows** at the top (Class, File type, Injection order, Batch ID)
- **Column headers** in row 5 (Alignment ID, Average Rt(min), Average Mz, Metabolite name, ...)
- **Sample data columns** after the metadata columns (typically after "MS/MS spectrum")

The Class row (row 1) must contain group labels (e.g., DMSO, 1-NP, BaP, NPYR, QC, POOL).

---

## Pipeline Workflow

1. **Input parsing** — auto-detects sample columns and group labels from MS-DIAL metadata rows
2. **Background exclusion** — removes features matched to blank injections
3. **Preprocessing** — half-minimum imputation, log2 transformation, z-score normalization
4. **Statistical testing** — Mann-Whitney U test per feature (treatment vs control), Benjamini-Hochberg FDR correction
5. **Unsupervised analysis** — PCA (2-component)
6. **Supervised ML** — Random Forest + SVM with stratified cross-validation
7. **Biomarker ranking** — composite score combining statistics, fold change, RF importance, and ID confidence
8. **Pathway enrichment** — Fisher's exact test per lipid super-class, direction-aware
9. **Mechanism interpretation** — rule-based inference with strict evidence thresholds
10. **Report generation** — REPORT.md + all figures + analysis_summary.json

---

## Composite Biomarker Score

Biomarkers are ranked using a weighted composite of four components:

| Component | Weight | Description |
|-----------|--------|-------------|
| Statistical significance | 40% | Rank-normalized -log10(best p-value across treatments) |
| Fold change | 30% | Rank-normalized max |log2 FC| across treatments |
| RF importance | 20% | Rank-normalized Random Forest Gini importance |
| ID confidence | 10% | Tier 1 = 1.0, Tier 2 = 0.5, Tier 3 = 0.1 |

Each component (except ID) is rank-normalized to [0, 1] before combining.

---

## Identification Tiers

| Tier | Label | Criteria |
|------|-------|----------|
| Tier 1 | MS2 confirmed | MS/MS spectrum matched a reference library |
| Tier 2 | Putative | Identified by m/z and retention time match only |
| Tier 3 | Unknown | No structural identification |

---

## Pathway Enrichment

Lipid features are mapped through three levels:
- **133 MS-DIAL ontology classes** (e.g., Cer_NS, PC, FA)
- **12 super-classes** (e.g., Ceramides, Glycerophospholipids, Fatty acids)
- **7 biological pathways** (e.g., Sphingolipid metabolism, Lipid peroxidation)

Enrichment is tested using Fisher's exact test: is a super-class over-represented among significant lipids compared to the full dataset?

---

## Pathway Confidence

| Stars | Label | Criteria |
|-------|-------|----------|
| 5 stars | High | p < 0.001, median |FC| > 2.0, >=10 hits, >=1 MS2 confirmed |
| 4 stars | Good | p < 0.01, median |FC| > 1.5, >=5 hits |
| 3 stars | Moderate | p < 0.05, median |FC| > 1.0, >=3 hits |
| 2 stars | Low | p < 0.1 |
| 1 star | Preliminary | Detected but not significant |

---

## Mechanism Interpretation

The system uses conservative rule-based inference. A mechanism is reported only when **all** conditions are met:

- The relevant lipid super-class is **significantly enriched** (p < 0.1)
- At least **3 supporting lipids** are present
- The direction of regulation **strictly matches** the expected pattern (no "mixed" accepted)

### Active Rules

| Mechanism | Required Pattern |
|-----------|-----------------|
| Ceramide-mediated apoptosis | Ceramides UP and Sphingomyelins DOWN |
| Ferroptosis | Oxidized phospholipids UP |
| Broad oxidative stress | Fatty acids UP and Oxidized phospholipids UP |
| Mitochondrial membrane disruption | Cardiolipins DOWN |
| Phospholipase activation | Lysophospholipids UP and Glycerophospholipids DOWN |

---

## Known Limitations

- **Small sample sizes** (n=3-7): Mann-Whitney U has limited statistical power. The minimum achievable p-value with n=5 vs n=5 is approximately 0.008.
- **Dual significance tiers**: FDR-corrected strict threshold often yields zero significant hits with small n. The suggestive tier (uncorrected p < 0.05) captures biologically plausible candidates while being transparent about the evidence level.
- **Putative identifications**: Most lipid IDs are based on m/z and RT matching only (Tier 2). MS2-confirmed identifications (Tier 1) are rare (typically 1-20% of features).
- **Static pathway mapping**: The ontology-to-pathway mapping is curated from the LIPID MAPS classification, not queried live from an external pathway database, in this version.
- **No dose-response analysis**: Dose-response datasets (e.g., G1) require trend tests not currently implemented.

---

## Pipeline Version

Current version: **2.0** (scientific engine frozen)

Interface version: **3.0**
""")
