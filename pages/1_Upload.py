import streamlit as st
import os
import sys
import tempfile
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipidomics_ml_pipeline import detect_samples_and_classes, analyze_file

WORK_DIR = os.path.join(tempfile.gettempdir(), "teep_analysis")
os.makedirs(WORK_DIR, exist_ok=True)

st.title("TEEP Lipidomics Analysis")
st.markdown("Upload an MS-DIAL export file to receive automated pathway analysis, biomarker prioritization, and biological interpretation.")

st.divider()

uploaded = st.file_uploader(
    "Upload MS-DIAL file",
    type=["csv", "xlsx", "xls"],
    help="Accepted formats: MS-DIAL alignment result exported as CSV or Excel.",
)

if uploaded is None:
    st.info("Upload an MS-DIAL CSV or Excel file to begin.")
    st.stop()

# Save uploaded file
input_path = os.path.join(WORK_DIR, uploaded.name)
with open(input_path, "wb") as f:
    f.write(uploaded.getbuffer())

# Handle Excel conversion
csv_path = input_path
if uploaded.name.endswith(('.xlsx', '.xls')):
    csv_path = input_path.rsplit('.', 1)[0] + '_converted.csv'
    try:
        df_xl = pd.read_excel(input_path, header=None)
        df_xl.to_csv(csv_path, index=False, header=False)
    except Exception as e:
        st.error(f"Failed to read Excel file: {e}")
        st.stop()

# Auto-detection preview
st.subheader("Dataset Preview")

try:
    df, sample_cols, y_all = detect_samples_and_classes(csv_path)
except Exception as e:
    st.error(f"This file does not appear to be a valid MS-DIAL export. Error: {e}")
    st.stop()

if len(sample_cols) == 0:
    st.error("No sample columns detected. Please check that the file is a standard MS-DIAL alignment export with metadata rows (Class, File type, Injection order, Batch ID) above the data.")
    st.stop()

# Compute preview stats
groups = pd.Series(y_all).value_counts().to_dict()
control_found = 'DMSO' in groups
treatments = [g for g in groups if g not in ('DMSO', 'POOL', 'QC')]

col1, col2, col3 = st.columns(3)
col1.metric("Features", f"{df.shape[0]:,}")
col2.metric("Samples", len(sample_cols))
col3.metric("Groups", len(groups))

st.markdown("**Detected groups:**")
group_parts = []
for g, n in sorted(groups.items()):
    if g == 'DMSO':
        group_parts.append(f"**{g}: {n}** (control)")
    elif g in ('POOL', 'QC'):
        group_parts.append(f"{g}: {n} (quality control)")
    else:
        group_parts.append(f"{g}: {n}")
st.markdown(" | ".join(group_parts))

# Validation
if not control_found:
    st.error("No control group (DMSO or Ctrl) detected. The pipeline requires at least one control group for statistical comparison.")
    st.stop()

if len(treatments) == 0:
    st.error("No treatment groups detected. The pipeline requires at least one treatment group in addition to the control.")
    st.stop()

st.success(f"File validated. Control: **DMSO** ({groups['DMSO']} samples). Treatments: **{', '.join(treatments)}**.")

st.divider()

# Analysis trigger
if st.button("Run Analysis", type="primary", use_container_width=True):
    label = uploaded.name.rsplit(".", 1)[0]
    output_dir = os.path.join(WORK_DIR, f"results_{label}")

    progress = st.progress(0, text="Starting analysis...")

    progress.progress(10, text="Loading dataset...")

    try:
        progress.progress(30, text="Running full analysis pipeline...")
        summary = analyze_file(input_path, output_dir=output_dir, dataset_label=label)

        if summary is None:
            progress.empty()
            st.error("Analysis failed. The file may not contain valid treatment vs control groups, or the data format is unexpected.")
            st.stop()

        progress.progress(100, text="Analysis complete.")

        # Store results in session state
        st.session_state["summary"] = summary
        st.session_state["output_dir"] = output_dir
        st.session_state["dataset_label"] = label

        st.success(f"Analysis complete in {summary['metadata'].get('runtime_seconds', '?')} seconds.")

        st.markdown("### Quick Summary")
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Features Analyzed", f"{summary['dataset']['n_features_analyzed']:,}")

        total_sig = sum(v['strict'] for v in summary['significance'].values())
        total_sug = sum(v['suggestive'] for v in summary['significance'].values())
        c2.metric("Significant Lipids", f"{total_sig} strict / {total_sug} suggestive")

        n_pathways_sig = sum(
            1 for t_pws in summary['pathways'].values()
            for pw in t_pws if pw['pvalue'] < 0.1
        )
        c3.metric("Significant Pathways", n_pathways_sig)
        c4.metric("Mechanisms Triggered", len(summary['mechanisms']))

        st.info("Navigate to **Results Dashboard** in the sidebar to explore the full results.")

    except Exception as e:
        progress.empty()
        st.error(f"Analysis failed with error: {e}")
        import traceback
        st.code(traceback.format_exc())
