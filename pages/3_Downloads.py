import streamlit as st
import os
import glob
import zipfile
import io

st.title("Downloads")

if "summary" not in st.session_state:
    st.info("No analysis results available. Go to **Upload & Analyze** to run the pipeline first.")
    st.stop()

output_dir = st.session_state["output_dir"]
label = st.session_state.get("dataset_label", "results")

if not os.path.exists(output_dir):
    st.error("Results directory not found.")
    st.stop()

# Categorize files
reports = sorted(glob.glob(os.path.join(output_dir, "*.md")))
csvs = sorted(glob.glob(os.path.join(output_dir, "*.csv")))
jsons = sorted(glob.glob(os.path.join(output_dir, "*.json")))
pngs = sorted(glob.glob(os.path.join(output_dir, "*.png")))

st.subheader("Reports")
for f in reports:
    fname = os.path.basename(f)
    with open(f, "rb") as fh:
        st.download_button(f"Download {fname}", fh.read(), file_name=fname, mime="text/markdown", key=f"dl_{fname}")

st.subheader("Data Tables")
for f in csvs + jsons:
    fname = os.path.basename(f)
    mime = "text/csv" if fname.endswith('.csv') else "application/json"
    with open(f, "rb") as fh:
        st.download_button(f"Download {fname}", fh.read(), file_name=fname, mime=mime, key=f"dl_{fname}")

st.subheader("Figures")
cols = st.columns(3)
for i, f in enumerate(pngs):
    fname = os.path.basename(f)
    with cols[i % 3]:
        st.image(f, caption=fname, use_container_width=True)
        with open(f, "rb") as fh:
            st.download_button(f"Download", fh.read(), file_name=fname, mime="image/png", key=f"dl_{fname}")

st.divider()

st.subheader("Download Everything (ZIP)")
zip_buffer = io.BytesIO()
with zipfile.ZipFile(zip_buffer, 'w', zipfile.ZIP_DEFLATED) as zf:
    for f in reports + csvs + jsons + pngs:
        zf.write(f, os.path.basename(f))
zip_buffer.seek(0)
st.download_button(
    "Download complete results as ZIP",
    zip_buffer.getvalue(),
    file_name=f"{label}_results.zip",
    mime="application/zip",
    type="primary",
    use_container_width=True,
)
