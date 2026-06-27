import streamlit as st

st.set_page_config(
    page_title="TEEP Lipidomics",
    page_icon="🔬",
    layout="wide",
    initial_sidebar_state="expanded",
)

upload_page = st.Page("pages/1_Upload.py", title="Upload & Analyze", icon="📂", default=True)
results_page = st.Page("pages/2_Results.py", title="Results Dashboard", icon="📊")
downloads_page = st.Page("pages/3_Downloads.py", title="Downloads", icon="📥")
help_page = st.Page("pages/4_Help.py", title="Help", icon="📖")

pg = st.navigation([upload_page, results_page, downloads_page, help_page])
pg.run()
