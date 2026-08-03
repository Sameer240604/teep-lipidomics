import streamlit as st
import os
import sys
import json
import pandas as pd

# --- Literature knowledge base (optional; degrades gracefully if absent) ---
_LIT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "lit_mining")
if _LIT_DIR not in sys.path:
    sys.path.insert(0, _LIT_DIR)
try:
    import literature_lookup as litlook
    _LIT_OK = os.path.exists(os.path.join(_LIT_DIR, "knowledge.db"))
except Exception:
    litlook, _LIT_OK = None, False

st.title("Results Dashboard")

if "summary" not in st.session_state:
    st.info("No analysis results available. Go to **Upload & Analyze** to run the pipeline first.")
    st.stop()

summary = st.session_state["summary"]
output_dir = st.session_state["output_dir"]
ds = summary["dataset"]
meta = summary["metadata"]

# --- Overview Card ---
st.markdown(f"### {ds['name']}")

c1, c2, c3, c4 = st.columns(4)
c1.metric("Features Analyzed", f"{ds['n_features_analyzed']:,}")
c2.metric("Samples", ds['n_samples'])
c3.metric("Background Excluded", ds['n_features_excluded'])
c4.metric("Runtime", f"{meta.get('runtime_seconds', '?')}s")

c5, c6, c7, c8 = st.columns(4)
total_strict = sum(v['strict'] for v in summary['significance'].values())
total_sug = sum(v['suggestive'] for v in summary['significance'].values())
c5.metric("Strict Significant", total_strict)
c6.metric("Suggestive", total_sug)

n_pw_sig = sum(1 for t_pws in summary['pathways'].values() for pw in t_pws if pw['pvalue'] < 0.1)
c7.metric("Significant Pathways", n_pw_sig)
c8.metric("Mechanisms Triggered", len(summary['mechanisms']))

tier = ds['tier_summary']
st.caption(f"Pipeline v{meta['pipeline_version']} | ID Confidence: {tier['Tier 1']} MS2 confirmed, {tier['Tier 2']} putative, {tier['Tier 3']} unknown")

st.divider()

# --- Tabs ---
tab_pca, tab_volcano, tab_bio, tab_pathway, tab_mech, tab_cluster, tab_report = st.tabs(
    ["PCA", "Volcano Plots", "Biomarkers", "Pathways", "Mechanisms", "Clustering", "Report"]
)

# --- PCA ---
with tab_pca:
    pca_path = summary['plots'].get('pca')
    if pca_path and os.path.exists(pca_path):
        st.image(pca_path, use_container_width=True)
    else:
        st.info("PCA plot not available.")

# --- Volcano Plots ---
with tab_volcano:
    volcano_keys = [k for k in summary['plots'] if k.startswith('volcano_')]
    if volcano_keys:
        vtabs = st.tabs([k.replace('volcano_', '') + ' vs DMSO' for k in volcano_keys])
        for vtab, vk in zip(vtabs, volcano_keys):
            with vtab:
                st.image(summary['plots'][vk], use_container_width=True)
    else:
        st.info("No volcano plots available.")

# --- Biomarkers ---
with tab_bio:
    st.markdown("**Scoring:** 40% Statistical significance + 30% |Log2 Fold Change| + 20% RF importance + 10% ID confidence")
    st.markdown("Each component is rank-normalized to [0, 1] before combining.")

    bio_data = summary['biomarkers']
    if bio_data:
        rows = []
        for b in bio_data:
            best_fc = max((abs(v['log2fc']) for v in b['per_treatment'].values() if v['log2fc'] is not None), default=0)
            best_p = min((v['pvalue'] for v in b['per_treatment'].values() if v['pvalue'] is not None), default=1)
            rows.append({
                'Rank': b['rank'],
                'Metabolite': b['name'][:50],
                'Ontology': b['ontology'] or '—',
                'Super-class': b['superclass'] or '—',
                'Tier': b['tier'],
                'Composite': round(b['composite_score'], 3),
                'Stat': round(b['stat_score'], 2),
                'FC': round(b['fc_score'], 2),
                'RF': round(b['rf_score'], 2),
                'Best |FC|': round(best_fc, 2),
                'Best p': f"{best_p:.5f}",
                'm/z': round(b['mz'], 4),
                'RT': round(b['rt'], 2),
            })

        bio_df = pd.DataFrame(rows)

        tier_filter = st.multiselect("Filter by tier", ['Tier 1', 'Tier 2', 'Tier 3'], default=['Tier 1', 'Tier 2', 'Tier 3'])
        search = st.text_input("Search metabolite name", "")

        filtered = bio_df[bio_df['Tier'].isin(tier_filter)]
        if search:
            filtered = filtered[filtered['Metabolite'].str.contains(search, case=False, na=False)]

        st.dataframe(filtered, use_container_width=True, hide_index=True, height=600)

        # Expandable detail for top biomarkers
        st.markdown("---")
        st.markdown("**Biomarker Details** (click to expand)")
        for b in bio_data[:10]:
            with st.expander(f"#{b['rank']} — {b['name'][:60]} [{b['tier']}]"):
                dc1, dc2, dc3 = st.columns(3)
                dc1.markdown(f"**Ontology:** {b['ontology'] or '—'}  \n**Super-class:** {b['superclass'] or '—'}  \n**Pathway:** {b['pathway'] or '—'}")
                dc2.markdown(f"**m/z:** {b['mz']:.4f}  \n**RT:** {b['rt']:.2f} min  \n**Adduct:** {b['adduct']}")
                dc3.markdown(f"**Composite:** {b['composite_score']:.3f}  \n**Gini:** {b['gini_importance']:.5f}  \n**ID:** {b['tier_label']}")

                st.markdown("**Per-treatment statistics:**")
                treat_rows = []
                for t, vals in b['per_treatment'].items():
                    treat_rows.append({
                        'Treatment': t,
                        'Log2 FC': f"{vals['log2fc']:.2f}" if vals['log2fc'] is not None else '—',
                        'p-value': f"{vals['pvalue']:.5f}" if vals['pvalue'] is not None else '—',
                        'FDR': f"{vals['fdr']:.5f}" if vals['fdr'] is not None else '—',
                    })
                st.dataframe(pd.DataFrame(treat_rows), use_container_width=True, hide_index=True)

                # --- Literature evidence from the knowledge database ---
                if _LIT_OK and b.get('ontology'):
                    try:
                        ev = litlook.lookup_lipid(b['ontology'], min_papers=2, top_n=5)
                        if ev['associations']:
                            st.markdown(
                                f"**📚 Literature evidence** — {ev['total_papers']} papers "
                                f"report **{ev['head_group']}**; top disease associations:")
                            arrow = {'increased': '↑ up', 'decreased': '↓ down',
                                     'mixed': '↕ mixed', 'unspecified': '– n/a'}
                            lit_rows = [{
                                'Disease': a['disease'],
                                'Papers': a['n_papers'],
                                'Direction': arrow.get(a['consensus'], a['consensus']),
                                'Example PMIDs': a['pmids'],
                            } for a in ev['associations']]
                            st.dataframe(pd.DataFrame(lit_rows),
                                         use_container_width=True, hide_index=True)
                        else:
                            st.caption(f"📚 No strong literature association for {ev['head_group']} "
                                       f"({ev['total_papers']} papers mention it).")
                    except Exception:
                        pass
    else:
        st.info("No biomarker data available.")

# --- Pathways ---
with tab_pathway:
    treatments = ds['treatments']
    if summary['pathways']:
        selected_treatment = st.selectbox("Select treatment", treatments)
        pw_list = summary['pathways'].get(selected_treatment, [])

        if pw_list:
            pw_rows = []
            for pw in pw_list:
                stars = '★' * pw['confidence_stars'] + '☆' * (5 - pw['confidence_stars'])
                pw_rows.append({
                    'Confidence': stars,
                    'Pathway': pw['pathway'],
                    'Direction': pw['direction'],
                    'Hits': pw['total_hits'],
                    'T1/T2/T3': f"{pw['tier1_hits']}/{pw['tier2_hits']}/{pw['tier3_hits']}",
                    'p-value': f"{pw['pvalue']:.5f}",
                    'Med |FC|': round(pw['median_abs_fc'], 2),
                    'Max |FC|': round(pw['max_abs_fc'], 2),
                    'Mechanisms': pw['mechanisms'],
                })
            st.dataframe(pd.DataFrame(pw_rows), use_container_width=True, hide_index=True)

            st.markdown("---")
            st.markdown("**Pathway Details** (click to expand)")
            for pw in pw_list:
                if pw['pvalue'] < 0.5:
                    stars = '★' * pw['confidence_stars']
                    with st.expander(f"{stars} {pw['pathway']} (p={pw['pvalue']:.5f})"):
                        pc1, pc2 = st.columns(2)
                        pc1.markdown(
                            f"**Direction:** {pw['direction']}  \n"
                            f"**Hits:** {pw['total_hits']} (T1: {pw['tier1_hits']}, T2: {pw['tier2_hits']}, T3: {pw['tier3_hits']})  \n"
                            f"**Background:** {pw['total_background']}  \n"
                            f"**Confidence:** {pw['confidence_label']}"
                        )
                        pc2.markdown(
                            f"**Median |Log2FC|:** {pw['median_abs_fc']:.2f}  \n"
                            f"**Mean Log2FC:** {pw['mean_fc']:.2f}  \n"
                            f"**Max |Log2FC|:** {pw['max_abs_fc']:.2f}  \n"
                            f"**Mechanisms:** {pw['mechanisms']}"
                        )
                        if pw['top_lipids']:
                            st.markdown("**Top supporting lipids:**")
                            for lip in pw['top_lipids']:
                                st.markdown(f"- {lip}")
        else:
            st.info(f"No pathway data for {selected_treatment}.")
    else:
        st.info("No pathway enrichment data available.")

# --- Mechanisms ---
with tab_mech:
    if summary['mechanisms']:
        for m in summary['mechanisms']:
            stars = '★' * m['confidence_stars'] + '☆' * (5 - m['confidence_stars'])
            st.markdown(f"#### {stars} {m['mechanism']} — {m['rule']}")
            st.markdown(f"**Treatment:** {m['treatment']}")
            st.markdown(f"**Confidence:** {m['confidence_label']}")
            if m.get('evidence'):
                st.markdown(f"**Evidence:** {m['evidence']}")
            if m.get('description'):
                st.caption(m['description'])
            st.divider()
    else:
        st.markdown("### No mechanisms met the strict evidence threshold")
        st.markdown(
            "The mechanism interpretation system requires **all** of the following for a rule to trigger:\n\n"
            "- Enrichment p-value < 0.1 (the lipid class must be statistically over-represented)\n"
            "- Minimum 3 supporting lipids\n"
            "- Strict directional match (e.g., 'up' means genuinely upregulated, not 'mixed')\n\n"
            "This conservative approach prevents false biological claims. "
            "The pathway enrichment results (see Pathways tab) still provide useful biological context "
            "even when no specific mechanism can be confidently inferred."
        )

# --- Clustering ---
with tab_cluster:
    cc1, cc2 = st.columns(2)
    hm_path = summary['plots'].get('hierarchical_clustering')
    cm_path = summary['plots'].get('confusion_matrix')
    fi_path = summary['plots'].get('feature_importance')

    if hm_path and os.path.exists(hm_path):
        cc1.image(hm_path, caption="Hierarchical Clustering (Top 50 Biomarkers)", use_container_width=True)
    if cm_path and os.path.exists(cm_path):
        cc2.image(cm_path, caption="SVM Confusion Matrix (CV Accumulated)", use_container_width=True)
    if fi_path and os.path.exists(fi_path):
        st.image(fi_path, caption="Top 20 Biomarkers (Composite Score)", use_container_width=True)

# --- Report ---
with tab_report:
    report_path = os.path.join(output_dir, "REPORT.md")
    if os.path.exists(report_path):
        report_text = open(report_path).read()
        st.markdown(report_text)
        st.download_button("Download REPORT.md", report_text, file_name="REPORT.md", mime="text/markdown")
    else:
        st.info("Report not available.")
