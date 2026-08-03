import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Headless backend to prevent GUI hangs
import matplotlib.pyplot as plt
import seaborn as sns

from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests

from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import accuracy_score, confusion_matrix
from matplotlib.patches import Patch
import json
import time

# Define styling for premium visualizations
plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['DejaVu Sans', 'Arial', 'Helvetica']
matplotlib.rcParams['figure.titlesize'] = 16
matplotlib.rcParams['axes.titlesize'] = 14
matplotlib.rcParams['axes.labelsize'] = 12

class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, (np.integer,)): return int(obj)
        if isinstance(obj, (np.floating,)): return float(obj)
        if isinstance(obj, (np.bool_,)): return bool(obj)
        return super().default(obj)


class_colors = {
    '1-NP': '#E63946',  # Crimson red
    'BaP': '#2A9D8F',   # Deep teal
    'DMSO': '#457B9D',  # Slate blue (control)
    'NPYR': '#8338EC',  # Purple
    'POOL': '#F15BB5',  # Pink (system check)
    'QC': '#8D99AE'     # Grey (quality control)
}

# ── Ontology → Super-class → Pathway → Mechanism mappings ──
# Loaded from lipid_knowledge.db (built by populate_database.py)

import knowledge_database as _kdb
try:
    _kdb.connect_database()
    ONTOLOGY_TO_SUPERCLASS, SUPERCLASS_TO_PATHWAY, PATHWAY_TO_MECHANISMS = _kdb.get_all_mappings()
except FileNotFoundError:
    print("WARNING: lipid_knowledge.db not found. Run 'python populate_database.py' to create it.")
    ONTOLOGY_TO_SUPERCLASS = {}
    SUPERCLASS_TO_PATHWAY = {}
    PATHWAY_TO_MECHANISMS = {}

ENRICHMENT_P_THRESHOLD = 0.1
MIN_HIT_COUNT = 3

INTERPRETATION_RULES = [
    {
        'name': 'Ceramide-mediated apoptosis',
        'mechanism': 'Apoptosis',
        'conditions': [('Ceramides', 'up'), ('Sphingomyelins', 'down')],
        'description': 'Sphingomyelinase activation: sphingomyelin hydrolysis produces ceramide, a pro-apoptotic signal.',
    },
    {
        'name': 'Ferroptosis',
        'mechanism': 'Ferroptosis',
        'conditions': [('Oxidized phospholipids', 'up')],
        'optional': [('Lysophospholipids', 'up'), ('Sterols', 'down')],
        'description': 'Phospholipid peroxidation, characteristic of iron-dependent ferroptotic cell death.',
    },
    {
        'name': 'Broad oxidative stress',
        'mechanism': 'Oxidative stress',
        'conditions': [('Fatty acids', 'up'), ('Oxidized phospholipids', 'up')],
        'description': 'Accumulation of oxidized fatty acids and phospholipids indicating ROS-mediated lipid damage.',
    },
    {
        'name': 'Mitochondrial membrane disruption',
        'mechanism': 'Mitochondrial dysfunction',
        'conditions': [('Cardiolipins', 'down')],
        'description': 'Cardiolipin loss disrupts inner mitochondrial membrane integrity, potentially releasing cytochrome c.',
    },
    {
        'name': 'Phospholipase activation',
        'mechanism': 'Membrane remodeling',
        'conditions': [('Lysophospholipids', 'up'), ('Glycerophospholipids', 'down')],
        'description': 'Lysophospholipid accumulation with phospholipid depletion indicates phospholipase-mediated membrane degradation.',
    },
]


def get_superclass(ontology_value):
    if pd.isna(ontology_value) or ontology_value in ('Unknown', 'Others', ''):
        return None
    return ONTOLOGY_TO_SUPERCLASS.get(ontology_value, None)


TIER_LABELS = {
    'Tier 1': 'MS2 confirmed',
    'Tier 2': 'Putative',
    'Tier 3': 'Unknown',
}


def is_background_feature(metabolite_name):
    """Identify obvious background/contaminant features that should be excluded."""
    name_lower = str(metabolite_name).lower()
    if 'blank' in name_lower:
        return True, 'Matched to blank injection reference'
    return False, ''


def assign_identification_tier(df):
    """
    Assign identification confidence tiers to each feature.
    Returns a DataFrame with ID_Tier and ID_Confidence columns.
    """
    msms_confirmed = (
        df['MS/MS assigned'].astype(str).str.upper() == 'TRUE'
        if 'MS/MS assigned' in df.columns
        else pd.Series(False, index=df.index)
    )
    met_names = df['Metabolite name'].astype(str)
    is_unknown = (met_names == 'Unknown') | (met_names == '')

    tier = pd.Series('Tier 3', index=df.index)
    tier[~is_unknown] = 'Tier 2'
    tier[~is_unknown & msms_confirmed] = 'Tier 1'

    return pd.DataFrame({
        'ID_Tier': tier.values,
        'ID_Confidence': tier.map(TIER_LABELS).values,
    }, index=df.index)


def run_enrichment_analysis(sig_lipids_df, all_features_df, treatment, output_dir):
    """
    Overrepresentation analysis: for each super-class/pathway, test whether
    altered lipids are enriched vs the full feature background using Fisher's exact test.
    """
    sig_with_ont = sig_lipids_df.dropna(subset=['Ontology']).copy()
    sig_with_ont = sig_with_ont[~sig_with_ont['Ontology'].isin(['Unknown', 'Others', ''])]
    all_with_ont = all_features_df.dropna(subset=['Ontology']).copy()
    all_with_ont = all_with_ont[~all_with_ont['Ontology'].isin(['Unknown', 'Others', ''])]

    sig_with_ont['SuperClass'] = sig_with_ont['Ontology'].map(get_superclass)
    all_with_ont['SuperClass'] = all_with_ont['Ontology'].map(get_superclass)
    sig_with_ont = sig_with_ont.dropna(subset=['SuperClass'])
    all_with_ont = all_with_ont.dropna(subset=['SuperClass'])

    n_sig = len(sig_with_ont)
    n_total = len(all_with_ont)

    if n_sig == 0:
        print(f"  {treatment}: No identified lipids among significant hits — skipping enrichment.")
        return None, None

    # Direction per super-class: count up vs down among significant lipids
    direction_summary = {}
    for sc in sig_with_ont['SuperClass'].unique():
        sc_hits = sig_with_ont[sig_with_ont['SuperClass'] == sc]
        n_up = (sc_hits['Log2FC'] > 0).sum()
        n_down = (sc_hits['Log2FC'] < 0).sum()
        if n_up > n_down * 2:
            direction_summary[sc] = 'up'
        elif n_down > n_up * 2:
            direction_summary[sc] = 'down'
        else:
            direction_summary[sc] = 'mixed'

    # Fisher's exact test per super-class
    enrichment_rows = []
    all_superclasses = all_with_ont['SuperClass'].unique()
    for sc in all_superclasses:
        k = (sig_with_ont['SuperClass'] == sc).sum()
        K = (all_with_ont['SuperClass'] == sc).sum()
        table = [[k, n_sig - k], [K - k, n_total - n_sig - (K - k)]]
        if table[1][1] < 0:
            continue
        _, pval = fisher_exact(table, alternative='greater')
        pathway = SUPERCLASS_TO_PATHWAY.get(sc, 'Unknown')
        mechanisms = PATHWAY_TO_MECHANISMS.get(pathway, [])
        direction = direction_summary.get(sc, 'n/a')

        sc_data = sig_with_ont[sig_with_ont['SuperClass'] == sc]
        top_lipids = sc_data.nsmallest(5, 'pvalue')
        top_names = '; '.join(top_lipids['Metabolite name'].astype(str).tolist())

        tier_breakdown = sc_data['ID_Tier'].value_counts() if 'ID_Tier' in sc_data.columns else pd.Series(dtype=int)

        sc_fc = sc_data['Log2FC'].values
        enrichment_rows.append({
            'SuperClass': sc,
            'Pathway': pathway,
            'Mechanisms': ', '.join(mechanisms),
            'Direction': direction,
            'Hits': k,
            'Background': K,
            'Hit_Rate': f"{k/K*100:.1f}%" if K > 0 else '0%',
            'pvalue': pval,
            'Median_absLog2FC': float(np.median(np.abs(sc_fc))) if len(sc_fc) > 0 else 0.0,
            'Mean_Log2FC': float(np.mean(sc_fc)) if len(sc_fc) > 0 else 0.0,
            'Max_absLog2FC': float(np.max(np.abs(sc_fc))) if len(sc_fc) > 0 else 0.0,
            'Tier1_Hits': int(tier_breakdown.get('Tier 1', 0)),
            'Tier2_Hits': int(tier_breakdown.get('Tier 2', 0)),
            'Tier3_Hits': int(tier_breakdown.get('Tier 3', 0)),
            'Top_Lipids': top_names,
        })

    if not enrichment_rows:
        return None, None

    enrich_df = pd.DataFrame(enrichment_rows)
    _, enrich_fdr, _, _ = multipletests(enrich_df['pvalue'], method='fdr_bh')
    enrich_df['FDR'] = enrich_fdr
    enrich_df = enrich_df.sort_values('pvalue')

    # Pathway-level aggregation
    sig_with_ont['Pathway'] = sig_with_ont['SuperClass'].map(SUPERCLASS_TO_PATHWAY)
    pathway_rows = []
    for pathway in enrich_df['Pathway'].unique():
        pw_data = enrich_df[enrich_df['Pathway'] == pathway]
        total_hits = pw_data['Hits'].sum()
        total_bg = pw_data['Background'].sum()
        best_p = pw_data['pvalue'].min()
        best_fdr = pw_data['FDR'].min()
        directions = pw_data['Direction'].unique()
        if len(directions) == 1:
            pw_dir = directions[0]
        else:
            pw_dir = 'mixed'
        mechanisms = pw_data.iloc[0]['Mechanisms']
        superclasses = ', '.join(pw_data['SuperClass'].tolist())
        top_lipids = '; '.join(pw_data['Top_Lipids'].tolist())

        pw_fc = sig_with_ont.loc[sig_with_ont['Pathway'] == pathway, 'Log2FC'].values

        pathway_rows.append({
            'Pathway': pathway,
            'Total_Hits': total_hits,
            'Total_Background': total_bg,
            'Best_pvalue': best_p,
            'Best_FDR': best_fdr,
            'Direction': pw_dir,
            'Median_absLog2FC': float(np.median(np.abs(pw_fc))) if len(pw_fc) > 0 else 0.0,
            'Mean_Log2FC': float(np.mean(pw_fc)) if len(pw_fc) > 0 else 0.0,
            'Max_absLog2FC': float(np.max(np.abs(pw_fc))) if len(pw_fc) > 0 else 0.0,
            'Tier1_Hits': int(pw_data['Tier1_Hits'].sum()),
            'Tier2_Hits': int(pw_data['Tier2_Hits'].sum()),
            'Tier3_Hits': int(pw_data['Tier3_Hits'].sum()),
            'Mechanisms': mechanisms,
            'SuperClasses': superclasses,
            'Top_Lipids': top_lipids,
        })

    pathway_df = pd.DataFrame(pathway_rows).sort_values('Best_pvalue')

    enrich_df.to_csv(os.path.join(output_dir, f'enrichment_superclass_{treatment}_vs_DMSO.csv'), index=False)
    pathway_df.to_csv(os.path.join(output_dir, f'pathway_summary_{treatment}_vs_DMSO.csv'), index=False)

    return enrich_df, pathway_df


def evaluate_interpretation_rules(superclass_enrichment):
    """
    Check which interpretation rules match the observed data.
    superclass_enrichment: dict of {superclass: {'direction': str, 'pvalue': float, 'hits': int}}
    Requires strict direction match, enrichment p < threshold, and minimum hit count.
    """
    triggered = []
    for rule in INTERPRETATION_RULES:
        required_met = True
        evidence_lines = []
        for sc, expected_dir in rule['conditions']:
            info = superclass_enrichment.get(sc)
            if info is None:
                required_met = False
                break
            observed_dir = info['direction']
            if observed_dir != expected_dir:
                required_met = False
                break
            if info['hits'] < MIN_HIT_COUNT:
                required_met = False
                break
            if info['pvalue'] > ENRICHMENT_P_THRESHOLD:
                required_met = False
                break
            evidence_lines.append(f"{sc} {observed_dir} (n={info['hits']}, p={info['pvalue']:.4f})")
        if not required_met:
            continue

        optional_met = 0
        optional_conditions = rule.get('optional', [])
        for sc, expected_dir in optional_conditions:
            info = superclass_enrichment.get(sc)
            if info is not None and info['direction'] == expected_dir and info['hits'] >= MIN_HIT_COUNT:
                optional_met += 1
                evidence_lines.append(f"{sc} {expected_dir} (n={info['hits']}, p={info['pvalue']:.4f}) [supporting]")

        triggered.append({
            'Rule': rule['name'],
            'Mechanism': rule['mechanism'],
            'Description': rule['description'],
            'Evidence': '; '.join(evidence_lines),
            'Optional_Conditions_Met': f"{optional_met}/{len(optional_conditions)}" if optional_conditions else 'n/a',
        })
    return triggered


CLASS_NORMALIZE = {
    '1np': '1-NP', '1-np': '1-NP',
    'bap': 'BaP', 'ba p': 'BaP',
    'dmso': 'DMSO',
    'npyr': 'NPYR',
    'pool': 'POOL', 'qc pool': 'POOL',
    'qc': 'QC',
    'ctrl': 'DMSO', 'control': 'DMSO',
}


def normalize_class(raw_label):
    """Normalize variable class labels to canonical names."""
    s = str(raw_label).strip()
    s_base = s.split('_')[0].lower().strip()
    if s_base in CLASS_NORMALIZE:
        return CLASS_NORMALIZE[s_base]
    s_lower = s.lower().strip()
    for key, val in CLASS_NORMALIZE.items():
        if key in s_lower:
            return val
    return None


def detect_samples_and_classes(file_path):
    """Auto-detect sample columns and class labels from MS-DIAL metadata rows."""
    df_raw = pd.read_csv(file_path, header=None, nrows=5)
    df = pd.read_csv(file_path, header=4)

    try:
        msms_idx = list(df.columns).index('MS/MS spectrum')
    except ValueError:
        msms_idx = 34

    class_row = df_raw.iloc[0].tolist()
    sample_cols = []
    class_labels = []

    for i in range(msms_idx + 1, len(df.columns)):
        col_name = df.columns[i]
        if i < len(class_row):
            raw_class = class_row[i]
        else:
            raw_class = None

        normalized = normalize_class(raw_class) if pd.notna(raw_class) else None
        if normalized is None:
            normalized = normalize_class(col_name)
        if normalized is None:
            continue
        sample_cols.append(col_name)
        class_labels.append(normalized)

    return df, sample_cols, np.array(class_labels)


def run_analysis(file_path, output_dir, dataset_label=None):
    """Run the entire ML and preprocessing analysis on a single MS-DIAL export file."""
    if dataset_label is None:
        dataset_label = os.path.basename(file_path).replace('.csv', '')

    print(f"\n==================================================")
    print(f"Starting analysis for: {file_path} [{dataset_label}]")
    print(f"Output directory: {output_dir}")
    print(f"==================================================")

    os.makedirs(output_dir, exist_ok=True)

    # 1. Load Dataset with auto-detection
    df, sample_cols, y_all = detect_samples_and_classes(file_path)

    if len(sample_cols) == 0:
        print(f"  ERROR: No sample columns detected in {file_path}. Skipping.")
        return None

    unique_classes = np.unique(y_all)
    print(f"Loaded {df.shape[0]} features across {len(sample_cols)} samples.")
    print(f"Detected classes: {dict(pd.Series(y_all).value_counts())}")

    # Determine control group
    control_group = 'DMSO'
    if control_group not in unique_classes:
        print(f"  WARNING: No DMSO/Ctrl group found. Skipping statistical comparisons.")
        return None

    feature_ids = df['Alignment ID'].astype(str) + "_" + df['Metabolite name']

    # 1b. Background feature exclusion
    bg_mask = df['Metabolite name'].apply(lambda n: is_background_feature(n)[0])
    n_bg = bg_mask.sum()
    if n_bg > 0:
        excluded = df[bg_mask][['Alignment ID', 'Metabolite name', 'Average Mz', 'Average Rt(min)']].copy()
        excluded['Reason'] = df.loc[bg_mask, 'Metabolite name'].apply(lambda n: is_background_feature(n)[1])
        excluded.to_csv(os.path.join(output_dir, 'excluded_background_features.csv'), index=False)
        df = df[~bg_mask].reset_index(drop=True)
        feature_ids = df['Alignment ID'].astype(str) + "_" + df['Metabolite name']
        print(f"Background features excluded: {n_bg} (see excluded_background_features.csv)")
    else:
        excluded = pd.DataFrame()
        print(f"Background features excluded: 0")

    # 2. Extract and Transpose
    X = df[sample_cols].T
    X.columns = feature_ids
    X = X.replace('null', np.nan).astype(float)
    
    # 3. Missing Value Imputation (Half-minimum method)
    # Convert absolute zeros to NaN to treat them as missing values
    X = X.replace(0, np.nan)
    
    missing_count = X.isnull().sum().sum()
    total_cells = X.size
    print(f"Missing values: {missing_count} / {total_cells} ({missing_count / total_cells * 100:.2f}%)")
    
    for col in X.columns:
        col_min = X[col].min(skipna=True)
        if pd.isna(col_min) or col_min <= 0:
            X[col] = X[col].fillna(1.0)  # Fill completely empty columns with a low constant
        else:
            X[col] = X[col].fillna(col_min / 2.0)
            
    # 4. Log2 Transformation & Feature Filtering
    X_log = np.log2(X)
    
    # Filter out zero-variance features (constants)
    variances = X_log.var()
    non_zero_var_cols = variances[variances > 1e-8].index
    print(f"Features filtered out due to zero variance: {len(X.columns) - len(non_zero_var_cols)}")
    X_log = X_log[non_zero_var_cols]
    
    # 5. Statistical Testing: each treatment vs DMSO control
    FC_THRESHOLD = 1.0
    FDR_THRESHOLD = 0.05
    PVAL_RELAXED = 0.05
    treatments = [g for g in np.unique(y_all) if g not in (control_group, 'POOL', 'QC')]
    dmso_idx = [i for i, g in enumerate(y_all) if g == control_group]

    if len(treatments) == 0:
        print(f"  No treatment groups found (only {list(np.unique(y_all))}). Skipping.")
        return None

    meta_cols = ['Alignment ID', 'Metabolite name', 'Average Mz', 'Average Rt(min)', 'Adduct type', 'Ontology']
    for opt_col in ['Formula', 'INCHIKEY', 'SMILES']:
        if opt_col in df.columns:
            meta_cols.append(opt_col)
    feature_meta = df[meta_cols].copy()
    feature_meta['Feature_ID'] = feature_meta['Alignment ID'].astype(str) + '_' + feature_meta['Metabolite name']

    id_tiers = assign_identification_tier(df)
    feature_meta['ID_Tier'] = id_tiers['ID_Tier'].values
    feature_meta['ID_Confidence'] = id_tiers['ID_Confidence'].values

    tier_counts = feature_meta['ID_Tier'].value_counts()
    print(f"Identification confidence: {tier_counts.get('Tier 1', 0)} MS2 confirmed, "
          f"{tier_counts.get('Tier 2', 0)} putative, {tier_counts.get('Tier 3', 0)} unknown")

    unknown_onts = _kdb.list_unknown_ontologies(df['Ontology'].dropna().unique())
    if unknown_onts:
        print(f"  WARNING: {len(unknown_onts)} ontology values not in knowledge database: {unknown_onts[:10]}")
        print(f"  These will be classified as unmapped in pathway analysis.")

    all_stats = []
    for treatment in treatments:
        treat_idx = [i for i, g in enumerate(y_all) if g == treatment]
        dmso_mat = X_log.iloc[dmso_idx].values
        treat_mat = X_log.iloc[treat_idx].values

        log2fcs = treat_mat.mean(axis=0) - dmso_mat.mean(axis=0)
        pvals = np.array([
            mannwhitneyu(treat_mat[:, j], dmso_mat[:, j], alternative='two-sided').pvalue
            if np.ptp(np.concatenate([treat_mat[:, j], dmso_mat[:, j]])) > 0 else 1.0
            for j in range(treat_mat.shape[1])
        ])

        _, fdr, _, _ = multipletests(pvals, method='fdr_bh')

        sig_strict = (fdr < FDR_THRESHOLD) & (np.abs(log2fcs) > FC_THRESHOLD)
        sig_relaxed = (~sig_strict) & (pvals < PVAL_RELAXED) & (np.abs(log2fcs) > FC_THRESHOLD)

        stats_df = pd.DataFrame({
            'Feature_ID': X_log.columns,
            'Treatment': treatment,
            'FoldChange': np.power(2, log2fcs),
            'Log2FC': log2fcs,
            'pvalue': pvals,
            'FDR': fdr,
            'Significant': sig_strict,
            'Suggestive': sig_relaxed,
        })
        all_stats.append(stats_df)

        # Volcano plot — uses raw p-value on y-axis for better visual separation
        neg_log10_p = -np.log10(np.clip(pvals, 1e-300, 1))
        sig_up = sig_strict & (log2fcs > 0)
        sig_down = sig_strict & (log2fcs < 0)
        sug_up = sig_relaxed & (log2fcs > 0)
        sug_down = sig_relaxed & (log2fcs < 0)
        ns = ~sig_strict & ~sig_relaxed

        plt.figure(figsize=(9, 7))
        plt.scatter(log2fcs[ns], neg_log10_p[ns], c='#8D99AE', s=20, alpha=0.3, label='Not significant', zorder=1)
        plt.scatter(log2fcs[sug_up], neg_log10_p[sug_up], c='#F4A261', s=40, alpha=0.7, marker='D', label=f'Suggestive up ({sug_up.sum()})', zorder=2)
        plt.scatter(log2fcs[sug_down], neg_log10_p[sug_down], c='#81B29A', s=40, alpha=0.7, marker='D', label=f'Suggestive down ({sug_down.sum()})', zorder=2)
        plt.scatter(log2fcs[sig_up], neg_log10_p[sig_up], c='#E63946', s=60, alpha=0.9, label=f'Significant up ({sig_up.sum()})', zorder=3)
        plt.scatter(log2fcs[sig_down], neg_log10_p[sig_down], c='#2A9D8F', s=60, alpha=0.9, label=f'Significant down ({sig_down.sum()})', zorder=3)
        plt.axhline(-np.log10(PVAL_RELAXED), ls=':', c='#F4A261', lw=1, label='p < 0.05')
        plt.axhline(-np.log10(FDR_THRESHOLD), ls='--', c='grey', lw=1, label='FDR < 0.05')
        plt.axvline(FC_THRESHOLD, ls='--', c='grey', lw=1)
        plt.axvline(-FC_THRESHOLD, ls='--', c='grey', lw=1)
        plt.xlabel('Log₂ Fold Change', fontweight='bold')
        plt.ylabel('-Log₁₀ p-value', fontweight='bold')
        plt.title(f'Volcano Plot: {treatment} vs DMSO — {os.path.basename(file_path)}', fontweight='bold', pad=15)
        plt.legend(frameon=True, facecolor='white', edgecolor='none', shadow=True, fontsize=8)
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, f'volcano_{treatment}_vs_DMSO.png'), dpi=300)
        plt.close()

        # Export significant + suggestive lipids
        hit_df = stats_df[stats_df['Significant'] | stats_df['Suggestive']].copy()
        hit_df['Tier'] = np.where(hit_df['Significant'], 'Strict (FDR<0.05)', 'Suggestive (p<0.05)')
        hit_df = hit_df.merge(feature_meta, on='Feature_ID', how='left')
        hit_df = hit_df.sort_values('pvalue')
        hit_df.to_csv(os.path.join(output_dir, f'significant_lipids_{treatment}_vs_DMSO.csv'), index=False)
        n_strict = sig_strict.sum()
        n_sug = sig_relaxed.sum()
        print(f"  {treatment} vs DMSO: {n_strict} significant (FDR<0.05), {n_sug} suggestive (p<0.05), |log2FC|>{FC_THRESHOLD}")

    combined_stats = pd.concat(all_stats, ignore_index=True)
    combined_stats.to_csv(os.path.join(output_dir, 'statistical_results_all.csv'), index=False)
    print(f"Statistical results saved to {output_dir}/statistical_results_all.csv")

    # 5a. Pathway Enrichment Analysis
    print("Running pathway enrichment analysis...")
    all_features_with_ont = feature_meta.copy()

    all_mechanisms = []
    for treatment in treatments:
        t_stats = combined_stats[combined_stats['Treatment'] == treatment]
        sig_hits = t_stats[t_stats['Significant'] | t_stats['Suggestive']].copy()
        sig_merged = sig_hits.merge(feature_meta, on='Feature_ID', how='left')

        enrich_df, pathway_df = run_enrichment_analysis(sig_merged, all_features_with_ont, treatment, output_dir)

        if pathway_df is not None and len(pathway_df) > 0:
            print(f"\n  ── {treatment} vs DMSO: Top Pathways ──")
            for _, row in pathway_df.head(5).iterrows():
                print(f"  {row['Pathway']:<35} hits={row['Total_Hits']:>3}  p={row['Best_pvalue']:.4f}  dir={row['Direction']:<6}  → {row['Mechanisms']}")

            # Evaluate interpretation rules
            sc_enrichment = {}
            if enrich_df is not None:
                for _, row in enrich_df.iterrows():
                    sc_enrichment[row['SuperClass']] = {
                        'direction': row['Direction'],
                        'pvalue': row['pvalue'],
                        'hits': row['Hits'],
                    }
            triggered_rules = evaluate_interpretation_rules(sc_enrichment)
            if triggered_rules:
                print(f"\n  ── {treatment} vs DMSO: Mechanism Interpretation ──")
                for rule in triggered_rules:
                    print(f"  ✓ {rule['Rule']}: {rule['Description']}")
                rules_df = pd.DataFrame(triggered_rules)
                rules_df.insert(0, 'Treatment', treatment)
                all_mechanisms.append(rules_df)
            else:
                print(f"  No interpretation rules triggered for {treatment}.")
        else:
            print(f"  {treatment}: No enrichment results.")

    if all_mechanisms:
        mechanisms_df = pd.concat(all_mechanisms, ignore_index=True)
        mechanisms_df.to_csv(os.path.join(output_dir, 'mechanism_interpretation.csv'), index=False)
        print(f"\nMechanism interpretations saved to {output_dir}/mechanism_interpretation.csv")

    # 5b. Normalization / Auto-scaling (Z-score scaling)
    scaler = StandardScaler()
    X_scaled = pd.DataFrame(scaler.fit_transform(X_log), index=X_log.index, columns=X_log.columns)
    
    # 6. Unsupervised Analysis: PCA
    print("Performing PCA...")
    pca = PCA(n_components=2)
    X_pca = pca.fit_transform(X_scaled)
    var_exp = pca.explained_variance_ratio_ * 100
    
    # Plot PCA
    plt.figure(figsize=(9, 7))
    for group in np.unique(y_all):
        mask = (y_all == group)
        plt.scatter(
            X_pca[mask, 0], X_pca[mask, 1],
            label=group, color=class_colors.get(group, '#000000'),
            s=120, alpha=0.85, edgecolors='white', linewidths=1.5
        )
    plt.xlabel(f"PC1 ({var_exp[0]:.2f}% explained variance)", fontweight='bold')
    plt.ylabel(f"PC2 ({var_exp[1]:.2f}% explained variance)", fontweight='bold')
    plt.title(f"PCA score plot - {os.path.basename(file_path)}", fontweight='bold', pad=15)
    plt.legend(frameon=True, facecolor='white', edgecolor='none', shadow=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'pca_plot.png'), dpi=300)
    plt.close()
    
    # 7. Supervised Machine Learning
    train_mask = ~np.isin(y_all, ['POOL', 'QC'])
    X_train = X_scaled[train_mask]
    y_train = y_all[train_mask]

    print(f"Supervised model training dataset: {X_train.shape[0]} samples, {X_train.shape[1]} features.")
    print("Class distribution:", dict(pd.Series(y_train).value_counts()))

    classes_list = sorted(list(set(y_train)))
    n_classes = len(classes_list)
    n_splits = min(5, min(pd.Series(y_train).value_counts()))
    if n_splits < 2 or n_classes < 2:
        print("  Skipping ML — insufficient classes or samples for cross-validation.")
        svm_accs = []
        rf_accs = []
        importances = np.ones(X_train.shape[1]) / X_train.shape[1]
    else:
        cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)
        svm_accs = []
        svm_cm = np.zeros((n_classes, n_classes))
        rf_accs = []

        for fold, (train_idx, val_idx) in enumerate(cv.split(X_train, y_train)):
            X_tr, X_val = X_train.iloc[train_idx], X_train.iloc[val_idx]
            y_tr, y_val = y_train[train_idx], y_train[val_idx]

            svm = SVC(kernel='linear', C=1.0, random_state=42)
            svm.fit(X_tr, y_tr)
            svm_pred = svm.predict(X_val)
            svm_accs.append(accuracy_score(y_val, svm_pred))
            svm_cm += confusion_matrix(y_val, svm_pred, labels=classes_list)

            rf = RandomForestClassifier(n_estimators=100, random_state=42)
            rf.fit(X_tr, y_tr)
            rf_accs.append(accuracy_score(y_val, rf_pred := rf.predict(X_val)))

        print(f"SVM CV Accuracy: {np.mean(svm_accs)*100:.2f}% +/- {np.std(svm_accs)*100:.2f}%")
        print(f"RF  CV Accuracy: {np.mean(rf_accs)*100:.2f}% +/- {np.std(rf_accs)*100:.2f}%")

        plt.figure(figsize=(7, 6))
        svm_cm_norm = svm_cm.astype('float') / np.maximum(svm_cm.sum(axis=1)[:, np.newaxis], 1)
        sns.heatmap(svm_cm_norm, annot=svm_cm, fmt='.0f', cmap='Blues',
                    xticklabels=classes_list, yticklabels=classes_list,
                    cbar=True, annot_kws={"size": 12, "weight": "bold"})
        plt.xlabel('Predicted Label', fontweight='bold', labelpad=10)
        plt.ylabel('True Label', fontweight='bold', labelpad=10)
        plt.title('SVM Confusion Matrix (CV Accumulated)', fontweight='bold', pad=15)
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'confusion_matrix.png'), dpi=300)
        plt.close()
    
    # 8. Feature Importance & Biomarker Selection
    print("Identifying important features using Random Forest...")
    if n_splits >= 2 and n_classes >= 2:
        rf_full = RandomForestClassifier(n_estimators=150, random_state=42)
        rf_full.fit(X_train, y_train)
        importances = rf_full.feature_importances_
    else:
        importances = np.ones(X_scaled.shape[1]) / X_scaled.shape[1]

    # 9. Compute biological metrics
    X_raw_transposed = X.T
    group_means = {}
    all_groups = [control_group] + treatments
    for group in all_groups:
        group_cols = [sample_cols[i] for i in range(len(y_all)) if y_all[i] == group]
        if group_cols:
            group_means[group] = X_raw_transposed[group_cols].mean(axis=1)

    X_log_transposed = X_log.T
    log2_fc = {}
    ctrl_cols = [sample_cols[i] for i in range(len(y_all)) if y_all[i] == control_group]
    for group in treatments:
        grp_cols = [sample_cols[i] for i in range(len(y_all)) if y_all[i] == group]
        if grp_cols and ctrl_cols:
            log2_fc[group] = X_log_transposed[grp_cols].mean(axis=1) - X_log_transposed[ctrl_cols].mean(axis=1)

    importance_df = pd.DataFrame({
        'Feature_ID': X_scaled.columns,
        'Gini_Importance': importances
    })

    bio_stats = pd.DataFrame(index=X_scaled.columns)
    for group, means in group_means.items():
        bio_stats[f'Mean_Intensity_{group}'] = means
    for group, fcs in log2_fc.items():
        bio_stats[f'Log2FC_{group}_vs_{control_group}'] = fcs

    importance_df = importance_df.merge(bio_stats, left_on='Feature_ID', right_index=True)
    importance_df = importance_df.merge(feature_meta, on='Feature_ID')
    
    # Merge statistical test results (pivot: one row per feature, columns per treatment)
    for treatment in treatments:
        t_stats = combined_stats[combined_stats['Treatment'] == treatment][['Feature_ID', 'pvalue', 'FDR', 'Significant']].copy()
        t_stats = t_stats.rename(columns={
            'pvalue': f'pvalue_{treatment}_vs_DMSO',
            'FDR': f'FDR_{treatment}_vs_DMSO',
            'Significant': f'Sig_{treatment}_vs_DMSO',
        })
        importance_df = importance_df.merge(t_stats, on='Feature_ID', how='left')

    # Composite Biomarker Score (40% stat, 30% FC, 20% RF, 10% ID)
    pval_cols = [c for c in importance_df.columns if c.startswith('pvalue_')]
    fc_cols = [c for c in importance_df.columns if c.startswith('Log2FC_')]

    best_pval = importance_df[pval_cols].min(axis=1) if pval_cols else pd.Series(1.0, index=importance_df.index)
    max_abs_fc = importance_df[fc_cols].abs().max(axis=1) if fc_cols else pd.Series(0.0, index=importance_df.index)
    gini = importance_df['Gini_Importance']

    stat_raw = -np.log10(best_pval.clip(lower=1e-300))
    fc_raw = max_abs_fc
    rf_raw = gini
    id_raw = importance_df['ID_Tier'].map({'Tier 1': 1.0, 'Tier 2': 0.5, 'Tier 3': 0.1})

    def rank_normalize(s):
        ranked = s.rank(method='average', ascending=True)
        return ranked / ranked.max()

    stat_score = rank_normalize(stat_raw)
    fc_score = rank_normalize(fc_raw)
    rf_score = rank_normalize(rf_raw)
    id_score = id_raw

    composite = 0.40 * stat_score + 0.30 * fc_score + 0.20 * rf_score + 0.10 * id_score

    importance_df['Stat_Score'] = stat_score.values
    importance_df['FC_Score'] = fc_score.values
    importance_df['RF_Score'] = rf_score.values
    importance_df['ID_Score'] = id_score.values
    importance_df['Composite_Score'] = composite.values
    importance_df = importance_df.sort_values(by='Composite_Score', ascending=False)
    importance_df['Composite_Rank'] = range(1, len(importance_df) + 1)

    # Export full MetaboAnalyst/biological interpretation ready CSV
    csv_out_path = os.path.join(output_dir, 'biomarkers_metaboanalyst_ready.csv')
    importance_df.to_csv(csv_out_path, index=False)
    print(f"Exported biomarker details and annotations to {csv_out_path}")
    
    # Plot top 20 biomarkers by composite score
    plt.figure(figsize=(11, 8))
    top_20 = importance_df.head(20).copy()
    top_20['Lipid_Label'] = top_20['Metabolite name'].astype(str).str[:40] + " [" + top_20['ID_Tier'] + "]"
    colors = top_20['ID_Tier'].map({'Tier 1': '#059669', 'Tier 2': '#f59e0b', 'Tier 3': '#9ca3af'})
    plt.barh(range(19, -1, -1), top_20['Composite_Score'], color=colors, edgecolor='white', linewidth=0.5)
    plt.yticks(range(19, -1, -1), top_20['Lipid_Label'])
    plt.xlabel('Composite Score (40% Stat + 30% FC + 20% RF + 10% ID)', fontweight='bold')
    plt.title('Top 20 Biomarkers (Composite Score)', fontweight='bold', pad=15)
    legend_items = [Patch(color='#059669', label='Tier 1: MS2 confirmed'),
                    Patch(color='#f59e0b', label='Tier 2: Putative'),
                    Patch(color='#9ca3af', label='Tier 3: Unknown')]
    plt.legend(handles=legend_items, loc='lower right', frameon=True)
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'feature_importance.png'), dpi=300)
    plt.close()
    
    # 10. Hierarchical Clustering (Clustermap of top 50 biomarkers)
    print("Generating hierarchical clustering map of top 50 biomarkers...")
    top_50_features = importance_df.head(50)['Feature_ID'].values
    X_scaled_top50 = X_scaled[top_50_features]
    
    sample_colors = [class_colors.get(cls, '#333333') for cls in y_all]
    
    # Use Seaborn clustermap to plot
    # Clean up column labels for heatmap (Metabolite names only instead of long IDs)
    feature_labels_map = dict(zip(importance_df['Feature_ID'], importance_df['Metabolite name']))
    X_scaled_top50_renamed = X_scaled_top50.rename(columns=feature_labels_map)
    
    g = sns.clustermap(
        X_scaled_top50_renamed.T, cmap='vlag', metric='correlation', method='average',
        col_colors=sample_colors, figsize=(13, 11),
        cbar_kws={'label': 'Z-Score Normalized Abundance'}
    )
    
    # Add legend to clustermap
    legend_elements = [Patch(facecolor=color, label=label) for label, color in class_colors.items() if label in y_all]
    g.ax_col_dendrogram.legend(handles=legend_elements, loc='upper right', bbox_to_anchor=(1.2, 1.0))
    
    plt.title(f"Hierarchical Clustering Heatmap (Top 50 Biomarkers)", fontweight='bold', pad=10)
    g.savefig(os.path.join(output_dir, 'hierarchical_clustering.png'), dpi=300)
    plt.close()
    
    print(f"Analysis complete for {file_path}. All plots and files successfully saved.")

    return {
        'dataset': dataset_label,
        'file': file_path,
        'n_features': df.shape[0],
        'n_features_excluded': n_bg,
        'n_samples': len(sample_cols),
        'classes': dict(pd.Series(y_all).value_counts()),
        'treatments': treatments,
        'combined_stats': combined_stats,
        'importance_df': importance_df,
        'feature_meta': feature_meta,
        'excluded_features': excluded,
    }


def generate_cross_dataset_report(all_results, output_dir='cross_dataset_report'):
    """Generate a comparative summary across all analyzed datasets."""
    os.makedirs(output_dir, exist_ok=True)

    # 1. Collect all pathway summaries
    pathway_records = []
    mechanism_records = []
    biomarker_records = []

    for result in all_results:
        ds = result['dataset']
        combined = result['combined_stats']
        imp_df = result['importance_df']
        fmeta = result['feature_meta']

        for treatment in result['treatments']:
            t_stats = combined[combined['Treatment'] == treatment]
            sig_hits = t_stats[t_stats['Significant'] | t_stats['Suggestive']].copy()
            sig_merged = sig_hits.merge(fmeta, on='Feature_ID', how='left')

            # Pathway enrichment
            sig_with_ont = sig_merged.dropna(subset=['Ontology']).copy()
            sig_with_ont = sig_with_ont[~sig_with_ont['Ontology'].isin(['Unknown', 'Others', ''])]
            sig_with_ont['SuperClass'] = sig_with_ont['Ontology'].map(get_superclass)
            sig_with_ont = sig_with_ont.dropna(subset=['SuperClass'])

            all_with_ont = fmeta.dropna(subset=['Ontology']).copy()
            all_with_ont = all_with_ont[~all_with_ont['Ontology'].isin(['Unknown', 'Others', ''])]
            all_with_ont['SuperClass'] = all_with_ont['Ontology'].map(get_superclass)
            all_with_ont = all_with_ont.dropna(subset=['SuperClass'])
            n_sig = len(sig_with_ont)
            n_total = len(all_with_ont)

            sc_enrichment = {}
            for sc in sig_with_ont['SuperClass'].unique():
                sc_hits = sig_with_ont[sig_with_ont['SuperClass'] == sc]
                k = len(sc_hits)
                K = (all_with_ont['SuperClass'] == sc).sum()
                n_up = (sc_hits['Log2FC'] > 0).sum()
                n_down = (sc_hits['Log2FC'] < 0).sum()
                if n_up > n_down * 2:
                    direction = 'up'
                elif n_down > n_up * 2:
                    direction = 'down'
                else:
                    direction = 'mixed'
                table = [[k, n_sig - k], [K - k, max(0, n_total - n_sig - (K - k))]]
                _, pval = fisher_exact(table, alternative='greater')

                sc_enrichment[sc] = {'direction': direction, 'pvalue': pval, 'hits': k}
                pathway = SUPERCLASS_TO_PATHWAY.get(sc, 'Unknown')
                pathway_records.append({
                    'Dataset': ds,
                    'Treatment': treatment,
                    'SuperClass': sc,
                    'Pathway': pathway,
                    'Direction': direction,
                    'Hits': k,
                })

            # Mechanism rules
            triggered = evaluate_interpretation_rules(sc_enrichment)
            for rule in triggered:
                mechanism_records.append({
                    'Dataset': ds,
                    'Treatment': treatment,
                    'Mechanism': rule['Mechanism'],
                    'Rule': rule['Rule'],
                })

            # Top biomarkers per treatment
            t_sig = sig_merged.nsmallest(20, 'pvalue')
            for _, row in t_sig.iterrows():
                ont = row.get('Ontology', '')
                biomarker_records.append({
                    'Dataset': ds,
                    'Treatment': treatment,
                    'Feature_ID': row['Feature_ID'],
                    'Metabolite_name': row.get('Metabolite name', ''),
                    'Ontology': ont if pd.notna(ont) else '',
                    'SuperClass': get_superclass(ont) if pd.notna(ont) else '',
                    'Log2FC': row['Log2FC'],
                    'pvalue': row['pvalue'],
                })

    pw_df = pd.DataFrame(pathway_records)
    mech_df = pd.DataFrame(mechanism_records)
    bio_df = pd.DataFrame(biomarker_records)

    # 2. Cross-dataset pathway recurrence
    if len(pw_df) > 0:
        pw_recurrence = pw_df.groupby('Pathway').agg(
            Datasets=('Dataset', 'nunique'),
            Dataset_List=('Dataset', lambda x: ', '.join(sorted(x.unique()))),
            Treatments=('Treatment', 'nunique'),
            Total_Hits=('Hits', 'sum'),
            Dominant_Direction=('Direction', lambda x: x.mode().iloc[0] if len(x.mode()) > 0 else 'mixed'),
        ).sort_values('Datasets', ascending=False)
        pw_recurrence.to_csv(os.path.join(output_dir, 'pathway_recurrence.csv'))
        print("\n══════════════════════════════════════════")
        print("CROSS-DATASET PATHWAY RECURRENCE")
        print("══════════════════════════════════════════")
        for pathway, row in pw_recurrence.iterrows():
            print(f"  {pathway:<40} {row['Datasets']} datasets  {row['Total_Hits']:>4} hits  dir={row['Dominant_Direction']}")

    # 3. Cross-dataset mechanism recurrence
    if len(mech_df) > 0:
        mech_recurrence = mech_df.groupby(['Mechanism', 'Rule']).agg(
            Datasets=('Dataset', 'nunique'),
            Dataset_List=('Dataset', lambda x: ', '.join(sorted(x.unique()))),
            Treatments=('Treatment', 'nunique'),
        ).sort_values('Datasets', ascending=False)
        mech_recurrence.to_csv(os.path.join(output_dir, 'mechanism_recurrence.csv'))
        print("\n══════════════════════════════════════════")
        print("CROSS-DATASET MECHANISM RECURRENCE")
        print("══════════════════════════════════════════")
        for (mech, rule), row in mech_recurrence.iterrows():
            print(f"  {rule:<45} {row['Datasets']} datasets  ({row['Dataset_List']})")

    # 4. Cross-dataset biomarker recurrence (by ontology class, not exact feature)
    if len(bio_df) > 0:
        bio_by_class = bio_df[bio_df['SuperClass'] != ''].groupby('SuperClass').agg(
            Datasets=('Dataset', 'nunique'),
            Dataset_List=('Dataset', lambda x: ', '.join(sorted(x.unique()))),
            Total_Appearances=('Feature_ID', 'count'),
            Avg_Log2FC=('Log2FC', 'mean'),
            Example_Lipids=('Metabolite_name', lambda x: '; '.join(x.unique()[:5])),
        ).sort_values('Datasets', ascending=False)
        bio_by_class.to_csv(os.path.join(output_dir, 'biomarker_class_recurrence.csv'))

        # Also check exact metabolite name recurrence
        bio_named = bio_df[~bio_df['Metabolite_name'].str.contains('Unknown|^$', na=True)]
        if len(bio_named) > 0:
            exact_recurrence = bio_named.groupby('Metabolite_name').agg(
                Datasets=('Dataset', 'nunique'),
                Dataset_List=('Dataset', lambda x: ', '.join(sorted(x.unique()))),
                Ontology=('Ontology', 'first'),
                Avg_Log2FC=('Log2FC', 'mean'),
            ).sort_values('Datasets', ascending=False)
            exact_recurrence = exact_recurrence[exact_recurrence['Datasets'] > 1]
            exact_recurrence.to_csv(os.path.join(output_dir, 'biomarker_exact_recurrence.csv'))

            print("\n══════════════════════════════════════════")
            print("RECURRING BIOMARKERS (same lipid, multiple datasets)")
            print("══════════════════════════════════════════")
            for name, row in exact_recurrence.head(20).iterrows():
                print(f"  {name:<55} {row['Datasets']} datasets  avg_FC={row['Avg_Log2FC']:+.2f}  [{row['Ontology']}]")

    # 5. Per-dataset summary table
    summary_rows = []
    for result in all_results:
        ds = result['dataset']
        combined = result['combined_stats']
        n_sig = combined['Significant'].sum()
        n_sug = combined['Suggestive'].sum()
        summary_rows.append({
            'Dataset': ds,
            'Features': result['n_features'],
            'Samples': result['n_samples'],
            'Classes': str(result['classes']),
            'Treatments': ', '.join(result['treatments']),
            'Strict_Significant': n_sig,
            'Suggestive': n_sug,
        })
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(os.path.join(output_dir, 'dataset_summary.csv'), index=False)

    print(f"\nCross-dataset report saved to {output_dir}/")
    return pw_recurrence if len(pw_df) > 0 else None


PIPELINE_VERSION = '2.0'


def compute_pathway_confidence(row):
    """
    Assign a confidence rating to a pathway based on objective criteria.
    ★★★★★ = p<0.001, effect size>2.0, ≥10 hits, ≥1 Tier 1 lipid
    ★★★★  = p<0.01, effect size>1.5, ≥5 hits
    ★★★   = p<0.05, effect size>1.0, ≥3 hits
    ★★    = p<0.1
    ★     = detected but not significant
    """
    p = row.get('Best_pvalue', 1.0)
    med_fc = row.get('Median_absLog2FC', 0.0)
    hits = row.get('Total_Hits', 0)
    t1 = row.get('Tier1_Hits', 0)

    if p < 0.001 and med_fc > 2.0 and hits >= 10 and t1 >= 1:
        return 5, 'High'
    if p < 0.01 and med_fc > 1.5 and hits >= 5:
        return 4, 'Good'
    if p < 0.05 and med_fc > 1.0 and hits >= 3:
        return 3, 'Moderate'
    if p < 0.1:
        return 2, 'Low'
    return 1, 'Preliminary'


def compute_mechanism_confidence(rule_row, pathway_data):
    """
    Assign confidence to a mechanism trigger.
    Uses the enrichment p-values and effect sizes of the supporting pathways.
    """
    evidence = str(rule_row.get('Evidence', ''))
    if 'p=0.00' in evidence:
        return 4, 'Good'
    if 'p=0.0' in evidence:
        return 3, 'Moderate'
    if evidence and evidence != '':
        return 2, 'Low'
    return 1, 'Preliminary'


def build_analysis_summary(result, output_dir):
    """
    Build a structured summary object from pipeline results.
    This is the single source of truth for the UI — it reads the result dict
    and output CSVs once and organizes everything the interface needs.
    """
    combined = result['combined_stats']
    imp_df = result['importance_df']
    fmeta = result['feature_meta']
    treatments = result['treatments']

    # --- Metadata ---
    metadata = {
        'pipeline_version': PIPELINE_VERSION,
        'analysis_date': pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S'),
        'random_seed': 42,
        'qc_filter_enabled': False,
        'n_background_excluded': result.get('n_features_excluded', 0),
        'output_dir': output_dir,
    }

    # --- Dataset info ---
    tier_counts = fmeta['ID_Tier'].value_counts() if 'ID_Tier' in fmeta.columns else pd.Series(dtype=int)
    dataset_info = {
        'name': result['dataset'],
        'source_file': result['file'],
        'n_features': result['n_features'],
        'n_features_excluded': result.get('n_features_excluded', 0),
        'n_features_analyzed': result['n_features'] - result.get('n_features_excluded', 0),
        'n_samples': result['n_samples'],
        'groups': result['classes'],
        'treatments': treatments,
        'control_group': 'DMSO',
        'tier_summary': {
            'Tier 1': int(tier_counts.get('Tier 1', 0)),
            'Tier 2': int(tier_counts.get('Tier 2', 0)),
            'Tier 3': int(tier_counts.get('Tier 3', 0)),
        },
    }

    # --- Analysis summary ---
    sig_by_treatment = {}
    for t in treatments:
        t_data = combined[combined['Treatment'] == t]
        sig_by_treatment[t] = {
            'strict': int(t_data['Significant'].sum()),
            'suggestive': int(t_data['Suggestive'].sum()),
            'total': int(t_data['Significant'].sum() + t_data['Suggestive'].sum()),
        }

    # --- Biomarker details (top 50) ---
    biomarkers = []
    for _, row in imp_df.head(50).iterrows():

        per_treatment = {}
        for t in treatments:
            fc_col = f'Log2FC_{t}_vs_DMSO'
            p_col = f'pvalue_{t}_vs_DMSO'
            fdr_col = f'FDR_{t}_vs_DMSO'
            per_treatment[t] = {
                'log2fc': float(row[fc_col]) if fc_col in row.index else None,
                'pvalue': float(row[p_col]) if p_col in row.index else None,
                'fdr': float(row[fdr_col]) if fdr_col in row.index else None,
            }

        ont = str(row.get('Ontology', ''))
        if ont in ('nan', ''): ont = None
        superclass = get_superclass(ont) if ont else None
        pathway = SUPERCLASS_TO_PATHWAY.get(superclass, None) if superclass else None

        biomarkers.append({
            'rank': int(row.get('Composite_Rank', 0)),
            'feature_id': row['Feature_ID'],
            'name': str(row.get('Metabolite name', '')),
            'ontology': ont,
            'superclass': superclass,
            'pathway': pathway,
            'tier': row.get('ID_Tier', 'Unknown'),
            'tier_label': row.get('ID_Confidence', 'Unknown'),
            'mz': float(row.get('Average Mz', 0)),
            'rt': float(row.get('Average Rt(min)', 0)),
            'adduct': str(row.get('Adduct type', '')),
            'composite_score': float(row.get('Composite_Score', 0)),
            'stat_score': float(row.get('Stat_Score', 0)),
            'fc_score': float(row.get('FC_Score', 0)),
            'rf_score': float(row.get('RF_Score', 0)),
            'id_score': float(row.get('ID_Score', 0)),
            'gini_importance': float(row.get('Gini_Importance', 0)),
            'per_treatment': per_treatment,
        })

    # --- Pathway details (per treatment) ---
    pathways_by_treatment = {}
    for t in treatments:
        pw_file = os.path.join(output_dir, f'pathway_summary_{t}_vs_DMSO.csv')
        enrich_file = os.path.join(output_dir, f'enrichment_superclass_{t}_vs_DMSO.csv')
        if not os.path.exists(pw_file):
            continue
        pw_df = pd.read_csv(pw_file)
        enrich_df = pd.read_csv(enrich_file) if os.path.exists(enrich_file) else None

        pw_list = []
        for _, row in pw_df.iterrows():
            stars, label = compute_pathway_confidence(row)
            supporting_lipids = str(row.get('Top_Lipids', '')).split('; ')[:10]

            pw_list.append({
                'pathway': row['Pathway'],
                'total_hits': int(row['Total_Hits']),
                'total_background': int(row['Total_Background']),
                'pvalue': float(row['Best_pvalue']),
                'fdr': float(row.get('Best_FDR', 1.0)),
                'direction': row['Direction'],
                'median_abs_fc': float(row.get('Median_absLog2FC', 0)),
                'mean_fc': float(row.get('Mean_Log2FC', 0)),
                'max_abs_fc': float(row.get('Max_absLog2FC', 0)),
                'tier1_hits': int(row.get('Tier1_Hits', 0)),
                'tier2_hits': int(row.get('Tier2_Hits', 0)),
                'tier3_hits': int(row.get('Tier3_Hits', 0)),
                'mechanisms': row.get('Mechanisms', ''),
                'superclasses': row.get('SuperClasses', ''),
                'confidence_stars': stars,
                'confidence_label': label,
                'top_lipids': [l.strip() for l in supporting_lipids if l.strip()],
            })
        pathways_by_treatment[t] = pw_list

    # --- Mechanism details ---
    mech_file = os.path.join(output_dir, 'mechanism_interpretation.csv')
    mechanisms = []
    if os.path.exists(mech_file):
        mech_df = pd.read_csv(mech_file)
        for _, row in mech_df.iterrows():
            stars, label = compute_mechanism_confidence(row, pathways_by_treatment)
            mechanisms.append({
                'treatment': row['Treatment'],
                'mechanism': row['Mechanism'],
                'rule': row['Rule'],
                'description': row.get('Description', ''),
                'evidence': row.get('Evidence', ''),
                'confidence_stars': stars,
                'confidence_label': label,
            })

    # --- Plots (file paths) ---
    plots = {
        'pca': os.path.join(output_dir, 'pca_plot.png'),
        'feature_importance': os.path.join(output_dir, 'feature_importance.png'),
        'hierarchical_clustering': os.path.join(output_dir, 'hierarchical_clustering.png'),
        'confusion_matrix': os.path.join(output_dir, 'confusion_matrix.png'),
    }
    for t in treatments:
        vp = os.path.join(output_dir, f'volcano_{t}_vs_DMSO.png')
        if os.path.exists(vp):
            plots[f'volcano_{t}'] = vp

    # Filter to only existing files
    plots = {k: v for k, v in plots.items() if os.path.exists(v)}

    # --- Excluded features ---
    excluded_list = []
    excl = result.get('excluded_features', pd.DataFrame())
    if len(excl) > 0:
        for _, row in excl.iterrows():
            excluded_list.append({
                'name': row['Metabolite name'],
                'mz': float(row.get('Average Mz', 0)),
                'rt': float(row.get('Average Rt(min)', 0)),
                'reason': row.get('Reason', ''),
            })

    summary = {
        'metadata': metadata,
        'dataset': dataset_info,
        'significance': sig_by_treatment,
        'biomarkers': biomarkers,
        'pathways': pathways_by_treatment,
        'mechanisms': mechanisms,
        'plots': plots,
        'excluded_features': excluded_list,
    }

    summary_path = os.path.join(output_dir, 'analysis_summary.json')
    with open(summary_path, 'w') as f:
        json.dump(summary, f, indent=2, cls=NumpyEncoder)
    print(f"Analysis summary saved to {summary_path}")

    return summary


def generate_report(result, output_dir):
    """Generate a markdown summary report from run_analysis() output."""
    ds = result['dataset']
    combined = result['combined_stats']
    imp_df = result['importance_df']
    fmeta = result['feature_meta']
    treatments = result['treatments']

    lines = []
    lines.append(f"# Lipidomics Analysis Report: {ds}")
    lines.append(f"")
    lines.append(f"**Pipeline version:** {PIPELINE_VERSION}  ")
    lines.append(f"**Analysis date:** {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M')}  ")
    lines.append(f"**Source file:** `{result['file']}`  ")
    lines.append(f"**Features:** {result['n_features']} ({result.get('n_features_excluded', 0)} background excluded)  ")
    lines.append(f"**Samples:** {result['n_samples']}  ")
    class_str = ', '.join(f"{k}: {v}" for k, v in result['classes'].items())
    lines.append(f"**Groups:** {class_str}  ")
    lines.append(f"**Random seed:** 42  ")
    lines.append(f"")

    # Background feature exclusion
    n_excluded = result.get('n_features_excluded', 0)
    excluded_df = result.get('excluded_features', pd.DataFrame())
    if n_excluded > 0:
        lines.append(f"## Background Feature Exclusion")
        lines.append(f"")
        lines.append(f"**{n_excluded} background features excluded** before analysis:")
        lines.append(f"")
        lines.append(f"| Metabolite | m/z | RT (min) | Reason |")
        lines.append(f"|---|---|---|---|")
        for _, row in excluded_df.iterrows():
            mz = f"{row.get('Average Mz', 0):.4f}"
            rt = f"{row.get('Average Rt(min)', 0):.2f}"
            lines.append(f"| {row['Metabolite name']} | {mz} | {rt} | {row['Reason']} |")
        lines.append(f"")

    # Significant lipids summary
    lines.append(f"## Significant Lipids")
    lines.append(f"")
    lines.append(f"| Comparison | Strict (FDR<0.05) | Suggestive (p<0.05) |")
    lines.append(f"|---|---|---|")
    for treatment in treatments:
        t_data = combined[combined['Treatment'] == treatment]
        n_strict = t_data['Significant'].sum()
        n_sug = t_data['Suggestive'].sum()
        lines.append(f"| {treatment} vs DMSO | {n_strict} | {n_sug} |")
    lines.append(f"")

    # Identification confidence
    if 'ID_Tier' in fmeta.columns:
        tier_counts = fmeta['ID_Tier'].value_counts()
        total_feat = len(fmeta)
        lines.append(f"## Identification Confidence")
        lines.append(f"")
        lines.append(f"| Tier | Description | Count | % of Total |")
        lines.append(f"|---|---|---|---|")
        for tier, desc in [('Tier 1', 'MS2 confirmed'), ('Tier 2', 'Putative (m/z + RT)'), ('Tier 3', 'Unknown')]:
            n = tier_counts.get(tier, 0)
            pct = f"{n/total_feat*100:.1f}%"
            lines.append(f"| {tier} | {desc} | {n} | {pct} |")
        lines.append(f"")

        # Tier breakdown in top 20 biomarkers
        if 'ID_Tier' in imp_df.columns:
            top20_tiers = imp_df.head(20)['ID_Tier'].value_counts()
            lines.append(f"**Top 20 biomarkers by tier:** "
                         + ', '.join(f"{tier}: {top20_tiers.get(tier, 0)}" for tier in ['Tier 1', 'Tier 2', 'Tier 3']))
            lines.append(f"")

    # Top biomarkers
    has_composite = 'Composite_Score' in imp_df.columns
    if has_composite:
        lines.append(f"## Top 20 Biomarkers (Composite Score)")
        lines.append(f"")
        lines.append(f"**Scoring formula:** 40% Statistical significance + 30% |Log2 Fold Change| + 20% RF importance + 10% ID confidence  ")
        lines.append(f"Each component is rank-normalized to [0, 1] before combining.  ")
        lines.append(f"")
        lines.append(f"| Rank | Metabolite | Tier | Composite | Stat | FC | RF | m/z |")
        lines.append(f"|---|---|---|---|---|---|---|---|")
        for i, (_, row) in enumerate(imp_df.head(20).iterrows()):
            name = str(row.get('Metabolite name', ''))[:45]
            tier = row.get('ID_Tier', '—')
            comp = f"{row['Composite_Score']:.3f}"
            stat = f"{row['Stat_Score']:.2f}"
            fc = f"{row['FC_Score']:.2f}"
            rf = f"{row['RF_Score']:.2f}"
            mz = f"{row.get('Average Mz', 0):.4f}"
            lines.append(f"| {i+1} | {name} | {tier} | {comp} | {stat} | {fc} | {rf} | {mz} |")
    else:
        lines.append(f"## Top 20 Biomarkers (Random Forest Importance)")
        lines.append(f"")
        lines.append(f"| Rank | Metabolite | Ontology | Gini Importance | m/z | RT (min) |")
        lines.append(f"|---|---|---|---|---|---|")
        for i, (_, row) in enumerate(imp_df.head(20).iterrows()):
            name = str(row.get('Metabolite name', ''))[:50]
            ont = str(row.get('Ontology', ''))
            if ont == 'nan' or ont == '': ont = '—'
            gini = f"{row['Gini_Importance']:.5f}"
            mz = f"{row.get('Average Mz', 0):.4f}"
            rt = f"{row.get('Average Rt(min)', 0):.2f}"
            lines.append(f"| {i+1} | {name} | {ont} | {gini} | {mz} | {rt} |")
    lines.append(f"")

    # Literature evidence from the knowledge database (optional, degrades gracefully)
    try:
        import sys as _sys
        _litdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lit_mining')
        if _litdir not in _sys.path:
            _sys.path.insert(0, _litdir)
        if os.path.exists(os.path.join(_litdir, 'knowledge.db')):
            import literature_lookup as _lit
            _seen, _ev = set(), []
            for _, row in imp_df.head(20).iterrows():
                ont = str(row.get('Ontology', '')).strip()
                if not ont or ont in ('nan', '') or ont in _seen:
                    continue
                _seen.add(ont)
                info = _lit.lookup_lipid(ont, min_papers=2, top_n=3)
                if info['associations']:
                    assoc = "; ".join(
                        f"{a['disease']} ({a['consensus']}, {a['n_papers']})"
                        for a in info['associations'])
                    _ev.append(f"| {ont} | {info['total_papers']} | {assoc} |")
            if _ev:
                lines.append(f"## Literature Evidence (Knowledge Database)")
                lines.append(f"")
                lines.append(f"Disease associations for the biomarker lipid classes, mined from PubMed (2021–2026).  ")
                lines.append(f"")
                lines.append(f"| Lipid class | Papers | Top disease associations (direction, # papers) |")
                lines.append(f"|---|---|---|")
                lines.extend(_ev)
                lines.append(f"")
    except Exception:
        pass

    # Pathway enrichment
    lines.append(f"## Pathway Enrichment")
    lines.append(f"")
    for treatment in treatments:
        pw_file = os.path.join(output_dir, f'pathway_summary_{treatment}_vs_DMSO.csv')
        if os.path.exists(pw_file):
            pw_df = pd.read_csv(pw_file)
            lines.append(f"### {treatment} vs DMSO")
            lines.append(f"")
            has_effect = 'Median_absLog2FC' in pw_df.columns
            has_tiers = 'Tier1_Hits' in pw_df.columns
            if has_effect and has_tiers:
                lines.append(f"| Pathway | Hits (T1/T2/T3) | p-value | Dir | Med \|FC\| | Max \|FC\| | Mechanisms |")
                lines.append(f"|---|---|---|---|---|---|---|")
                for _, row in pw_df.iterrows():
                    p = f"{row['Best_pvalue']:.5f}"
                    t1 = int(row.get('Tier1_Hits', 0))
                    t2 = int(row.get('Tier2_Hits', 0))
                    t3 = int(row.get('Tier3_Hits', 0))
                    med_fc = f"{row['Median_absLog2FC']:.2f}"
                    max_fc = f"{row['Max_absLog2FC']:.2f}"
                    lines.append(f"| {row['Pathway']} | {row['Total_Hits']} ({t1}/{t2}/{t3}) | {p} | {row['Direction']} | {med_fc} | {max_fc} | {row['Mechanisms']} |")
            else:
                lines.append(f"| Pathway | Hits | p-value | Direction | Mechanisms |")
                lines.append(f"|---|---|---|---|---|")
                for _, row in pw_df.iterrows():
                    p = f"{row['Best_pvalue']:.5f}"
                    lines.append(f"| {row['Pathway']} | {row['Total_Hits']} | {p} | {row['Direction']} | {row['Mechanisms']} |")
            lines.append(f"")

    # Mechanism interpretation
    mech_file = os.path.join(output_dir, 'mechanism_interpretation.csv')
    lines.append(f"## Mechanism Interpretation")
    lines.append(f"")
    if os.path.exists(mech_file):
        mech_df = pd.read_csv(mech_file)
        if len(mech_df) > 0:
            lines.append(f"| Treatment | Mechanism | Rule | Evidence |")
            lines.append(f"|---|---|---|---|")
            for _, row in mech_df.iterrows():
                evidence = str(row.get('Evidence', ''))[:80]
                lines.append(f"| {row['Treatment']} | {row['Mechanism']} | {row['Rule']} | {evidence} |")
        else:
            lines.append(f"No mechanisms met the strict evidence threshold (enrichment p < 0.1, min 3 hits, strict direction match).")
    else:
        lines.append(f"No mechanisms met the strict evidence threshold.")
    lines.append(f"")

    # Generated files
    lines.append(f"## Generated Files")
    lines.append(f"")
    for f in sorted(os.listdir(output_dir)):
        if f.endswith(('.png', '.csv')):
            lines.append(f"- `{f}`")
    lines.append(f"")

    report_path = os.path.join(output_dir, 'REPORT.md')
    with open(report_path, 'w') as fh:
        fh.write('\n'.join(lines))
    print(f"Report saved to {report_path}")
    return report_path


def analyze_file(input_file, output_dir=None, dataset_label=None):
    """
    Single-command entry point: upload a file, get a complete analysis.

    Usage:
        analyze_file("data/my_dataset.csv")
        analyze_file("data/my_dataset.xlsx")
    """
    if not os.path.exists(input_file):
        print(f"ERROR: File not found: {input_file}")
        return None

    # Handle Excel files
    csv_path = input_file
    if input_file.endswith(('.xlsx', '.xls')):
        print(f"Converting Excel file to CSV...")
        df_xl = pd.read_excel(input_file, header=None)
        csv_path = input_file.rsplit('.', 1)[0] + '_converted.csv'
        df_xl.to_csv(csv_path, index=False, header=False)
        print(f"  Saved as {csv_path}")

    if dataset_label is None:
        dataset_label = os.path.basename(input_file).rsplit('.', 1)[0]
    if output_dir is None:
        output_dir = f"results_{dataset_label}"

    t_start = time.time()

    result = run_analysis(csv_path, output_dir, dataset_label=dataset_label)
    if result is None:
        return None

    runtime = time.time() - t_start

    summary = build_analysis_summary(result, output_dir)
    summary['metadata']['runtime_seconds'] = round(runtime, 1)

    with open(os.path.join(output_dir, 'analysis_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2, cls=NumpyEncoder)

    report_path = generate_report(result, output_dir)

    print(f"\n{'='*60}")
    print(f"  ANALYSIS COMPLETE: {dataset_label}")
    print(f"  Results: {output_dir}/")
    print(f"  Report:  {report_path}")
    print(f"  Runtime: {runtime:.1f}s")
    print(f"{'='*60}")

    return summary


# ── Dataset configurations ──
DATASETS = [
    ('data/Bac_n_1.csv', 'results_Bac_neg', 'Bac_neg'),
    ('data/Bac_p_1.csv', 'results_Bac_pos', 'Bac_pos'),
    ('data/MSer_n_1.csv', 'results_MSer_neg', 'MSer_neg'),
    ('data/MSer_p_1.csv', 'results_MSer_pos', 'MSer_pos'),
    ('data/Intes_n_1.csv', 'results_Intes_neg', 'Intes_neg'),
    ('data/Intes_p_1.csv', 'results_Intes_pos', 'Intes_pos'),
    ('data/250510 ST neg.csv', 'results_ST_neg', 'ST_neg'),
    ('data/250510 ST pos.csv', 'results_ST_pos', 'ST_pos'),
    ('data/N_G1_Area_1_2025_10_28_22_53_53.csv', 'results_G1_neg', 'G1_neg'),
    ('data/P_G1_Area_1_2025_10_28_22_49_28.csv', 'results_G1_pos', 'G1_pos'),
]

if __name__ == '__main__':
    import sys

    if len(sys.argv) > 1:
        # Single-file mode: python lipidomics_ml_pipeline.py <file>
        input_file = sys.argv[1]
        out_dir = sys.argv[2] if len(sys.argv) > 2 else None
        analyze_file(input_file, output_dir=out_dir)
    else:
        # Batch mode: run all configured datasets
        all_results = []
        for file_path, output_dir, label in DATASETS:
            if not os.path.exists(file_path):
                print(f"Skipping {file_path} — file not found.")
                continue
            result = run_analysis(file_path, output_dir, dataset_label=label)
            if result is not None:
                all_results.append(result)
                generate_report(result, output_dir)

        if all_results:
            generate_cross_dataset_report(all_results)
