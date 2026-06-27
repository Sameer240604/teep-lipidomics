"""
Build lipid_knowledge.db from curated biological knowledge.

Sources:
  - Project-verified ontology mappings (133 entries, manually validated)
  - LIPID MAPS classification system (lipid class hierarchy)
  - KEGG pathway annotations (pathway assignments)

Run once to create the database. The analysis pipeline then uses SQLite
lookups instead of hardcoded Python dictionaries.
"""
import sqlite3
import csv
import os

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lipid_knowledge.db')

SCHEMA = """
CREATE TABLE IF NOT EXISTS ontology_mapping (
    ontology        TEXT PRIMARY KEY,
    superclass      TEXT NOT NULL,
    lipid_class     TEXT,
    pathway         TEXT,
    mechanism       TEXT,
    biological_role TEXT,
    source_database TEXT NOT NULL,
    source_reference TEXT,
    confidence      TEXT NOT NULL DEFAULT 'Verified',
    notes           TEXT
);
"""

# Curated mappings — every entry verified against the project's 10 datasets,
# LIPID MAPS classification (https://www.lipidmaps.org/databases/lmsd/overview),
# and KEGG pathway maps (map00600, map00564, map00561, map00071, map00100, map00120).

ENTRIES = [
    # --- Ceramides (LIPID MAPS: SP02, KEGG: map00600 Sphingolipid metabolism) ---
    ('Cer_NS',    'Ceramides', 'N-acyl sphingosine',           'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Pro-apoptotic second messenger', 'LIPID MAPS', 'SP0201', 'Verified', None),
    ('Cer_NDS',   'Ceramides', 'N-acyl dihydrosphingosine',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Pro-apoptotic second messenger', 'LIPID MAPS', 'SP0202', 'Verified', None),
    ('Cer_NP',    'Ceramides', 'N-acyl phytosphingosine',      'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Structural ceramide',           'LIPID MAPS', 'SP0203', 'Verified', None),
    ('Cer_AP',    'Ceramides', 'N-acyl 4-hydroxysphinganine',  'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Alpha-hydroxy ceramide',        'LIPID MAPS', 'SP02',   'Verified', None),
    ('Cer_AS',    'Ceramides', 'N-acyl sphingosine (alpha-OH)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Alpha-hydroxy ceramide',       'LIPID MAPS', 'SP02',   'Verified', None),
    ('Cer_ADS',   'Ceramides', 'N-acyl dihydrosphingosine (alpha-OH)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Alpha-hydroxy ceramide', 'LIPID MAPS', 'SP02', 'Verified', None),
    ('Cer_BS',    'Ceramides', 'N-acyl sphingosine (beta-OH)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Beta-hydroxy ceramide',         'LIPID MAPS', 'SP02',   'Verified', None),
    ('Cer_BDS',   'Ceramides', 'N-acyl dihydrosphingosine (beta-OH)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Beta-hydroxy ceramide',  'LIPID MAPS', 'SP02',  'Verified', None),
    ('Cer_HS',    'Ceramides', 'Hydroxy sphingosine ceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Hydroxy ceramide',              'LIPID MAPS', 'SP02',   'Verified', None),
    ('Cer_HDS',   'Ceramides', 'Hydroxy dihydrosphingosine ceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Hydroxy ceramide',       'LIPID MAPS', 'SP02',  'Verified', None),
    ('Cer_EOS',   'Ceramides', 'Esterified omega-hydroxy sphingosine', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Skin barrier ceramide', 'LIPID MAPS', 'SP02',  'Verified', None),
    ('Cer_EODS',  'Ceramides', 'Esterified omega-hydroxy dihydrosphingosine', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Skin barrier ceramide', 'LIPID MAPS', 'SP02', 'Verified', None),
    ('Cer_EBDS',  'Ceramides', 'Esterified omega-hydroxy beta-dihydrosphingosine', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Skin barrier ceramide', 'LIPID MAPS', 'SP02', 'Verified', None),
    ('CerP',      'Ceramides', 'Ceramide phosphate',           'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Signaling ceramide',            'LIPID MAPS', 'SP02',   'Verified', None),
    ('HexCer_NS', 'Ceramides', 'Glucosylceramide',             'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid precursor',   'LIPID MAPS', 'SP0501', 'Verified', None),
    ('HexCer_NDS','Ceramides', 'Glucosyl-dihydroceramide',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid precursor',   'LIPID MAPS', 'SP0501', 'Verified', None),
    ('HexCer_AP', 'Ceramides', 'Hexosyl-phytosphingoceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',             'LIPID MAPS', 'SP0501', 'Verified', None),
    ('HexCer_HS', 'Ceramides', 'Hexosyl-hydroxy ceramide',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',             'LIPID MAPS', 'SP0501', 'Verified', None),
    ('HexCer_HDS','Ceramides', 'Hexosyl-hydroxy dihydroceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',          'LIPID MAPS', 'SP0501', 'Verified', None),
    ('HexCer_EOS','Ceramides', 'Hexosyl-EOS ceramide',         'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',             'LIPID MAPS', 'SP0501', 'Verified', None),
    ('Hex2Cer',   'Ceramides', 'Dihexosylceramide (lactosylceramide)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',     'LIPID MAPS', 'SP0502', 'Verified', None),
    ('Hex3Cer',   'Ceramides', 'Trihexosylceramide',           'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',             'LIPID MAPS', 'SP0502', 'Verified', None),
    ('AHexCer',   'Ceramides', 'Acidic hexosylceramide',       'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Glycosphingolipid',             'LIPID MAPS', 'SP05',   'Verified', None),
    ('AHexBRS',   'Ceramides', 'Acidic hexosyl-brassicasterol ester', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sterol glycoside',      'LIPID MAPS', 'SP05',   'Verified', None),
    ('AHexCAS',   'Ceramides', 'Acidic hexosyl-campesterol ester', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sterol glycoside',          'LIPID MAPS', 'SP05',   'Verified', None),
    ('AHexCS',    'Ceramides', 'Acidic hexosyl-cholesterol ester', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sterol glycoside',           'LIPID MAPS', 'SP05',   'Verified', None),
    ('AHexSIS',   'Ceramides', 'Acidic hexosyl-sitosterol ester', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sterol glycoside',           'LIPID MAPS', 'SP05',   'Verified', None),
    ('PI_Cer',    'Ceramides', 'Phosphoinositol ceramide',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Inositol sphingolipid',          'LIPID MAPS', 'SP03',   'Verified', None),
    ('PE_Cer',    'Ceramides', 'Phosphoethanolamine ceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Phosphosphingolipid',            'LIPID MAPS', 'SP03',   'Verified', None),

    # --- Sphingomyelins (LIPID MAPS: SP03, KEGG: map00600) ---
    ('SM',        'Sphingomyelins', 'Sphingomyelin',           'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Major membrane sphingolipid; sphingomyelinase substrate', 'LIPID MAPS', 'SP0301', 'Verified', None),
    ('ASM',       'Sphingomyelins', 'Acidic sphingomyelin',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Acid sphingomyelinase substrate', 'LIPID MAPS', 'SP0301', 'Verified', None),

    # --- Sphingoid bases (LIPID MAPS: SP01, KEGG: map00600) ---
    ('Sph',       'Sphingoid bases', 'Sphingosine',            'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Ceramidase product; pro-apoptotic',  'LIPID MAPS', 'SP0101', 'Verified', None),
    ('DHSph',     'Sphingoid bases', 'Dihydrosphingosine',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sphingolipid biosynthesis intermediate', 'LIPID MAPS', 'SP0102', 'Verified', None),
    ('PhytoSph',  'Sphingoid bases', 'Phytosphingosine',       'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Plant/fungal sphingoid base',         'LIPID MAPS', 'SP0103', 'Verified', None),
    ('DEGSE',     'Sphingoid bases', 'Dehydrosphingosine ester', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sphingoid base ester',              'LIPID MAPS', 'SP01',   'Verified', None),

    # --- Glycerophospholipids (LIPID MAPS: GP, KEGG: map00564) ---
    ('PC',        'Glycerophospholipids', 'Phosphatidylcholine',      'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Major membrane phospholipid',       'KEGG', 'C00157', 'Verified', None),
    ('PE',        'Glycerophospholipids', 'Phosphatidylethanolamine', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Membrane phospholipid; ferroptosis substrate', 'KEGG', 'C00350', 'Verified', None),
    ('PS',        'Glycerophospholipids', 'Phosphatidylserine',       'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Apoptosis marker when externalized', 'KEGG', 'C02737', 'Verified', None),
    ('PA',        'Glycerophospholipids', 'Phosphatidic acid',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Signaling lipid; biosynthesis precursor', 'KEGG', 'C00416', 'Verified', None),
    ('PG',        'Glycerophospholipids', 'Phosphatidylglycerol',     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Cardiolipin precursor; bacterial membranes', 'KEGG', 'C00344', 'Verified', None),
    ('PI',        'Glycerophospholipids', 'Phosphatidylinositol',     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PI signaling pathway substrate',     'KEGG', 'C01194', 'Verified', None),
    ('BMP',       'Glycerophospholipids', 'Bis(monoacylglycero)phosphate', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Lysosomal lipid',              'LIPID MAPS', 'GP0410', 'Verified', None),
    ('HBMP',      'Glycerophospholipids', 'Hemibismonoacylglycerophosphate', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'BMP variant',                'LIPID MAPS', 'GP04',   'Verified', None),
    ('EtherPC',   'Glycerophospholipids', 'Ether-linked PC (plasmalogen)', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Antioxidant membrane lipid',   'LIPID MAPS', 'GP01',   'Verified', None),
    ('EtherPE',   'Glycerophospholipids', 'Ether-linked PE (plasmalogen)', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Antioxidant membrane lipid',   'LIPID MAPS', 'GP02',   'Verified', None),
    ('EtherPG',   'Glycerophospholipids', 'Ether-linked PG',          'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Ether phospholipid',                'LIPID MAPS', 'GP04',   'Verified', None),
    ('EtherPI',   'Glycerophospholipids', 'Ether-linked PI',          'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Ether phospholipid',                'LIPID MAPS', 'GP06',   'Verified', None),
    ('EtherPS',   'Glycerophospholipids', 'Ether-linked PS',          'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Ether phospholipid',                'LIPID MAPS', 'GP03',   'Verified', None),
    ('EtherDGDG', 'Glycerophospholipids', 'Ether-linked DGDG',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Glycolipid variant',                'LIPID MAPS', 'GL05',   'Verified', None),
    ('EtherMGDG', 'Glycerophospholipids', 'Ether-linked MGDG',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Glycolipid variant',                'LIPID MAPS', 'GL05',   'Verified', None),
    ('EtherSMGDG','Glycerophospholipids', 'Ether-linked SMGDG',       'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Sulfo-glycolipid variant',           'LIPID MAPS', 'GL05',   'Verified', None),
    ('DGDG',      'Glycerophospholipids', 'Digalactosyldiacylglycerol', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Plant/bacterial glycolipid',       'LIPID MAPS', 'GL0502', 'Verified', None),
    ('MGDG',      'Glycerophospholipids', 'Monogalactosyldiacylglycerol', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Plant/bacterial glycolipid',     'LIPID MAPS', 'GL0501', 'Verified', None),
    ('SMGDG',     'Glycerophospholipids', 'Sulfoquinovosyldiacylglycerol', 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Sulfo-glycolipid',              'LIPID MAPS', 'GL05',   'Verified', None),
    ('DMPE',      'Glycerophospholipids', 'Dimethyl-PE',               'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PE methylation intermediate',       'LIPID MAPS', 'GP02',   'Verified', None),
    ('MMPE',      'Glycerophospholipids', 'Monomethyl-PE',             'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PE methylation intermediate',       'LIPID MAPS', 'GP02',   'Verified', None),
    ('PEtOH',     'Glycerophospholipids', 'Phosphatidylethanol',       'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLD product; ethanol biomarker',    'LIPID MAPS', 'GP',     'Verified', None),
    ('PMeOH',     'Glycerophospholipids', 'Phosphatidylmethanol',      'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLD product',                       'LIPID MAPS', 'GP',     'Verified', None),
    ('LNAPE',     'Glycerophospholipids', 'N-acyl PE',                 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Endocannabinoid precursor',          'LIPID MAPS', 'GP02',   'Verified', None),
    ('LNAPS',     'Glycerophospholipids', 'N-acyl PS',                 'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'N-acyl phospholipid',                'LIPID MAPS', 'GP03',   'Verified', None),

    # --- Lysophospholipids (LIPID MAPS: GP, KEGG: map00564) ---
    ('LPC',       'Lysophospholipids', 'Lyso-PC',                     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLA2 product; inflammatory mediator', 'KEGG', 'C04230', 'Verified', None),
    ('LPE',       'Lysophospholipids', 'Lyso-PE',                     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLA2 product',                        'KEGG', 'C04438', 'Verified', None),
    ('LPG',       'Lysophospholipids', 'Lyso-PG',                     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLA2 product',                        'LIPID MAPS', 'GP04',   'Verified', None),
    ('LPI',       'Lysophospholipids', 'Lyso-PI',                     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLA2 product; GPR55 ligand',           'LIPID MAPS', 'GP06',   'Verified', None),
    ('LPS',       'Lysophospholipids', 'Lyso-PS',                     'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'PLA2 product; phagocytosis signal',    'LIPID MAPS', 'GP03',   'Verified', None),
    ('LPA',       'Lysophospholipids', 'Lysophosphatidic acid',       'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Potent signaling lipid; GPCR ligand',  'KEGG', 'C00681', 'Verified', None),
    ('EtherLPC',  'Lysophospholipids', 'Ether-linked lyso-PC',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Plasmalogen degradation product',      'LIPID MAPS', 'GP01',   'Verified', None),
    ('EtherLPE',  'Lysophospholipids', 'Ether-linked lyso-PE',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Plasmalogen degradation product',      'LIPID MAPS', 'GP02',   'Verified', None),
    ('EtherLPG',  'Lysophospholipids', 'Ether-linked lyso-PG',        'Glycerophospholipid metabolism', 'Membrane remodeling, Apoptosis', 'Ether lysophospholipid',               'LIPID MAPS', 'GP04',   'Verified', None),

    # --- Oxidized phospholipids (LIPID MAPS: GP, oxidized species) ---
    ('OxPC',      'Oxidized phospholipids', 'Oxidized PC',            'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'ROS-damaged membrane lipid',           'LIPID MAPS', 'GP01',   'Verified', None),
    ('OxPE',      'Oxidized phospholipids', 'Oxidized PE',            'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'Ferroptosis execution signal (PUFA-PE-OOH)', 'LIPID MAPS', 'GP02', 'Verified', 'Key ferroptosis marker'),
    ('OxPG',      'Oxidized phospholipids', 'Oxidized PG',            'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'ROS-damaged membrane lipid',           'LIPID MAPS', 'GP04',   'Verified', None),
    ('OxPI',      'Oxidized phospholipids', 'Oxidized PI',            'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'ROS-damaged membrane lipid',           'LIPID MAPS', 'GP06',   'Verified', None),
    ('OxPS',      'Oxidized phospholipids', 'Oxidized PS',            'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'ROS-damaged membrane lipid',           'LIPID MAPS', 'GP03',   'Verified', None),
    ('EtherOxPC', 'Oxidized phospholipids', 'Oxidized ether-PC',      'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'Oxidized plasmalogen',                 'LIPID MAPS', 'GP01',   'Verified', None),
    ('EtherOxPE', 'Oxidized phospholipids', 'Oxidized ether-PE',      'Lipid peroxidation', 'Ferroptosis, Oxidative stress', 'Oxidized plasmalogen',                 'LIPID MAPS', 'GP02',   'Verified', None),

    # --- Glycerolipids (LIPID MAPS: GL, KEGG: map00561) ---
    ('TG',        'Glycerolipids', 'Triacylglycerol',                'Glycerolipid metabolism', 'Membrane remodeling', 'Energy storage lipid',                      'KEGG', 'C00422', 'Verified', None),
    ('DG',        'Glycerolipids', 'Diacylglycerol',                 'Glycerolipid metabolism', 'Membrane remodeling', 'Signaling lipid; PKC activator',            'KEGG', 'C00165', 'Verified', None),
    ('MG',        'Glycerolipids', 'Monoacylglycerol',               'Glycerolipid metabolism', 'Membrane remodeling', 'Lipase product; endocannabinoid (2-AG)',    'KEGG', 'C01885', 'Verified', None),
    ('EtherTG',   'Glycerolipids', 'Ether-linked TG',                'Glycerolipid metabolism', 'Membrane remodeling', 'Ether glycerolipid',                        'LIPID MAPS', 'GL03',   'Verified', None),
    ('EtherDG',   'Glycerolipids', 'Ether-linked DG',                'Glycerolipid metabolism', 'Membrane remodeling', 'Ether glycerolipid',                        'LIPID MAPS', 'GL02',   'Verified', None),
    ('OxTG',      'Glycerolipids', 'Oxidized TG',                    'Glycerolipid metabolism', 'Membrane remodeling', 'Oxidized storage lipid',                    'LIPID MAPS', 'GL03',   'Verified', None),
    ('TG_EST',    'Glycerolipids', 'TG ester',                       'Glycerolipid metabolism', 'Membrane remodeling', 'Esterified TG variant',                     'LIPID MAPS', 'GL03',   'Verified', None),
    ('DGMG',      'Glycerolipids', 'Diacylglyceryl-glucoside',       'Glycerolipid metabolism', 'Membrane remodeling', 'Glycolipid',                                'LIPID MAPS', 'GL05',   'Verified', None),
    ('MGMG',      'Glycerolipids', 'Monoacylglyceryl-glucoside',     'Glycerolipid metabolism', 'Membrane remodeling', 'Glycolipid',                                'LIPID MAPS', 'GL05',   'Verified', None),
    ('ADGGA',     'Glycerolipids', 'Acyl-diacylglyceryl-glucuronide', 'Glycerolipid metabolism', 'Membrane remodeling', 'Acidic glycerolipid',                      'LIPID MAPS', 'GL05',   'Verified', None),

    # --- Fatty acids (LIPID MAPS: FA, KEGG: map00071) ---
    ('FA',        'Fatty acids', 'Fatty acid',                       'Fatty acid metabolism', 'Oxidative stress', 'Free fatty acid; beta-oxidation substrate',       'KEGG', 'C00162', 'Verified', None),
    ('OxFA',      'Fatty acids', 'Oxidized fatty acid',              'Fatty acid metabolism', 'Oxidative stress', 'ROS product; eicosanoid-like',                    'LIPID MAPS', 'FA01',   'Verified', None),
    ('FAHFA',     'Fatty acids', 'Fatty acid ester of hydroxyl FA',  'Fatty acid metabolism', 'Oxidative stress', 'Anti-inflammatory lipokine',                      'LIPID MAPS', 'FA07',   'Verified', None),
    ('CAR',       'Fatty acids', 'Acylcarnitine',                    'Fatty acid metabolism', 'Oxidative stress', 'FA transport into mitochondria for beta-oxidation', 'KEGG', 'C02571', 'Verified', None),

    # --- Cardiolipins (LIPID MAPS: GP12, KEGG: map00564) ---
    ('CL',        'Cardiolipins', 'Cardiolipin',                     'Mitochondrial lipid metabolism', 'Mitochondrial dysfunction, Apoptosis', 'Inner mitochondrial membrane; cytochrome c anchor', 'KEGG', 'C05980', 'Verified', None),
    ('MLCL',      'Cardiolipins', 'Monolysocardiolipin',             'Mitochondrial lipid metabolism', 'Mitochondrial dysfunction, Apoptosis', 'CL remodeling intermediate (tafazzin substrate)', 'LIPID MAPS', 'GP12', 'Verified', 'Barth syndrome marker'),
    ('DLCL',      'Cardiolipins', 'Dilysocardiolipin',               'Mitochondrial lipid metabolism', 'Mitochondrial dysfunction, Apoptosis', 'CL degradation product',                         'LIPID MAPS', 'GP12', 'Verified', None),

    # --- N-acyl amides (LIPID MAPS: FA08) ---
    ('NAGly',     'N-acyl amides', 'N-acyl glycine',                 'Endocannabinoid / signaling', 'Signaling', 'Endocannabinoid-like signaling lipid',              'LIPID MAPS', 'FA0802', 'Verified', None),
    ('NAGlySer',  'N-acyl amides', 'N-acyl glycine serine',          'Endocannabinoid / signaling', 'Signaling', 'Signaling lipid',                                   'LIPID MAPS', 'FA08',   'Verified', None),
    ('NAOrn',     'N-acyl amides', 'N-acyl ornithine',               'Endocannabinoid / signaling', 'Signaling', 'Signaling lipid',                                   'LIPID MAPS', 'FA08',   'Verified', None),
    ('NATau',     'N-acyl amides', 'N-acyl taurine',                 'Endocannabinoid / signaling', 'Signaling', 'TRPV1/TRPV4 activator',                             'LIPID MAPS', 'FA0803', 'Verified', None),
    ('NAE',       'N-acyl amides', 'N-acyl ethanolamine',            'Endocannabinoid / signaling', 'Signaling', 'Endocannabinoid (incl. AEA/anandamide)',             'LIPID MAPS', 'FA0804', 'Verified', None),
    ('GPNAE',     'N-acyl amides', 'Glycerophospho-NAE',             'Endocannabinoid / signaling', 'Signaling', 'NAE biosynthesis intermediate',                     'LIPID MAPS', 'FA08',   'Verified', None),
    ('VAE',       'N-acyl amides', 'Vitamin A ester (retinyl ester)', 'Endocannabinoid / signaling', 'Signaling', 'Retinoid signaling',                               'LIPID MAPS', 'PR01',   'Verified', None),

    # --- Sterols and bile acids (LIPID MAPS: ST, KEGG: map00100/map00120) ---
    ('ST',        'Sterols', 'Sterol',                               'Sterol / bile acid metabolism', 'Membrane remodeling', 'Membrane structural component',         'KEGG', 'C00370', 'Verified', None),
    ('CE',        'Sterols', 'Cholesterol ester',                    'Sterol / bile acid metabolism', 'Membrane remodeling', 'Cholesterol storage/transport form',     'KEGG', 'C02530', 'Verified', None),
    ('BRSE',      'Sterols', 'Brassicasterol ester',                 'Sterol / bile acid metabolism', 'Membrane remodeling', 'Plant sterol ester',                     'LIPID MAPS', 'ST01',   'Verified', None),
    ('CASE',      'Sterols', 'Campesterol ester',                    'Sterol / bile acid metabolism', 'Membrane remodeling', 'Plant sterol ester',                     'LIPID MAPS', 'ST01',   'Verified', None),
    ('STSE',      'Sterols', 'Stigmasterol ester',                   'Sterol / bile acid metabolism', 'Membrane remodeling', 'Plant sterol ester',                     'LIPID MAPS', 'ST01',   'Verified', None),
    ('SISE',      'Sterols', 'Sitosterol ester',                     'Sterol / bile acid metabolism', 'Membrane remodeling', 'Plant sterol ester',                     'LIPID MAPS', 'ST01',   'Verified', None),
    ('EGSE',      'Sterols', 'Ergosterol ester',                     'Sterol / bile acid metabolism', 'Membrane remodeling', 'Fungal sterol ester',                    'LIPID MAPS', 'ST01',   'Verified', None),
    ('DSMSE',     'Sterols', 'Desmosterol ester',                    'Sterol / bile acid metabolism', 'Membrane remodeling', 'Cholesterol biosynthesis intermediate',  'LIPID MAPS', 'ST01',   'Verified', None),
    ('BileAcid',  'Sterols', 'Bile acid',                            'Sterol / bile acid metabolism', 'Membrane remodeling', 'Cholesterol catabolite; FXR ligand',     'KEGG', 'C00695', 'Verified', None),
    ('BASulfate', 'Sterols', 'Bile acid sulfate',                    'Sterol / bile acid metabolism', 'Membrane remodeling', 'Sulfated bile acid conjugate',            'LIPID MAPS', 'ST04',   'Verified', None),
    ('Vitamin_D', 'Sterols', 'Vitamin D metabolite',                 'Sterol / bile acid metabolism', 'Membrane remodeling', 'Secosteroid hormone',                    'KEGG', 'C05443', 'Verified', None),
    ('CoQ',       'Sterols', 'Coenzyme Q (ubiquinone)',              'Sterol / bile acid metabolism', 'Membrane remodeling', 'Mitochondrial electron carrier; antioxidant', 'KEGG', 'C00399', 'Verified', 'Also relevant to ferroptosis defense'),
    ('DCAE',      'Sterols', 'Deoxycholic acid ester',               'Sterol / bile acid metabolism', 'Membrane remodeling', 'Secondary bile acid conjugate',          'LIPID MAPS', 'ST04',   'Verified', None),
    ('GDCAE',     'Sterols', 'Glycodeoxycholic acid ester',          'Sterol / bile acid metabolism', 'Membrane remodeling', 'Glycine-conjugated bile acid',           'LIPID MAPS', 'ST04',   'Verified', None),
    ('GLCAE',     'Sterols', 'Glycolithocholic acid ester',          'Sterol / bile acid metabolism', 'Membrane remodeling', 'Glycine-conjugated bile acid',           'LIPID MAPS', 'ST04',   'Verified', None),
    ('KDCAE',     'Sterols', 'Ketodeoxycholic acid ester',           'Sterol / bile acid metabolism', 'Membrane remodeling', 'Oxidized bile acid',                     'LIPID MAPS', 'ST04',   'Verified', None),
    ('KLCAE',     'Sterols', 'Ketolithocholic acid ester',           'Sterol / bile acid metabolism', 'Membrane remodeling', 'Oxidized bile acid',                     'LIPID MAPS', 'ST04',   'Verified', None),
    ('LCAE',      'Sterols', 'Lithocholic acid ester',               'Sterol / bile acid metabolism', 'Membrane remodeling', 'Secondary bile acid',                    'LIPID MAPS', 'ST04',   'Verified', None),
    ('TDCAE',     'Sterols', 'Taurodeoxycholic acid ester',          'Sterol / bile acid metabolism', 'Membrane remodeling', 'Taurine-conjugated bile acid',           'LIPID MAPS', 'ST04',   'Verified', None),
    ('TLCAE',     'Sterols', 'Taurolithocholic acid ester',          'Sterol / bile acid metabolism', 'Membrane remodeling', 'Taurine-conjugated bile acid',           'LIPID MAPS', 'ST04',   'Verified', None),

    # --- Glyco/Sulfo/Gangliosides (LIPID MAPS: SP06, KEGG: map00600) ---
    ('SHexCer',   'Glyco/Sulfo/Gangliosides', 'Sulfatide (sulfohexosylceramide)', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Myelin component; immune modulator', 'LIPID MAPS', 'SP0602', 'Verified', None),
    ('SL',        'Glyco/Sulfo/Gangliosides', 'Sulfonolipid',        'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Bacterial sphingolipid analogue',   'LIPID MAPS', 'SP06',   'Verified', None),
    ('SHex',      'Glyco/Sulfo/Gangliosides', 'Sulfohexose',         'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sulfated glycolipid',               'LIPID MAPS', 'SP06',   'Verified', None),
    ('SSulfate',  'Glyco/Sulfo/Gangliosides', 'Sterol sulfate',      'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Sulfated lipid',                    'LIPID MAPS', 'SP06',   'Verified', None),
    ('MIPC',      'Glyco/Sulfo/Gangliosides', 'Mannosyl-inositol phosphoceramide', 'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Yeast sphingolipid',  'LIPID MAPS', 'SP06',   'Verified', None),
    ('GM3',       'Glyco/Sulfo/Gangliosides', 'Ganglioside GM3',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Simplest ganglioside; insulin signaling modulator', 'KEGG', 'C04730', 'Verified', None),
    ('NGcGM3',    'Glyco/Sulfo/Gangliosides', 'N-glycolyl GM3',      'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Non-human ganglioside variant',     'LIPID MAPS', 'SP06',   'Verified', None),
    ('GD1a',      'Glyco/Sulfo/Gangliosides', 'Ganglioside GD1a',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Major brain ganglioside',            'KEGG', 'C04927', 'Verified', None),
    ('GD1b',      'Glyco/Sulfo/Gangliosides', 'Ganglioside GD1b',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Brain ganglioside',                  'LIPID MAPS', 'SP0601', 'Verified', None),
    ('GD2',       'Glyco/Sulfo/Gangliosides', 'Ganglioside GD2',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Tumor-associated ganglioside',       'LIPID MAPS', 'SP0601', 'Verified', None),
    ('GD3',       'Glyco/Sulfo/Gangliosides', 'Ganglioside GD3',     'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Pro-apoptotic ganglioside',           'LIPID MAPS', 'SP0601', 'Verified', None),
    ('GQ1b',      'Glyco/Sulfo/Gangliosides', 'Ganglioside GQ1b',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Complex ganglioside',                'LIPID MAPS', 'SP0601', 'Verified', None),
    ('GT1b',      'Glyco/Sulfo/Gangliosides', 'Ganglioside GT1b',    'Sphingolipid metabolism', 'Apoptosis, Membrane remodeling', 'Major brain ganglioside',             'LIPID MAPS', 'SP0601', 'Verified', None),
]


def build_database():
    if os.path.exists(DB_PATH):
        os.remove(DB_PATH)

    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    cur.execute(SCHEMA)

    cur.executemany(
        """INSERT INTO ontology_mapping
           (ontology, superclass, lipid_class, pathway, mechanism, biological_role,
            source_database, source_reference, confidence, notes)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)""",
        ENTRIES
    )

    conn.commit()

    # Summary
    cur.execute("SELECT COUNT(*) FROM ontology_mapping")
    total = cur.fetchone()[0]
    cur.execute("SELECT COUNT(*) FROM ontology_mapping WHERE pathway IS NOT NULL")
    mapped = cur.fetchone()[0]
    cur.execute("SELECT COUNT(DISTINCT superclass) FROM ontology_mapping")
    n_sc = cur.fetchone()[0]
    cur.execute("SELECT COUNT(DISTINCT pathway) FROM ontology_mapping WHERE pathway IS NOT NULL")
    n_pw = cur.fetchone()[0]

    print(f"Database built: {DB_PATH}")
    print(f"  Total entries: {total}")
    print(f"  Mapped to pathways: {mapped}")
    print(f"  Unique superclasses: {n_sc}")
    print(f"  Unique pathways: {n_pw}")

    # Export summary CSV
    cur.execute("SELECT superclass, COUNT(*) as count, GROUP_CONCAT(DISTINCT pathway) as pathways, GROUP_CONCAT(DISTINCT source_database) as sources FROM ontology_mapping GROUP BY superclass ORDER BY count DESC")
    rows = cur.fetchall()

    summary_path = os.path.join(os.path.dirname(DB_PATH), 'database_summary.csv')
    with open(summary_path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['Superclass', 'Ontology_Count', 'Pathways', 'Source_Databases'])
        for row in rows:
            w.writerow(row)

    # Source distribution
    cur.execute("SELECT source_database, COUNT(*) FROM ontology_mapping GROUP BY source_database")
    for src, cnt in cur.fetchall():
        print(f"  Source {src}: {cnt} entries")

    conn.close()
    print(f"  Summary: {summary_path}")


if __name__ == '__main__':
    build_database()
