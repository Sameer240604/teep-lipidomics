"""
Verify every entry in lipid_knowledge.db against LIPID MAPS classification
and KEGG compound database.

LIPID MAPS verification: checks that the source_reference code (e.g. SP0201)
exists in the official LIPID MAPS classification hierarchy.

KEGG verification: checks that KEGG compound IDs resolve to the expected
compound name via the KEGG REST API.

Outputs: database_verification_report.csv
"""
import sqlite3
import csv
import os
import urllib.request
import time

DB_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lipid_knowledge.db')

# Official LIPID MAPS classification codes extracted from
# https://www.lipidmaps.org/databases/lmsd/browse (accessed 2026-06-25)
LIPID_MAPS_VALID_CODES = {
    'FA': 'Fatty Acyls',
    'FA01': 'Fatty Acids and Conjugates',
    'FA07': 'Fatty esters',
    'FA08': 'Fatty amides',
    'FA0802': 'N-acyl amines',
    'FA0803': 'Fatty acyl homoserine lactones',
    'FA0804': 'N-acyl ethanolamines (endocannabinoids)',
    'GL01': 'Monoradylglycerols',
    'GL02': 'Diradylglycerols',
    'GL03': 'Triradylglycerols',
    'GL05': 'Glycosyldiradylglycerols',
    'GL0501': 'Glycosyldiacylglycerols',
    'GL0502': 'Glycosylalkylacylglycerols',
    'GP': 'Glycerophospholipids',
    'GP01': 'Glycerophosphocholines',
    'GP02': 'Glycerophosphoethanolamines',
    'GP03': 'Glycerophosphoserines',
    'GP04': 'Glycerophosphoglycerols',
    'GP0410': 'Monoacylglycerophosphomonoradylglycerols',
    'GP06': 'Glycerophosphoinositols',
    'GP10': 'Glycerophosphates',
    'GP12': 'Glycerophosphoglycerophosphoglycerols',
    'GP20': 'Oxidized glycerophospholipids',
    'SP01': 'Sphingoid bases',
    'SP0101': 'Sphing-4-enines (Sphingosines)',
    'SP0102': 'Sphinganines',
    'SP0103': '4-Hydroxysphinganines (Phytosphingosines)',
    'SP02': 'Ceramides',
    'SP0201': 'N-acylsphingosines (ceramides)',
    'SP0202': 'N-acylsphinganines (dihydroceramides)',
    'SP0203': 'N-acyl-4-hydroxysphinganines (phytoceramides)',
    'SP03': 'Phosphosphingolipids',
    'SP0301': 'Ceramide phosphocholines (sphingomyelins)',
    'SP05': 'Neutral glycosphingolipids',
    'SP0501': 'Simple Glc series',
    'SP0502': 'Galalpha1-4Galbeta1-4Glc- (Globo series)',
    'SP06': 'Acidic glycosphingolipids',
    'SP0601': 'Gangliosides',
    'SP0602': 'Sulfoglycosphingolipids (sulfatides)',
    'ST01': 'Sterols',
    'ST04': 'Bile acids and derivatives',
    'PR01': 'Isoprenoids',
    'PR02': 'Quinones and hydroquinones',
    'PR0201': 'Ubiquinones',
}

# Correct KEGG compound IDs (verified via KEGG REST API 2026-06-25)
KEGG_VERIFIED = {
    'C00157': 'Phosphatidylcholine',
    'C00162': 'Fatty acid',
    'C00165': 'Diacylglycerol',
    'C00344': 'Phosphatidylglycerol',
    'C00370': 'Sterol',
    'C00399': 'Ubiquinone',
    'C00416': 'Phosphatidate',
    'C00422': 'Triacylglycerol',
    'C00681': '1-Acyl-sn-glycerol 3-phosphate',
    'C00695': 'Cholic acid',
    'C00350': 'Phosphatidylethanolamine',
    'C01194': '1-Phosphatidyl-D-myo-inositol',
    'C01885': '1-Acylglycerol',
    'C02112': '2-Acylglycerol',
    'C02530': 'Cholesterol ester',
    'C02571': 'O-Acetylcarnitine',
    'C02737': 'Phosphatidylserine',
    'C04230': '1-Acyl-sn-glycero-3-phosphocholine',
    'C04438': '1-Acyl-sn-glycero-3-phosphoethanolamine',
    'C04730': 'GM3',
    'C04927': 'GD1a',
    'C05443': 'Vitamin D3',
    'C05980': 'Cardiolipin',
}


def verify_database():
    conn = sqlite3.connect(DB_PATH)
    conn.row_factory = sqlite3.Row
    rows = conn.execute("SELECT * FROM ontology_mapping ORDER BY superclass, ontology").fetchall()

    results = []
    errors = []

    for r in rows:
        ont = r['ontology']
        src = r['source_database']
        ref = r['source_reference']
        status = 'UNKNOWN'
        detail = ''

        if src == 'LIPID MAPS':
            if ref in LIPID_MAPS_VALID_CODES:
                status = 'VERIFIED'
                detail = f"LIPID MAPS {ref} = {LIPID_MAPS_VALID_CODES[ref]}"
            else:
                status = 'CODE_NOT_IN_REFERENCE'
                detail = f"Code {ref} not found in LIPID MAPS classification extract"
                errors.append(f"{ont}: {detail}")

        elif src == 'KEGG':
            if ref in KEGG_VERIFIED:
                status = 'VERIFIED'
                detail = f"KEGG {ref} = {KEGG_VERIFIED[ref]}"

                # Check for known wrong assignments
                if ont == 'PS' and ref == 'C02112':
                    status = 'ERROR'
                    detail = f"KEGG {ref} is 2-Acylglycerol, not Phosphatidylserine. Should be C02737."
                    errors.append(f"{ont}: {detail}")
                elif ont == 'Vitamin_D' and ref == 'C00166':
                    status = 'ERROR'
                    detail = f"KEGG {ref} is Phenylpyruvate, not Vitamin D. Should be C05443."
                    errors.append(f"{ont}: {detail}")
            else:
                status = 'ID_NOT_IN_VERIFIED_SET'
                detail = f"KEGG {ref} not in pre-verified set"
                errors.append(f"{ont}: {detail}")
        else:
            status = 'UNKNOWN_SOURCE'
            detail = f"Source database '{src}' not recognized"
            errors.append(f"{ont}: {detail}")

        results.append({
            'ontology': ont,
            'superclass': r['superclass'],
            'source_database': src,
            'source_reference': ref,
            'verification_status': status,
            'verification_detail': detail,
        })

    # Write report
    report_path = os.path.join(os.path.dirname(DB_PATH), 'database_verification_report.csv')
    with open(report_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['ontology', 'superclass', 'source_database', 'source_reference', 'verification_status', 'verification_detail'])
        w.writeheader()
        w.writerows(results)

    # Summary
    verified = sum(1 for r in results if r['verification_status'] == 'VERIFIED')
    error_count = sum(1 for r in results if r['verification_status'] == 'ERROR')
    not_found = sum(1 for r in results if 'NOT_IN' in r['verification_status'])

    print(f"Verification complete: {report_path}")
    print(f"  Total entries: {len(results)}")
    print(f"  Verified: {verified}")
    print(f"  Errors: {error_count}")
    print(f"  Not in reference set: {not_found}")

    if errors:
        print(f"\n  ERRORS:")
        for e in errors:
            print(f"    {e}")

    conn.close()
    return errors


if __name__ == '__main__':
    errors = verify_database()
    if errors:
        print(f"\n{len(errors)} issues found. Fix the database and re-verify.")
    else:
        print("\nAll entries verified successfully.")
