import os
import pandas as pd

# File path to the MS-DIAL lipidomics CSV file
# In your workspace, we located 'data/Bac_n_1.csv' and 'data/Bac_p_1.csv'
file_path = 'data/Bac_n_1.csv'

if not os.path.exists(file_path):
    print(f"Error: File not found at {file_path}")
    print("Please update the 'file_path' variable to match your file's location.")
else:
    print(f"=== Loading Lipidomics Dataset: {file_path} ===")
    
    # MS-DIAL exports typically have 4 metadata/comment rows at the top (Class, File type, Injection order, Batch ID).
    # Setting `header=4` (0-indexed, i.e. 5th row) uses the correct headers (Alignment ID, Average Rt(min), Metabolite name, etc.).
    # If your CSV file has already been cleaned and starts directly with column headers, change this to:
    # df = pd.read_csv(file_path)
    df = pd.read_csv(file_path, header=4)
    
    # 1. Prints dataset dimensions
    print("\n--- 1. Dataset Dimensions (Rows, Columns) ---")
    print(f"Rows: {df.shape[0]}, Columns: {df.shape[1]}")
    
    # 2. Shows column names
    print("\n--- 2. Column Names (first 15 shown for readability) ---")
    print(list(df.columns[:15]))
    print(f"... and {len(df.columns) - 15} more columns.")
    
    # 3. Displays the first 5 rows
    print("\n--- 3. First 5 Rows (selected columns shown for preview) ---")
    pd.set_option('display.max_columns', 10)
    pd.set_option('display.width', 1000)
    print(df.head(5))
    
    # 4. Counts missing values per column
    print("\n--- 4. Missing Value Count Per Column (showing columns with missing values) ---")
    missing_counts = df.isnull().sum()
    missing_columns = missing_counts[missing_counts > 0]
    if not missing_columns.empty:
        print(missing_columns)
    else:
        print("No missing values found in any column!")
