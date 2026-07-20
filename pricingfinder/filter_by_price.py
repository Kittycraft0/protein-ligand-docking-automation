# 6/12/2026
import pandas as pd
import os
import shutil
import argparse

import pandas as pd
import os
import shutil
import argparse
import glob

def filter_and_copy():
    parser = argparse.ArgumentParser(description="Isolate ligands cheaper than a reference price.")
    parser.add_argument(
        "--ref_price", 
        type=float, 
        required=True, 
        help="Maximum acceptable price per gram ($/g). Example: --ref_price 15.50"
    )
    parser.add_argument(
        "--csv", 
        type=str, 
        default="pricingfinder/MASTER_PRICING_SORTED.csv", 
        help="Path to the master pricing CSV."
    )
    parser.add_argument(
        "--input_dir", 
        type=str, 
        default="dock/ligands", 
        help="Directory containing the current batch of ligand .pdbqt files."
    )
    parser.add_argument(
        "--output_dir", 
        type=str, 
        default="dock/affordable_ligands", 
        help="Directory where affordable ligands will be copied."
    )

    args = parser.parse_args()

    if not os.path.exists(args.csv):
        print(f"[!] Error: Could not find pricing file at {args.csv}")
        return

    print(f"Loading pricing data from {args.csv}...")
    df = pd.read_csv(args.csv)
    total_csv_entries = len(df)

    df['Price_Per_Gram'] = pd.to_numeric(df['Price_Per_Gram'], errors='coerce')

    # --- CATEGORIZE THE DATA FOR THE REPORT ---
    mask_unknown_id = df['Original_ID'] == 'Unknown ID'
    count_unknown_id = mask_unknown_id.sum()
    known_id_df = df[~mask_unknown_id]

    mask_no_price = known_id_df['Price_Per_Gram'].isna()
    count_no_price = mask_no_price.sum()
    priced_df = known_id_df[~mask_no_price]

    mask_too_expensive = priced_df['Price_Per_Gram'] > args.ref_price
    count_too_expensive = mask_too_expensive.sum()

    affordable_df = priced_df[~mask_too_expensive]
    affordable_ids = affordable_df['Original_ID'].unique()

    # --- PERFORM THE FILE COPYING ---
    os.makedirs(args.output_dir, exist_ok=True)
    
    count_molecules_found = 0
    count_files_copied = 0
    count_missing_physically = 0

    print(f"\nScanning '{args.input_dir}' for the {len(affordable_ids)} affordable candidates...")
    
    for orig_id in affordable_ids:
        # Use a wildcard to catch the _vs_PYL... appended names
        search_pattern = os.path.join(args.input_dir, f"{orig_id}*.pdbqt")
        matching_files = glob.glob(search_pattern)
        
        if matching_files:
            count_molecules_found += 1
            for src_path in matching_files:
                dst_path = os.path.join(args.output_dir, os.path.basename(src_path))
                shutil.copy2(src_path, dst_path)
                count_files_copied += 1
        else:
            count_missing_physically += 1

    # --- THE ATTRITION REPORT ---
    print("\n" + "="*40)
    print("         PIPELINE ATTRITION REPORT")
    print("="*40)
    print(f"Total entries in CSV:             {total_csv_entries}")
    print(f"Skipped (Unknown ZINC ID):       -{count_unknown_id}")
    print(f"Skipped (No Price Listed):       -{count_no_price}")
    print(f"Skipped (Too Expensive):         -{count_too_expensive}")
    print(f"Skipped (Molecules Not on Drive):-{count_missing_physically}")
    print("-" * 40)
    print(f"SUCCESSFUL MOLECULES:             {count_molecules_found}")
    print(f"TOTAL FILES COPIED:               {count_files_copied}")
    print("="*40)
    
    if count_files_copied > 0:
        print(f"\nYour affordable ligands are ready in: '{args.output_dir}'")
    else:
        print("\n[!] No files were copied. You may need to raise your reference price or check your ligand directory.")

if __name__ == "__main__":
    filter_and_copy()