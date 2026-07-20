# 5/20/2026

import pandas as pd
from rdkit import Chem
from pathlib import Path
from tqdm import tqdm
import argparse

# Suppress RDKit warnings so it doesn't flood your console
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

def main():
    parser = argparse.ArgumentParser(description="Validate and chunk SMILES for Chemspace.")
    parser.add_argument("-c", "--chunk-size", type=int, default=5000, 
                        help="Number of lines per chunk (Default: 5000)")
    parser.add_argument("-i", "--input", type=str, default="dock/smiles_chunks", 
                        help="Path to the folder containing your CSV chunks")
    args = parser.parse_args()

    input_file = Path(args.input)
    chunk_size = args.chunk_size

    if not input_file.exists():
        print(f"Error: Could not find {input_file}")
        return

    # Setup directories
    smiles_chunks_dir = input_file.parent / "valid_chemspace_chunks"
    smiles_chunks_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading all chunks from {input_file.name} and validating SMILES via RDKit...")
    
    # Grab every CSV in the directory
    csv_files = list(input_file.glob("*.csv"))
    if not csv_files:
        print(f"Error: No CSV files found in {input_file}")
        return
        
    print("Loading CSV chunks into memory...")
    df_list = []
    
    # Wrap the file reading in its own tqdm progress bar
    for f in tqdm(csv_files):
        df_list.append(pd.read_csv(f))
        
    df = pd.concat(df_list, ignore_index=True)
    
    valid_data = []
    invalid_count = 0

    # Validate each SMILES string
    for index, row in tqdm(df.iterrows(), total=df.shape[0]):
        smi = row['SMILES']
        zinc_id = row['ID']
        
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            # Re-export a clean, canonicalized SMILES
            clean_smi = Chem.MolToSmiles(mol)
            valid_data.append(f"{clean_smi}\t{zinc_id}\n")
        else:
            invalid_count += 1

    print(f"\nFiltered out {invalid_count} invalid Open Babel structures.")
    print(f"Chunking {len(valid_data)} valid molecules into files of {chunk_size}...")

    # Write out to standard .smi files (No headers, tab separated, best for Chemspace)
    current_chunk = 1
    for i in range(0, len(valid_data), chunk_size):
        chunk_lines = valid_data[i:i + chunk_size]
        out_name = smiles_chunks_dir / f"chemspace_ready_{current_chunk}.smi"
        
        with open(out_name, "w") as out:
            out.writelines(chunk_lines)
        current_chunk += 1

    print(f"Success! Generated {current_chunk - 1} .smi chunk files in {smiles_chunks_dir}.")

if __name__ == "__main__":
    main()