# 5/20/2026

import argparse
from pathlib import Path
from tqdm import tqdm

def main():
    parser = argparse.ArgumentParser(description="Split a large SMILES file into CSV chunks.")
    parser.add_argument(
        "-c", "--chunk-size", 
        type=int, 
        default=10000, 
        help="Number of lines per chunk (default: 10000)"
    )
    parser.add_argument(
        "-i", "--input", 
        type=str, 
        default="dock/smiles_cleaned.txt", 
        help="Path to the unified cleaned SMILES file"
    )
    
    args = parser.parse_args()
    
    input_file = Path(args.input)
    chunk_size = args.chunk_size

    if not input_file.exists():
        print(f"Error: Could not find {input_file}")
        exit(1)

    base_dir = input_file.parent
    smiles_chunks_dir = base_dir / "smiles_chunks"
    smiles_chunks_dir.mkdir(parents=True, exist_ok=True)

    print(f"Chunking {input_file.name} into CSV files of {chunk_size} lines...")

    with open(input_file, 'r') as f:
        lines = f.readlines()

    current_chunk = 1
    # Initialize the first chunk with a CSV header
    current_lines = ["SMILES,ID\n"]
    # We track actual data lines separate from the header
    data_lines_count = 0 

    for line in tqdm(lines):
        # Convert the tab separation from the cleaning script into a comma
        parts = line.split()
        if len(parts) >= 2:
            smiles = parts[0]
            zinc_id = parts[1]
            current_lines.append(f"{smiles},{zinc_id}\n")
            data_lines_count += 1

        # If we hit the chunk limit, save to a new CSV file and reset
        if data_lines_count == chunk_size:
            out_name = smiles_chunks_dir / f"chunk_{current_chunk}.csv"
            with open(out_name, "w") as out:
                out.writelines(current_lines)
            
            current_chunk += 1
            # Reset and add the header for the next file
            current_lines = ["SMILES,ID\n"]
            data_lines_count = 0

    # Write any leftover lines at the very end
    if data_lines_count > 0:
        out_name = smiles_chunks_dir / f"chunk_{current_chunk}.csv"
        with open(out_name, "w") as out:
            out.writelines(current_lines)

    total_chunks = current_chunk if data_lines_count > 0 else current_chunk - 1
    print(f"\nSuccess! Generated {total_chunks} CSV chunk files in {smiles_chunks_dir}.")

if __name__ == "__main__":
    main()