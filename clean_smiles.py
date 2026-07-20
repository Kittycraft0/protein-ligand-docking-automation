# 5/20/2026
# 6/1/2026
import argparse
import re
from pathlib import Path
from tqdm import tqdm

# Set up argument parsing for optional flags
parser = argparse.ArgumentParser(description="Clean SMILES strings by removing explicit brackets around standard atoms.")
parser.add_argument(
    "-i", "--input", 
    type=str, 
    default="dock/upload_ready_smiles.txt", 
    help="Path to the input file (default: dock/upload_ready_smiles.txt)"
)
parser.add_argument(
    "-o", "--output", 
    type=str, 
    default="dock/smiles_cleaned.txt", 
    help="Path to the output file (default: dock/smiles_cleaned.txt)"
)

# Parse the command-line arguments
args = parser.parse_args()

INPUT_FILE = Path(args.input)
OUTPUT_FILE = Path(args.output)

if not INPUT_FILE.exists():
    print(f"Error: Could not find {INPUT_FILE}")
    exit(1)

# Ensure the output directory exists
OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

print(f"Reading from: {INPUT_FILE}")
print("Scrubbing explicit brackets...")

# This Regex specifically finds standard atoms trapped in brackets 
# without special charges or stereochem.
bracket_pattern = re.compile(r'\[([CcnNoOsSFPClBrI]+)\]')

with open(INPUT_FILE, 'r') as f:
    lines = f.readlines()

cleaned_lines = []

for line in tqdm(lines):
    parts = line.split()
    if len(parts) >= 2:
        smiles = parts[0]
        zinc_id = parts[1]
        
        # Strip the fake brackets out, leaving normal atoms
        clean_smiles = bracket_pattern.sub(r'\1', smiles)
        
        cleaned_lines.append(f"{clean_smiles}\t{zinc_id}\n")

# Write everything to one big file
with open(OUTPUT_FILE, "w") as out:
    out.writelines(cleaned_lines)

print(f"\nSuccess! Cleaned the SMILES and saved to {OUTPUT_FILE}.")

"""# clean_smiles.py
import re
from pathlib import Path
from tqdm import tqdm

INPUT_FILE = Path("dock/upload_ready_smiles.txt")
OUTPUT_FILE = Path("dock/smiles_cleaned.txt")

if not INPUT_FILE.exists():
    print(f"Error: Could not find {INPUT_FILE}")
    exit(1)

# Ensure the output directory exists
OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)

print("Scrubbing explicit brackets...")

# This Regex specifically finds standard atoms trapped in brackets 
# without special charges or stereochem.
bracket_pattern = re.compile(r'\[([CcnNoOsSFPClBrI]+)\]')

with open(INPUT_FILE, 'r') as f:
    lines = f.readlines()

cleaned_lines = []

for line in tqdm(lines):
    parts = line.split()
    if len(parts) >= 2:
        smiles = parts[0]
        zinc_id = parts[1]
        
        # Strip the fake brackets out, leaving normal atoms
        clean_smiles = bracket_pattern.sub(r'\1', smiles)
        
        cleaned_lines.append(f"{clean_smiles}\t{zinc_id}\n")

# Write everything to one big file
with open(OUTPUT_FILE, "w") as out:
    out.writelines(cleaned_lines)

print(f"\nSuccess! Cleaned the SMILES and saved to {OUTPUT_FILE}.")"""