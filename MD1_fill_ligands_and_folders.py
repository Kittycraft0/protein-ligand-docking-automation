# 8/27/2026

import argparse
import re
import shutil
from pathlib import Path
from tqdm import tqdm

def create_recovery_file(base_dir: Path):
    """Saves a dedicated text file in case of a bluescreen mid-execution."""
    recovery_text = (
        "CRASH RECOVERY INSTRUCTIONS\n"
        "===========================\n"
        "If the computer bluescreens or the script is interrupted during setup:\n"
        "1. You do NOT need to manually delete anything.\n"
        "2. Simply re-run `MD_fill_ligands_and_proteins_folders.py` (with your protein flags if you used them).\n"
        "3. The script will safely overwrite partial files and pick up where it left off.\n"
    )
    with open(base_dir / "CRASH_RECOVERY.txt", "w") as f:
        f.write(recovery_text)

def main():
    parser = argparse.ArgumentParser(description="Automated MD folder setup from docking results.")
    parser.add_argument(
        "--proteins", 
        nargs="+", 
        help="Optional: Specific proteins to filter for (e.g. PYL1_3JRS2-1 PYL2_3KDI2)"
    )
    args = parser.parse_args()

    # Define paths
    # (Checking both in case it's named dockproteins or dock/proteins)
    src_proteins = Path("./dock/proteins")
    if not src_proteins.exists() and Path("./dockproteins").exists():
        src_proteins = Path("./dockproteins")
        
    src_ligands = Path("./dock/results/docked_ligands")
    
    md_dir = Path("./Molecular_Dynamics")
    dest_proteins = md_dir / "proteins"
    dest_ligands = md_dir / "ligands"

    # 1a. Make new ./Molecular_Dynamics/ligands (and proteins) folder if it does not already exist
    dest_proteins.mkdir(parents=True, exist_ok=True)
    dest_ligands.mkdir(parents=True, exist_ok=True)
    
    # Generate the bluescreen recovery file
    recovery_file_path = md_dir / "CRASH_RECOVERY.txt"
    create_recovery_file(md_dir)

    # ==========================================
    # 1. PROCESS PROTEINS
    # ==========================================
    if src_proteins.exists():
        prot_items = list(src_proteins.iterdir())
        
        # 1aa. Optional flag specifying the proteins desired to be tested
        if args.proteins:
            prot_items = [p for p in prot_items if any(flag in p.name for flag in args.proteins)]
            
        print("\nCopying Proteins...")
        for item in tqdm(prot_items, desc="Proteins", unit="file"):
            dest_path = dest_proteins / item.name
            if item.is_dir():
                shutil.copytree(item, dest_path, dirs_exist_ok=True)
            else:
                shutil.copy2(item, dest_path)
    else:
        print(f"\n[WARNING] Source proteins folder not found at {src_proteins}")

    # ==========================================
    # 2-5. PROCESS LIGANDS
    # ==========================================
    if src_ligands.exists():
        all_folders = [f for f in src_ligands.iterdir() if f.is_dir()]
        
        # 2. Filter for folders matching "docked_[text]" with nothing after
        folder_pattern = re.compile(r"^docked_([^.]+)$")
        valid_folders = [f for f in all_folders if folder_pattern.match(f.name)]

        print("\nCopying Ligands...")
        for src_folder in tqdm(valid_folders, desc="Ligands processed", unit="folder"):
            
            # Extract the [text] part of the folder name
            match = folder_pattern.match(src_folder.name)
            ligand_text = match.group(1)
            
            # Check if it's exactly 6 capitalized letters
            is_tranche = bool(re.match(r"^[A-Z]{6}$", ligand_text))
            
            # 4. Recursively find all .pdbqt files
            pdbqt_files = list(src_folder.rglob("*.pdbqt"))
            
            # 4a. Apply protein filter if the flag was specified
            if args.proteins:
                pdbqt_files = [f for f in pdbqt_files if any(p in f.name for p in args.proteins)]
                
            for file_path in pdbqt_files:
                dest_folder_name = src_folder.name # Default behavior
                
                # 3a. Tranche folder routing logic
                if is_tranche:
                    # Look for the identifying number in the filename (e.g. BDABMN.xaa_0754)
                    num_match = re.search(rf"{ligand_text}\.xaa_(\d+)", file_path.name)
                    if num_match:
                        ident_num = num_match.group(1)
                        # Name becomes exactly [6 letters][identifying number] (e.g., BDABMN0754)
                        dest_folder_name = f"{ligand_text}{ident_num}"

                # 3. Create the determined folder and 4. Copy the file
                dest_folder = dest_ligands / dest_folder_name
                dest_folder.mkdir(parents=True, exist_ok=True)
                
                shutil.copy2(file_path, dest_folder / file_path.name)
                
    else:
        print(f"\n[WARNING] Source ligands folder not found at {src_ligands}")

    # Clean up the crash recovery file upon successful completion
    if recovery_file_path.exists():
        recovery_file_path.unlink()

    print("\nData transfer complete! Crash recovery file removed.")

if __name__ == "__main__":
    main()