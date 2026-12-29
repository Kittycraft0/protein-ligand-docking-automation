# 8/27/2026

import os
import sys
import subprocess
import re
import csv
from pathlib import Path

# ==========================================
# ANSI TERMINAL COLORS
# ==========================================
GREEN = '\033[92m'
RED = '\033[91m'
YELLOW = '\033[93m'
CYAN = '\033[96m'
RESET = '\033[0m'

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdFMCS
    from rdkit import RDLogger
    from openff.toolkit import Molecule, ForceField
    from openff.interchange import Interchange
    from openff.units import unit
except ImportError:
    print(f"\n{RED}[ERROR] Missing required Python packages!{RESET}")
    print(f"{YELLOW}You are likely running this in standard Command Prompt or PowerShell.{RESET}")
    print(f"Please open '{CYAN}Anaconda Prompt (miniconda3){RESET}', navigate to this directory, and run:")
    print(f"  conda install -c conda-forge openff-toolkit openff-interchange rdkit openbabel\n")
    sys.exit(1)

# Disable RDKit C++ warnings to keep the terminal clean
RDLogger.DisableLog('rdApp.*')

# ==========================================
# CONFIGURATION
# ==========================================
MD_DIR = Path("./Molecular_Dynamics")
PROT_DIR = MD_DIR / "proteins"
LIG_DIR = MD_DIR / "ligands"
ORDER_FILE = MD_DIR / "execution_order.txt"

# Dedicated Cache Folder
CACHE_DIR = MD_DIR / "caches"
CACHE_FILE = CACHE_DIR / "MD_setup_cache.txt"

def check_workspace():
    if not PROT_DIR.exists() or not LIG_DIR.exists():
        print(f"{RED}[ERROR] Workspace not found. Run your folder setup script first.{RESET}")
        sys.exit(1)
    if not ORDER_FILE.exists():
        print(f"{RED}[ERROR] {ORDER_FILE} not found. Run your execution ordering script first.{RESET}")
        sys.exit(1)

def get_cache_data():
    cache_data = {
        "LIGAND_INDEX": 0,
        "TOTAL_ERRORS": 0,
        "VALENCY_FIXED_LIGANDS": "",
        "CHIRALITY_LIGANDS": ""
    }
    
    if CACHE_FILE.exists():
        with open(CACHE_FILE, "r") as f:
            for line in f:
                if "=" in line:
                    key, val = line.strip().split("=", 1)
                    if key in cache_data:
                        if key in ["LIGAND_INDEX", "TOTAL_ERRORS"]:
                            try:
                                cache_data[key] = int(val)
                            except ValueError:
                                pass
                        else:
                            cache_data[key] = val
                            
    valency_fixed_set = set(cache_data["VALENCY_FIXED_LIGANDS"].split(",")) if cache_data["VALENCY_FIXED_LIGANDS"] else set()
    chirality_set = set(cache_data["CHIRALITY_LIGANDS"].split(",")) if cache_data["CHIRALITY_LIGANDS"] else set()
                            
    return cache_data["LIGAND_INDEX"], cache_data["TOTAL_ERRORS"], valency_fixed_set, chirality_set

def update_cache(index, errors, valency_fixed_set, chirality_set):
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    with open(CACHE_FILE, "w") as f:
        f.write(f"LIGAND_INDEX={index}\n")
        f.write(f"TOTAL_ERRORS={errors}\n")
        f.write(f"VALENCY_FIXED_LIGANDS={','.join(valency_fixed_set)}\n")
        f.write(f"CHIRALITY_LIGANDS={','.join(chirality_set)}\n")

def print_summary(errors, valency_fixed_set, chirality_set):
    print(f"\n{CYAN}=========================================={RESET}")
    print(f"PIPELINE SUMMARY:")
    if errors == 0:
        print(f" {GREEN}- Processing Errors: 0{RESET}")
    else:
        print(f" {RED}- Processing Errors: {errors}{RESET}")
        
    print(f" {YELLOW}- Ligands with Protonated Nitrogen Valency Auto-Resolved: {len(valency_fixed_set)}{RESET}")
    print(f" {YELLOW}- Ligands requiring Chirality Overrides: {len(chirality_set)}{RESET}")
    print(f"{CYAN}=========================================={RESET}")

def run_command(cmd, cwd=None):
    try:
        subprocess.run(cmd, cwd=cwd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        return True
    except subprocess.CalledProcessError as e:
        print(f"\n{RED}[ERROR] Command failed: {' '.join(cmd)}{RESET}")
        if e.stderr.strip():
            print(f"Error Output:\n{e.stderr.strip()}")
        return False
    except FileNotFoundError:
        print(f"\n{RED}[ERROR] Windows cannot find the command '{cmd[0]}'.{RESET}")
        return False

def sanitize_and_fix_valency(mol):
    """Detects 4-coordinate neutral nitrogens from SMILES brackets and applies +1 formal charge."""
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 7: # Nitrogen
            # If nitrogen has 4 single bonds/explicit Hs but formal charge is 0
            if atom.GetExplicitValence() == 4 and atom.GetFormalCharge() == 0:
                atom.SetFormalCharge(1)
    Chem.SanitizeMol(mol)
    return mol

def main():
    print(f"{CYAN}Initializing Native Molecular Dynamics pipeline...{RESET}")
    check_workspace()
    
    with open(ORDER_FILE, "r") as f:
        execution_order = [line.strip() for line in f if line.strip()]

    if not execution_order:
        print(f"{RED}[ERROR] Execution order list is empty!{RESET}")
        sys.exit(1)

    start_index, total_errors, valency_fixed_set, chirality_set = get_cache_data()
    
    if start_index >= len(execution_order):
        print(f"{GREEN}[COMPLETE] Pipeline already processed all ligands in the execution order!{RESET}")
        print_summary(total_errors, valency_fixed_set, chirality_set)
        return

    print(f"Resuming at index {start_index} out of {len(execution_order) - 1}...")
    print(f"Prior stats -> Errors: {total_errors} | Auto-Resolved Protonations: {len(valency_fixed_set)} | Chirality Overrides: {len(chirality_set)}\n")

    # ==========================================
    # PARSE THE SMILES CSV
    # ==========================================
    smiles_map = {}
    csv_path = Path("./pricingfinder/MASTER_PRICING_SORTED_UNCULLED.csv")
    if csv_path.exists():
        with open(csv_path, "r", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                if "Original_ID" in row and "Ligand_SMILES" in row:
                    smiles_map[row["Original_ID"]] = row["Ligand_SMILES"]
    else:
        print(f"{YELLOW}[WARNING] Pricing CSV not found at {csv_path}. Script will only process ABA.{RESET}")

    # ABA Wikipedia SMILES
    smiles_map["ligand_ABA_model0"] = r"OC(=O)\C=C(\C)/C=C/[C@@]1(O)C(C)=CC(=O)CC1(C)C"

    print(f"{CYAN}Loading OpenFF Sage force field...{RESET}")
    sage = ForceField("openff-2.0.0.offxml")

    try:
        for idx in range(start_index, len(execution_order)):
            ligand_name = execution_order[idx]
            current_ligand_dir = LIG_DIR / ligand_name
            
            print(f"[{idx}/{len(execution_order)-1}] Processing: {ligand_name}")
            
            if not current_ligand_dir.exists():
                print(f"{YELLOW}[WARNING] Directory not found. Skipping.{RESET}")
                update_cache(idx + 1, total_errors, valency_fixed_set, chirality_set)
                continue

            pdbqt_files = list(current_ligand_dir.glob("*.pdbqt"))
            if not pdbqt_files:
                print(f" -> No .pdbqt files found. Skipping.")
            
            for pdbqt in pdbqt_files:
                sdf_file = current_ligand_dir / f"{pdbqt.stem}.sdf"
                
                orig_id = None
                match = re.search(r"([A-Z]{6}\.xaa_\d+_model0)", pdbqt.name)
                if match:
                    orig_id = match.group(1)
                elif "ABA" in pdbqt.name:
                    orig_id = "ligand_ABA_model0"
                    
                smiles = smiles_map.get(orig_id)
                if not smiles:
                    total_errors += 1
                    print(f" -> {RED}[FAILED]{RESET} No SMILES found in CSV for ID: {orig_id}. Skipping.")
                    continue

                print(f" -> Converting {pdbqt.name} to .sdf (Top Docked Pose)...")
                obabel_cmd = ["obabel", "-ipdbqt", pdbqt.name, "-osdf", "-O", sdf_file.name]
                success = run_command(obabel_cmd, cwd=current_ligand_dir)
                
                if not success:
                    total_errors += 1
                    print(f" -> {RED}[FAILED]{RESET} Open Babel conversion failed.")
                    continue

                print(f" -> Generating GROMACS topology natively via OpenFF...")
                try:
                    # 1. Parse SMILES and auto-resolve protonated tertiary amine brackets
                    base_mol_raw = Chem.MolFromSmiles(smiles, sanitize=False)
                    if base_mol_raw is None:
                        raise ValueError("SMILES string could not be parsed by RDKit.")
                        
                    try:
                        Chem.SanitizeMol(base_mol_raw)
                    except Exception:
                        # Attempt nitrogen protonation formal charge auto-repair
                        base_mol_raw = sanitize_and_fix_valency(base_mol_raw)
                        valency_fixed_set.add(ligand_name)
                        print(f"    {YELLOW}Note: Auto-assigned [+1] formal charge to protonated amine to resolve valency.{RESET}")
                    
                    # 2. Isolate main ligand (drops counterions like Cl-)
                    frags = Chem.GetMolFrags(base_mol_raw, asMols=True)
                    base_mol = max(frags, key=lambda m: m.GetNumAtoms())
                    
                    # 3. Generate 3D template structure
                    base_mol = Chem.AddHs(base_mol)
                    AllChem.EmbedMolecule(base_mol, randomSeed=42)
                    AllChem.MMFFOptimizeMolecule(base_mol)
                    
                    # 4. Parse mangled SDF (Grabs Model 1 top pose)
                    suppl = Chem.SDMolSupplier(str(sdf_file), sanitize=False, removeHs=False)
                    raw_docked = next(suppl)
                    if raw_docked is None:
                        raise ValueError("RDKit could not read generated SDF.")
                    docked_heavy = Chem.RemoveHs(raw_docked, sanitize=False)
                    
                    # 5. MCS Mapping
                    mcs = rdFMCS.FindMCS([base_mol, docked_heavy], 
                                         atomCompare=rdFMCS.AtomCompare.CompareElements,
                                         bondCompare=rdFMCS.BondCompare.CompareAny,
                                         matchValences=False,
                                         ringMatchesRingOnly=False,
                                         completeRingsOnly=False,
                                         timeout=5)
                                         
                    mcs_mol = Chem.MolFromSmarts(mcs.smartsString)
                    
                    # Attempt Strict Chirality match first
                    tmpl_match = base_mol.GetSubstructMatch(mcs_mol, useChirality=True)
                    dock_match = docked_heavy.GetSubstructMatch(mcs_mol, useChirality=True)
                    
                    # Fallback if strict chirality fails
                    if not tmpl_match or not dock_match:
                        tmpl_match = base_mol.GetSubstructMatch(mcs_mol, useChirality=False)
                        dock_match = docked_heavy.GetSubstructMatch(mcs_mol, useChirality=False)
                        if tmpl_match and dock_match:
                            chirality_set.add(ligand_name)
                            print(f"    {YELLOW}Warning: Stereocenter mismatch detected. Forced alignment ignoring chirality.{RESET}")
                        else:
                            raise ValueError("Coordinate projection failed to find common structure.")
                        
                    if len(tmpl_match) != base_mol.GetNumHeavyAtoms():
                        print(f"    {YELLOW}Warning: Docking pose missing {base_mol.GetNumHeavyAtoms() - len(tmpl_match)} heavy atoms. Auto-rebuilding missing geometry...{RESET}")
                        
                    # 6. Snap coords to docked pose
                    atom_map = list(zip(tmpl_match, dock_match))
                    AllChem.AlignMol(base_mol, docked_heavy, atomMap=atom_map)
                    
                    # 7. Create OpenFF molecule & calculate Gasteiger charges
                    perfect_mol = Chem.AddHs(base_mol, addCoords=True)
                    ligand = Molecule.from_rdkit(perfect_mol, allow_undefined_stereo=True)
                    ligand.assign_partial_charges(partial_charge_method='gasteiger')
                    
                    # 8. Create dummy 10nm periodic box
                    topology = ligand.to_topology()
                    topology.box_vectors = [10.0, 10.0, 10.0] * unit.nanometer
                    
                    # 9. Assign parameters and export
                    interchange = sage.create_interchange(
                        topology=topology,
                        charge_from_molecules=[ligand]
                    )
                    
                    out_prefix = str(current_ligand_dir / pdbqt.stem)
                    interchange.to_gromacs(prefix=out_prefix)
                    
                    print(f" -> {GREEN}[SUCCESS]{RESET} Generated {pdbqt.stem}.top and {pdbqt.stem}.gro")
                    
                except Exception as e:
                    total_errors += 1
                    print(f" -> {RED}[FAILED]{RESET} Topology Error: {e}")
                    continue

            update_cache(idx + 1, total_errors, valency_fixed_set, chirality_set)
            print(f"{GREEN}[COMPLETE]{RESET} Finished {ligand_name}.\n")

        # Print the final scoreboard (Cache is kept intact)
        print_summary(total_errors, valency_fixed_set, chirality_set)

    except KeyboardInterrupt:
        print(f"\n\n{YELLOW}[HALTED] Script manually interrupted by user (Ctrl+C).{RESET}")
        print(f"Cache saved to {CACHE_FILE}.")
        sys.exit(0)

if __name__ == "__main__":
    main()