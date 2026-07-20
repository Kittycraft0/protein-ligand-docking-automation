# 6/12/2026
import pandas as pd
import glob
import re
import os

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog('rdApp.*') 
except ImportError:
    print("[!] Error: RDKit is not installed.")
    exit(1)

def get_smiles_variants(smiles_str):
    """Generates variants, fixes Open Babel valence errors, and hashes InChIKeys."""
    variants = set()
    if pd.isna(smiles_str) or not str(smiles_str).strip():
        return variants
        
    smiles_str = str(smiles_str).strip()
    variants.add(smiles_str)
    
    # Strip salts, stereochem, and cis/trans markers
    stripped = max(smiles_str.split('.'), key=len).replace('@', '').replace('/', '').replace('\\', '')
    variants.add(stripped)
    
    # Load molecule WITHOUT triggering the strict chemist checking yet
    mol = Chem.MolFromSmiles(stripped, sanitize=False)
    if not mol:
        return list(variants)
        
    # --- THE CHEMICAL FIXER ---
    mol.UpdatePropertyCache(strict=False)
    for atom in mol.GetAtoms():
        
        # 1. Nitrogen Fix (Add missing +1 charge)
        if atom.GetAtomicNum() == 7 and atom.GetValence(Chem.ValenceType.EXPLICIT) == 4 and atom.GetFormalCharge() == 0:
            atom.SetFormalCharge(1)
            
        # 2. Carbon Fix (Handle 5 or 6 bonds)
        elif atom.GetAtomicNum() == 6 and atom.GetValence(Chem.ValenceType.EXPLICIT) > 4:
            while atom.GetValence(Chem.ValenceType.EXPLICIT) > 4 and atom.GetNumExplicitHs() > 0:
                atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
                mol.UpdatePropertyCache(strict=False)
                
            if atom.GetValence(Chem.ValenceType.EXPLICIT) > 4:
                for bond in atom.GetBonds():
                    if bond.GetBondTypeAsDouble() > 1.0: 
                        bond.SetBondType(Chem.BondType.SINGLE)
                        mol.UpdatePropertyCache(strict=False)
                        if atom.GetValence(Chem.ValenceType.EXPLICIT) <= 4:
                            break 

    try:
        Chem.SanitizeMol(mol)
        variants.add(Chem.MolToSmiles(mol))
        inchi_key = Chem.inchi.MolToInchiKey(mol)
        if inchi_key:
            variants.add(inchi_key.split('-')[0])
    except Exception:
        try:
            variants.add(Chem.MolToSmiles(mol))
        except Exception:
            pass
            
    return list(variants)

def find_original_id(vendor_smiles, smiles_to_zinc):
    for variant in get_smiles_variants(vendor_smiles):
        if variant in smiles_to_zinc:
            return smiles_to_zinc[variant]
    return "Unknown ID"

def process_pricing_files():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    smiles_to_zinc = {}
    smiles_path = os.path.join(script_dir, "final_smiles.txt")
    
    try:
        with open(smiles_path, "r") as f:
            for line in f:
                parts = line.strip().split()
                if len(parts) >= 2:
                    zinc_id = parts[1]
                    for variant in get_smiles_variants(parts[0]):
                        smiles_to_zinc[variant] = zinc_id
    except FileNotFoundError:
        print(f"[!] '{smiles_path}' not found. Cannot map IDs.")

    all_files = []
    for ext in ["*.csv", "*.tsv", "*.xls", "*.xlsx"]:
        all_files.extend(glob.glob(os.path.join(script_dir, ext)))
        
    all_data = []

    for file in all_files:
        filename = os.path.basename(file)
        if any(keyword in filename for keyword in ["Duplicate", "Unavailable", "Not Selected", "MASTER", "OMNI"]):
            continue
            
        try:
            if file.endswith('.xls') or file.endswith('.xlsx'):
                df = pd.read_excel(file)
            elif file.endswith('.tsv'):
                df = pd.read_csv(file, sep='\t')
            else:
                try:
                    df = pd.read_csv(file)
                    if len(df.columns) < 2: df = pd.read_csv(file, sep=';')
                except Exception:
                    df = pd.read_csv(file, sep=';')
                    
            # 1. MOLPORT
            if 'Molport ID' in df.columns:
                print(f"[+] Processing MolPort file: {filename}")
                for idx, row in df.iterrows():
                    price, qty = row.get('Price, USD', None), row.get('Quantity', None)
                    if pd.isna(price) or pd.isna(qty): continue
                    
                    try:
                        qty, unit = float(qty), str(row.get('Packing', '')).lower().strip()
                        grams = qty / 1000.0 if unit == 'mg' else (qty * 1000.0 if unit == 'kg' else qty)
                        
                        all_data.append({
                            'Source': 'MolPort',
                            'Vendor_Name': row.get('Supplier Name', 'MolPort Vendor'),
                            'Ligand_SMILES': row.get('Search Criteria', ''),
                            'Original_ID': find_original_id(row.get('Search Criteria', ''), smiles_to_zinc),
                            'Vendor_ID': row.get('Molport ID', ''),
                            'Pack_Size': f"{qty} {unit}",
                            'Price_USD': float(price),
                            'Price_Per_Gram': float(price) / grams if grams > 0 else None
                        })
                    except ValueError: continue
                    
            # 2. CHEMSPACE
            elif 'Chemspace ID' in df.columns:
                print(f"[+] Processing Chemspace file: {filename}")
                for idx, row in df.iterrows():
                    price_col = [c for c in df.columns if 'Cheapest Pack Price' in c]
                    price, pack_str = row[price_col[0]] if price_col else None, str(row.get('Cheapest Pack', '')).lower().strip()
                    if pd.isna(price): continue
                    
                    match = re.search(r'([\d\.]+)\s*(mg|g|kg)', pack_str)
                    if not match: continue
                    
                    try:
                        qty, unit = float(match.group(1)), match.group(2)
                        grams = qty / 1000.0 if unit == 'mg' else (qty * 1000.0 if unit == 'kg' else qty)
                        
                        all_data.append({
                            'Source': 'Chemspace',
                            'Vendor_Name': 'Chemspace Aggregator',
                            'Ligand_SMILES': row.get('SMILES', ''),
                            'Original_ID': find_original_id(row.get('SMILES', ''), smiles_to_zinc),
                            'Vendor_ID': row.get('Chemspace ID', ''),
                            'Pack_Size': pack_str,
                            'Price_USD': float(price),
                            'Price_Per_Gram': float(price) / grams if grams > 0 else None
                        })
                    except ValueError: continue
                        
            # 3. ZINC
            elif 'ZINC_ID' in df.columns and 'Vendors' in df.columns:
                print(f"[+] Processing ZINC Catalogs file: {filename}")
                for idx, row in df.iterrows():
                    all_data.append({
                        'Source': 'ZINC API',
                        'Vendor_Name': row.get('Vendors', 'No Vendor Listed'),
                        'Ligand_SMILES': '', 
                        'Original_ID': row.get('ZINC_ID', ''), 
                        'Vendor_ID': row.get('ZINC_ID', ''),
                        'Pack_Size': 'Unknown',
                        'Price_USD': None,      
                        'Price_Per_Gram': None
                    })

            # 4. EMOLECULES
            elif any(col in df.columns for col in ['eMolecules ID', 'eMolecules Number']):
                print(f"[+] Processing eMolecules file: {filename}")
                price_col = next((c for c in df.columns if 'Price' in c or 'Cost' in c), None)
                qty_col = next((c for c in df.columns if 'Qty' in c or 'Amount' in c or 'Quantity' in c), None)
                unit_col = next((c for c in df.columns if 'Unit' in c), None)
                
                for idx, row in df.iterrows():
                    price, qty = row.get(price_col, None) if price_col else None, row.get(qty_col, None) if qty_col else None
                    if pd.isna(price) or pd.isna(qty): continue
                    
                    try:
                        if isinstance(price, str): price = float(re.sub(r'[^\d\.]', '', price))
                        qty, unit = float(qty), str(row.get(unit_col, 'g')).lower().strip() if unit_col else 'g'
                        grams = qty / 1000.0 if unit == 'mg' else (qty * 1000.0 if unit == 'kg' else qty)
                        raw_smiles = row.get(next((c for c in df.columns if 'SMILES' in c.upper()), ''), '')
                        
                        all_data.append({
                            'Source': 'eMolecules',
                            'Vendor_Name': row.get(next((c for c in df.columns if 'Supplier' in c or 'Vendor' in c), 'Vendor'), 'eMolecules Vendor'),
                            'Ligand_SMILES': raw_smiles,
                            'Original_ID': find_original_id(raw_smiles, smiles_to_zinc),
                            'Vendor_ID': row.get(next((c for c in df.columns if 'eMolecules' in c), ''), ''),
                            'Pack_Size': f"{qty} {unit}",
                            'Price_USD': float(price),
                            'Price_Per_Gram': price / grams if grams > 0 else None
                        })
                    except (ValueError, TypeError): continue

        except Exception as e: print(f"[!] Error reading {filename}: {e}")

    # --- 5. COMBINE, CLEAN, AND SORT ---
    if all_data:
        print("\nMerging and calculating best prices...")
        master_df = pd.DataFrame(all_data)
        
        # Sort so the absolute cheapest price per gram is at the very top
        master_df = master_df.sort_values(by='Price_Per_Gram', ascending=True, na_position='last')
        
        # Deduplication
        master_df['Dedup_Key'] = master_df.apply(
            lambda x: x['Ligand_SMILES'] if x['Original_ID'] == 'Unknown ID' else x['Original_ID'], axis=1
        )
        
        original_count = len(master_df)
        master_df = master_df.drop_duplicates(subset=['Dedup_Key'], keep='first').copy()
        master_df = master_df.drop(columns=['Dedup_Key'])
        dedup_count = len(master_df)
        
        print(f"Cleaned up {original_count - dedup_count} redundant or more expensive listings.")
        
        # --- DATA GAPS REPORT ---
        # Find entries with a price but NO original ID
        unknown_id_count = len(master_df[(master_df['Original_ID'] == 'Unknown ID') & master_df['Price_Per_Gram'].notnull()])
        
        # Find entries with an original ID but NO price
        unpriced_id_count = len(master_df[(master_df['Original_ID'] != 'Unknown ID') & master_df['Price_Per_Gram'].isnull()])

        print("\n=== DATA GAPS REPORT ===")
        print(f"Priced but Unknown ID:  {unknown_id_count} (Vendor has it, but it couldn't map back to your files)")
        print(f"Known but Unpriced:     {unpriced_id_count} (In your files, but no valid price found in catalogs)")
        print("========================\n")

        # Format the numbers for readability
        master_df['Price_USD'] = master_df['Price_USD'].apply(lambda x: round(x, 2) if pd.notnull(x) else 'N/A')
        master_df['Price_Per_Gram'] = master_df['Price_Per_Gram'].apply(lambda x: round(x, 2) if pd.notnull(x) else 'N/A')
        
        # Save output
        output_name = os.path.join(script_dir, "MASTER_PRICING_SORTED.csv")
        master_df.to_csv(output_name, index=False)
        print(f"Success! {dedup_count} unique cheapest options saved to '{output_name}'.")

if __name__ == "__main__":
    process_pricing_files()