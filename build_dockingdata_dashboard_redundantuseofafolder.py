# 7/20/2026

import os
import glob
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw

# ==========================================
# CONFIGURATION
# ==========================================
PRICING_CSV_PATH = "pricingfinder/MASTER_PRICING_SORTED.csv"
SCORES_DIR = "dock/results/scores"
OUTPUT_HTML_PATH = "dashboard_generated.html"
IMAGES_DIR = "molecule_images" 
ABA_LIGAND_ID = "ligand_ABA" 

COL_ID = "Original_ID"       
COL_SMILES = "Ligand_SMILES"  # Changed from "SMILES"
COL_PRICE = "Price_Per_Gram"
COL_VENDOR = "Vendor_Name"    # Changed from "Vendor"
COL_PACK = "Pack_Size"
COL_CATALOG = "Vendor_ID"     # Changed from "Catalog_ID"

# ==========================================
# HTML TEMPLATES
# ==========================================
HTML_HEAD = """<!DOCTYPE html>
<html>
<head>
    <title>Universal ABA Analogue Docking Dashboard</title>
    <style>
        body { font-family: 'Segoe UI', sans-serif; background: #f4f7f6; padding: 20px; }
        .grid-container { display: grid; grid-template-columns: repeat(auto-fill, minmax(340px, 1fr)); gap: 20px; }
        .card { background: white; border-radius: 8px; padding: 15px; box-shadow: 0 4px 6px rgba(0,0,0,0.1); 
                display: flex; flex-direction: column; align-items: center; transition: 0.2s; border: 2px solid transparent; }
        .card.missing-price { border-color: #ff9800; }
        .mol-img { width: 250px; height: 200px; object-fit: contain; margin-bottom: 10px; }
        .info { width: 100%; text-align: left; border-top: 1px solid #eee; padding-top: 10px; font-size: 0.9em; }
        .title { font-size: 1.1em; font-weight: bold; color: #1a237e; margin-bottom: 5px; text-align: center; word-break: break-all; }
        .price { font-size: 1.1em; font-weight: bold; color: #2e7d32; margin-bottom: 8px;}
        .meta { margin-bottom: 10px; color: #555; }
        .scores { background: #fff; padding: 0; border-radius: 4px; border: 1px solid #e0e0e0; overflow: hidden; }
        .score-item { display: flex; justify-content: space-between; padding: 4px 8px; border-bottom: 1px solid #eee; align-items: center; }
        .score-item:last-child { border-bottom: none; }
        .score-diff { font-size: 0.85em; font-weight: bold; margin-left: 10px; }
        .error-text { color: #888; font-style: italic; font-size: 0.9em; margin-bottom: 10px; height: 200px; display: flex; align-items: center; justify-content: center; }
    </style>
</head>
<body>
    <h1 style="text-align: center; color: #333;">Universal ABA Analogue Docking Dashboard</h1>
    <p style="text-align: center; color: #666;" id="scale-info"></p>
    <div class="grid-container">
"""

HTML_FOOT = """
    </div>
</body>
</html>
"""

def clean_docked_name(raw_name):
    """Strips common Vina suffixes to extract the base ligand name."""
    clean = raw_name.split('.xaa')[0].split('_model')[0]
    return clean.strip()

def generate_molecule_image(smiles, output_path, size=(300, 240)):
    """Parses SMILES with RDKit and renders a 2D depiction to disk as PNG."""
    if not smiles or str(smiles).lower() == "nan" or not smiles.strip():
        return False
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return False
        Draw.MolToFile(mol, output_path, size=size)
        return True
    except Exception as e:
        print(f"Error rendering SMILES '{smiles}': {e}")
        return False

def parse_docking_scores():
    """Reads all docking scores line-by-line."""
    ligand_scores = {}
    score_files = glob.glob(os.path.join(SCORES_DIR, "scores_*.csv"))
    
    for file in score_files:
        try:
            protein_name = os.path.basename(file).replace("scores_", "").replace("_DOCK.csv", "")
            with open(file, 'r', encoding='utf-8') as f:
                for line in f:
                    parts = [p.strip() for p in line.split(',')]
                    if len(parts) >= 2:
                        try:
                            score = float(parts[0])
                            lig_id = parts[1]
                            
                            if lig_id not in ligand_scores:
                                ligand_scores[lig_id] = {}
                            ligand_scores[lig_id][protein_name] = score
                        except ValueError:
                            continue
        except Exception as e:
            print(f"Could not parse {file}: {e}")
            
    return ligand_scores

def get_universal_baseline(scores_dict):
    """Calculates the absolute maximum distance from ABA across ALL proteins and ligands."""
    aba_scores = scores_dict.get(ABA_LIGAND_ID, {})
    global_max_diff = 0.0
    
    if not aba_scores:
        print(f"Warning: Baseline ligand '{ABA_LIGAND_ID}' not found in scores. Colors will be disabled.")
        return aba_scores, 0.0

    for lig_id, scores in scores_dict.items():
        if lig_id == ABA_LIGAND_ID:
            continue
        for prot, score in scores.items():
            if prot in aba_scores:
                diff = score - aba_scores[prot]
                if abs(diff) > global_max_diff:
                    global_max_diff = abs(diff)
                    
    return aba_scores, global_max_diff

def get_gradient_color(diff, global_max_diff):
    """Returns an RGBA string based on the UNIVERSAL distance from ABA."""
    if global_max_diff == 0:
        return "transparent"

    intensity = abs(diff) / global_max_diff 
    alpha = 0.1 + (intensity * 0.7) 
    
    if diff < 0: # More negative than ABA -> GREEN
        return f"rgba(76, 175, 80, {alpha:.2f})"
    elif diff > 0: # More positive than ABA -> RED
        return f"rgba(244, 67, 54, {alpha:.2f})"
        
    return "transparent"

def generate_dashboard():
    # Ensure images output directory exists
    os.makedirs(IMAGES_DIR, exist_ok=True)

    print("Parsing docking scores...")
    scores_dict = parse_docking_scores()
    
    if not scores_dict:
        print("Warning: No docking scores found.")
        return

    print("Calculating UNIVERSAL ABA baselines and color scale...")
    aba_scores, global_max_diff = get_universal_baseline(scores_dict)
    print(f"--> Global Maximum Difference Anchor: ±{global_max_diff:.4f}")

    print("Parsing pricing data...")
    pricing_df = pd.DataFrame()
    try:
        pricing_df = pd.read_csv(PRICING_CSV_PATH)
        if COL_ID in pricing_df.columns:
            pricing_df[COL_ID] = pricing_df[COL_ID].astype(str).str.strip()
    except Exception as e:
        print(f"Error loading pricing CSV: {e}")

    html_content = HTML_HEAD.replace(
        'id="scale-info"></p>', 
        f'id="scale-info">Maximum scale normalized to: ±{global_max_diff:.2f} kcal/mol</p>'
    )

    print("Generating structure images and dashboard elements...")
    for raw_docked_id, scores in scores_dict.items():
        if raw_docked_id == ABA_LIGAND_ID:
            continue 
            
        clean_id = clean_docked_name(raw_docked_id)
        match_row = None

        if not pricing_df.empty and COL_ID in pricing_df.columns:
            for _, row in pricing_df.iterrows():
                pid = str(row[COL_ID])
                if pid == clean_id or pid in raw_docked_id:
                    match_row = row
                    break

        # Extract SMILES and build image path
        smiles = ""
        if match_row is not None:
            smiles = str(match_row.get(COL_SMILES, "")).strip()
        
        image_filename = f"{clean_id}.png"
        image_path = os.path.join(IMAGES_DIR, image_filename)
        
        # Render PNG image via RDKit
        has_image = generate_molecule_image(smiles, image_path)
        
        if has_image:
            img_html = f'<img src="{IMAGES_DIR}/{image_filename}" alt="{clean_id}" class="mol-img" />'
        else:
            err_msg = "Corrupted SMILES string" if smiles else "No SMILES provided"
            img_html = f'<div class="error-text">{err_msg}</div>'

        # Build scores HTML
        scores_html = ""
        for prot, score in sorted(scores.items()):
            aba_score = aba_scores.get(prot)
            diff_text = ""
            bg_color = "transparent"
            
            if aba_score is not None:
                diff = score - aba_score
                bg_color = get_gradient_color(diff, global_max_diff)
                sign = "+" if diff > 0 else ""
                diff_text = f'<span class="score-diff" style="color: {"#8b0000" if diff > 0 else "#006400"}">(Δ {sign}{diff:.2f})</span>'
            
            scores_html += f"""
            <div class="score-item" style="background-color: {bg_color};">
                <span>{prot}:</span>
                <span><b>{score}</b> {diff_text}</span>
            </div>
            """

        if match_row is not None:
            price = str(match_row.get(COL_PRICE, "N/A"))
            vendor = str(match_row.get(COL_VENDOR, "Unknown"))
            
            try:
                price_display = f"${float(price):.2f} / g"
            except ValueError:
                price_display = price

            card = f"""
            <div class="card">
                <div class="title">{clean_id} <br><span style="font-size: 0.7em; color: gray;">({raw_docked_id})</span></div>
                {img_html}
                <div class="info">
                    <div class="price">Price: {price_display}</div>
                    <div class="meta"><b>Vendor:</b> {vendor}</div>
                    <div class="scores">
                        <div style="font-size: 0.85em; text-transform: uppercase; padding: 4px 8px; color: #666;"><b>Binding vs ABA</b></div>
                        {scores_html}
                    </div>
                </div>
            </div>
            """
        else:
            card = f"""
            <div class="card missing-price">
                <div class="title">{clean_id} <br><span style="font-size: 0.7em; color: gray;">({raw_docked_id})</span></div>
                {img_html}
                <div class="info">
                    <div class="price" style="color: orange;">Price: Not in CSV</div>
                    <div class="scores">
                        <div style="font-size: 0.85em; text-transform: uppercase; padding: 4px 8px; color: #666;"><b>Binding vs ABA</b></div>
                        {scores_html}
                    </div>
                </div>
            </div>
            """
            
        html_content += card

    html_content += HTML_FOOT

    with open(OUTPUT_HTML_PATH, "w", encoding="utf-8") as f:
        f.write(html_content)

    print(f"Dashboard generated successfully!")
    print(f"--> HTML dashboard saved to: {os.path.abspath(OUTPUT_HTML_PATH)}")
    print(f"--> Molecule images saved to: {os.path.abspath(IMAGES_DIR)}/")

if __name__ == "__main__":
    generate_dashboard()