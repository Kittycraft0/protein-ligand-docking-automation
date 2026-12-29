# 8/27/2026

import re
import csv
from pathlib import Path

def main():
    # Define paths
    ligands_dir = Path("./Molecular_Dynamics/ligands")
    csv_path = Path("./pricingfinder/MASTER_PRICING_SORTED_UNCULLED.csv")
    output_file = Path("./Molecular_Dynamics/execution_order.txt")

    # Ensure the ligands directory exists
    if not ligands_dir.exists():
        print(f"[ERROR] Ligands directory not found at {ligands_dir}. Run setup first.")
        return

    # 1. Parse the CSV file into a dictionary for quick price lookups
    price_map = {}
    if csv_path.exists():
        with open(csv_path, 'r', encoding='utf-8') as f:
            reader = csv.reader(f)
            for row in reader:
                # Find the listname in the row (e.g. BDABMN.xaa_0754_model0)
                listname = None
                for cell in row:
                    if ".xaa_" in cell and "_model0" in cell:
                        listname = cell.strip()
                        break
                
                # If we found a listname, look for the price in the other columns
                if listname:
                    for cell in row:
                        if cell.strip() == listname:
                            continue
                        try:
                            # Strip out $ or commas just in case
                            clean_val = cell.replace('$', '').replace(',', '').strip()
                            price = float(clean_val)
                            price_map[listname] = price
                            break # Stop looking once we find the price
                        except ValueError:
                            continue
    else:
        print(f"[WARNING] Pricing CSV not found at {csv_path}. All conforming ligands will error to the bottom.")

    # 0a. Initialize our priority list. We will store tuples of (price, foldername)
    priority_queue = []

    # Regex to check for exactly 6 uppercase letters followed by 1 or more digits
    tranche_pattern = re.compile(r"^([A-Z]{6})(\d+)$")

    # 2. Go through each ligand folder
    for folder in ligands_dir.iterdir():
        if not folder.is_dir():
            continue
            
        truename = folder.name
        match = tranche_pattern.match(truename)

        # 3 (and 2a). If NOT specified by naming scheme [TRANCHE][id]
        if not match:
            # Put at top of list with price of 0
            priority_queue.append((0.0, truename))
            print(f"[INFO] Non-conforming name found: '{truename}'. Moving to TOP of the list (Priority price: 0).")
            continue

        # 2b. Construct the listname string
        tranche = match.group(1)
        ident = match.group(2)
        listname = f"{tranche}.xaa_{ident}_model0"

        # 2d. If listname is in csv list
        if listname in price_map:
            price = price_map[listname]
            priority_queue.append((price, truename))
        
        # 2c (and 3). If listname not in csv list
        else:
            # Put at end of priority queue forever (using infinity as the price)
            priority_queue.append((float('inf'), truename))
            print(f"[ERROR] Conforming name '{truename}' (listname: '{listname}') NOT found in pricing list! Moving to BOTTOM.")

    # Sort the queue: primarily by price (lowest first), secondarily by folder name alphabetically
    priority_queue.sort(key=lambda x: (x[0], x[1]))

    # 4. Output the list to the console
    print("\n--- FINAL ORDERED LIGAND LIST ---")
    for idx, (price, truename) in enumerate(priority_queue):
        display_price = "No Price (Error)" if price == float('inf') else f"${price:.2f}"
        print(f"{idx}: {truename} ({display_price})")

    # 5. Output the list to a file for the execution script to read
    # Writing just the folder names, line by line. 
    # A cache index of `n` will just read line `n`.
    with open(output_file, "w", encoding="utf-8") as f:
        for price, truename in priority_queue:
            f.write(f"{truename}\n")
            
    print(f"\nExecution order saved successfully to: {output_file}")

if __name__ == "__main__":
    main()