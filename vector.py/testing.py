import pandas as pd
import itertools
import os
import subprocess
import sys

# --- PATH CONFIGURATION ---
# Get the directory where this script (feature_vector.py) is located
BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# 1. Input: Point this to the 'conversion' folder to get your extracted CSVs
# If you want to process a specific file from the conversion folder:
INPUT_FILENAME = os.path.join(BASE_DIR, '..', 'conversion', 'extracted_P.falciparum-Table 1.csv')

# 2. Fasta: This is in the same folder as the script
FASTA_FILENAME = os.path.join(BASE_DIR, 'proteome.fasta') 

# 3. Output: Saving it in the current 'vector' folder
OUTPUT_FILENAME = os.path.join(BASE_DIR, 'processed_features.csv')

def load_proteome(fasta_path):
    if not os.path.exists(fasta_path):
        print(f"ERROR: Fasta file not found at {fasta_path}")
        return {}
    
    print(f"Loading {fasta_path}...")
    proteome = {}
    with open(fasta_path, 'r') as f:
        current_id, current_seq = "", []
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id: proteome[current_id] = "".join(current_seq)
                current_id = line[1:].split()[0].strip()
                current_seq = []
            else: current_seq.append(line)
        if current_id: proteome[current_id] = "".join(current_seq)
    print(f"Loaded {len(proteome)} protein sequences.")
    return proteome

def get_idr_score(protein_id, position, proteome_dict):
    pid = str(protein_id).strip()
    full_seq = proteome_dict.get(pid) or proteome_dict.get(pid.split('.')[0])
    
    if not full_seq: 
        return 0.5
    
    # Write temp file in the script's directory
    temp_path = os.path.join(BASE_DIR, "temp.seq")
    with open(temp_path, "w") as f: 
        f.write(f">temp\n{full_seq}")
    
    try:
        # We ensure we run iupred2a.py from the script's directory
        script_path = os.path.join(BASE_DIR, 'iupred2a.py')
        res = subprocess.run(['python', script_path, temp_path, 'short'], 
                             capture_output=True, text=True)
        
        for line in res.stdout.split('\n'):
            parts = line.split()
            if len(parts) >= 3 and parts[0] == str(position): 
                return float(parts[2])
    except Exception as e:
        pass
    return 0.5

def get_dipeptides(sequence):
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    dps = [''.join(p) for p in itertools.product(amino_acids, repeat=2)]
    counts = {dp: 0 for dp in dps}
    s = str(sequence).upper()
    if len(s) < 2: return [0.0] * 400
    for i in range(len(s) - 1):
        pair = s[i:i+2]
        if pair in counts: counts[pair] += 1
    return [counts[dp] / (len(s)-1) for dp in dps]

def main():
    proteome = load_proteome(FASTA_FILENAME)
    
    if not os.path.exists(INPUT_FILENAME):
        print(f"ERROR: Input CSV not found: {INPUT_FILENAME}")
        return

    # Note: Using header=None because 'testing3.py' saves without headers
    df = pd.read_csv(INPUT_FILENAME, header=None)
    df.columns = ['ID', 'Pos', 'Res', 'Seq']
    
    print(f"Processing {len(df)} rows from {os.path.basename(INPUT_FILENAME)}...")
    final_data = []
    
    for idx, row in df.iterrows():
        features = get_dipeptides(row['Seq'])
        score = get_idr_score(row['ID'], row['Pos'], proteome)
        features.append(score)
        
        # Adding some metadata so we know which row is which
        row_metadata = [row['ID'], row['Pos']]
        final_data.append(row_metadata + features)
        
        if (idx + 1) % 10 == 0:
            print(f"  Row {idx+1}/{len(df)} | ID: {row['ID']} | IDR Score: {score:.4f}")

    # Create column names: ID, Pos, 400 Dipeptides, and IDR_Score
    amino_acids = 'ACDEFGHIKLMNPQRSTVWY'
    dp_names = [''.join(p) for p in itertools.product(amino_acids, repeat=2)]
    cols = ['Protein_ID', 'Position'] + dp_names + ['IDR_Score']
    
    out_df = pd.DataFrame(final_data, columns=cols)
    out_df.to_csv(OUTPUT_FILENAME, index=False)
    
    temp_path = os.path.join(BASE_DIR, "temp.seq")
    if os.path.exists(temp_path): 
        os.remove(temp_path)
        
    print(f"\nSUCCESS! Created {OUTPUT_FILENAME}")

if __name__ == "__main__":
    main()