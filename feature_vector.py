import pandas as pd
import itertools
import os
import subprocess

INPUT_FILENAME = 'dataset_independent.csv'
FASTA_FILENAME = 'proteome.fasta' 
OUTPUT_FILENAME = 'processed_features.csv'

def load_proteome(fasta_path):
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
    if not full_seq: return 0.5
    
    with open("temp.seq", "w") as f: f.write(f">temp\n{full_seq}")
    try:
        res = subprocess.run(['python', 'iupred2a.py', 'temp.seq', 'short'], capture_output=True, text=True)
        for line in res.stdout.split('\n'):
            parts = line.split()
            if len(parts) >= 3 and parts[0] == str(position): return float(parts[2])
    except: pass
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
    df = pd.read_csv(INPUT_FILENAME, header=None)
    df.columns = ['ID', 'Pos', 'Res', 'Seq'] + [f'L_{i}' for i in range(len(df.columns)-4)]
    
    print(f"Processing {len(df)} rows...")
    final_data = []
    for idx, row in df.iterrows():
        features = get_dipeptides(row['Seq'])
        score = get_idr_score(row['ID'], row['Pos'], proteome)
        features.append(score)
        final_data.append(features)
        if (idx + 1) % 50 == 0:
            print(f"  Row {idx+1}/{len(df)} | ID: {row['ID']} | Score: {score}")

    pd.DataFrame(final_data).to_csv(OUTPUT_FILENAME, index=False)
    if os.path.exists("temp.seq"): os.remove("temp.seq")
    print(f"\nSUCCESS! Created {OUTPUT_FILENAME}")

if __name__ == "__main__":
    main()