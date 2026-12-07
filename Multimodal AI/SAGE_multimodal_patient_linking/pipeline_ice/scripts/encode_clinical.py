import os
import torch
import pandas as pd
from tqdm import tqdm
from transformers import AutoTokenizer, AutoModel

# 1. Environment & Directories
os.environ["HF_HOME"] = os.path.expanduser("~/scratch/cache/huggingface")
CLINICAL_FILE = os.path.expanduser("~/scratch/TCGA-BLCA/blca_tcga_pub_2017/data_clinical_patient.txt")
OUTPUT_DIR = os.path.expanduser("~/scratch/embeddings/clinical")
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"

print(f"Using device: {DEVICE}")

# 2. Load Clinical Data
# cBioPortal files typically contain multiple header rows starting with '#'
df = pd.read_csv(CLINICAL_FILE, sep="\t", comment="#")
print(f"Loaded clinical data for {len(df)} patients.")

# 3. Load GatorTron-base
model_id = "UFNLP/gatortron-base"
print("Loading tokenizer and model...")
tokenizer = AutoTokenizer.from_pretrained(model_id)
model = AutoModel.from_pretrained(model_id).to(DEVICE)
model.eval()

# 4. Formulate Patient Clinical Narratives
def create_narrative(row):
    narrative_parts = []
    for col, val in row.items():
        if pd.notna(val) and str(val).strip() != "":
            clean_col = col.replace("_", " ").title()
            narrative_parts.append(f"{clean_col}: {val}")
    return ". ".join(narrative_parts)

embeddings = {}

# 5. Extraction Loop
print("Generating patient embeddings...")
with torch.no_grad():
    for _, row in tqdm(df.iterrows(), total=len(df)):
        patient_id = row["PATIENT_ID"]
        text = create_narrative(row)
        
        inputs = tokenizer(
            text, 
            return_tensors="pt", 
            padding=True, 
            truncation=True, 
            max_length=512
        ).to(DEVICE)
        
        outputs = model(**inputs)
        
        # Extract [CLS] token embedding (1024-dim for GatorTron-base)
        cls_rep = outputs.last_hidden_state[:, 0, :].squeeze(0).cpu()
        embeddings[patient_id] = cls_rep

# 6. Save Artifacts
output_path = os.path.join(OUTPUT_DIR, "gatortron_patient_embeddings.pt")
torch.save(embeddings, output_path)
print(f"Successfully saved {len(embeddings)} patient embeddings to: {output_path}")

# Quick verification of tensor shape
sample_key = next(iter(embeddings))
print(f"Sample Patient ({sample_key}) vector shape: {embeddings[sample_key].shape}")
