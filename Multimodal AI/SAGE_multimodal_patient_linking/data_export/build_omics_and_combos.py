"""Per-omic blocks (label-free) and the modality-combination files for the time-to-event analysis.
Run after build_patient_table.py. Inputs: cBioPortal export (Desktop), miRNA matrices (inputs/), embedding blocks written by build_patient_table.py.
Outputs: blocks/<block>.csv.gz (one per block, rows = patients that have the modality) and combos/<name>.csv.gz (411 rows, empty where a modality is missing),
manifest_combos.csv. Features are chosen by variance across all patients, never by outcome. Every block is standardised per column (omics only), then each
patient's block vector is scaled to unit length, so no block dominates a concatenation."""
import numpy as np, pandas as pd
from pathlib import Path
CB = Path.home()/"Desktop/blca_tcga_pub_2017"; OUT = Path(__file__).parent
(OUT/"blocks").mkdir(exist_ok=True); (OUT/"combos").mkdir(exist_ok=True)
clin = pd.read_csv(OUT/"clinical.csv"); PIDS = clin.patient_id.tolist()
N_TOP = {"gene_expression": 3000, "methylation": 3000, "mirna": 1500}

def pat(cols):  # primary tumour samples only, columns -> patient id
    keep = [c for c in cols if c.startswith("TCGA") and c[13:15] == "01"]
    return keep, [c[:12] for c in keep]

def from_cbio(fn, idcol="Hugo_Symbol"):
    d = pd.read_csv(CB/fn, sep="\t", low_memory=False)
    keep, p = pat(d.columns)
    m = d[[idcol]+keep].dropna(subset=[idcol]).drop_duplicates(idcol).set_index(idcol)
    m.columns = p
    return m.T.loc[~pd.Index(p).duplicated()].astype(float)

def top_var(m, k):
    m = m.loc[:, m.notna().mean() > 0.8]
    return m.loc[:, m.var().sort_values(ascending=False).index[:k]]

blocks = {}
g = from_cbio("data_mrna_seq_v2_rsem.txt"); blocks["gene_expression"] = top_var(np.log1p(g.clip(lower=0)), N_TOP["gene_expression"])
blocks["methylation"] = top_var(from_cbio("data_methylation_hm450.txt"), N_TOP["methylation"])
blocks["protein_rppa"] = from_cbio("data_rppa.txt", "Composite.Element.REF")
mi = pd.read_csv(OUT/"inputs/mirna_log1p_matrix.csv").drop_duplicates("PATIENT_ID").set_index("PATIENT_ID")
blocks["mirna"] = top_var(mi, N_TOP["mirna"])
mu = pd.read_csv(CB/"data_mutations.txt", sep="\t", usecols=["Hugo_Symbol","Variant_Classification","Tumor_Sample_Barcode"], low_memory=False)
mu = mu[mu.Tumor_Sample_Barcode.str[13:15] == "01"]
mu = mu[~mu.Variant_Classification.isin(["Silent","Intron","3'UTR","5'UTR","3'Flank","5'Flank","RNA","IGR","Splice_Region"])]
mu["p"] = mu.Tumor_Sample_Barcode.str[:12]
mm = pd.crosstab(mu.p, mu.Hugo_Symbol).clip(upper=1).astype(float)
blocks["mutation"] = mm.loc[:, mm.sum() >= 5]
for k in ["gene_expression","methylation","protein_rppa","mirna"]:   # fill the few missing cells with the column median
    blocks[k] = blocks[k].fillna(blocks[k].median())
for k, f in {"slide_uni2h": "embeddings_slide_uni2h.csv.gz", "text_gatortron": "embeddings_text_base_gatortron.csv.gz", "ct_radclip": "embeddings_ct_radclip.csv.gz"}.items():
    e = pd.read_csv(OUT/f).set_index("patient_id"); blocks[k] = e

def prep(k, m):
    m = m[m.index.isin(PIDS)]
    if k in ("slide_uni2h", "text_gatortron", "ct_radclip"): z = m               # embeddings: unit length only
    else: z = (m - m.mean()) / m.std().replace(0, 1)                              # omics: standardise columns
    return z.div(np.linalg.norm(z.values, axis=1).clip(min=1e-12), axis=0)
P = {k: prep(k, m) for k, m in blocks.items()}
rows = []
for k, m in blocks.items():
    m = m[m.index.isin(PIDS)]; m.round(5).reset_index().rename(columns={m.index.name or "index": "patient_id"}).to_csv(OUT/f"blocks/{k}.csv.gz", index=False)
    rows.append(dict(block=k, n_patients=len(m), n_features=m.shape[1], type="frozen foundation-model embedding" if k.startswith(("slide","text","ct")) else "raw features (not an embedding)"))
pd.DataFrame(rows).to_csv(OUT/"manifest_blocks.csv", index=False)

G, M, MI, R, MU, S, T, C = "gene_expression","methylation","mirna","protein_rppa","mutation","slide_uni2h","text_gatortron","ct_radclip"
ORDER = [G, M, MI, R, MU, S, T, C]
from itertools import combinations
COMBOS = {"+".join(c): list(c) for k in range(1, len(ORDER)+1) for c in combinations(ORDER, k)}   # all 255 non-empty subsets
import shutil; shutil.rmtree(OUT/"combos"); (OUT/"combos").mkdir()
man = []
for i, (name, bl) in enumerate(COMBOS.items(), 1):
    X = pd.concat([P[b].reindex(PIDS).add_prefix(f"{b}__") for b in bl], axis=1)
    has = pd.DataFrame({b: P[b].reindex(PIDS).notna().all(axis=1) for b in bl})
    X.insert(0, "patient_id", PIDS)
    X.round(5).to_csv(OUT/f"combos/{name}.csv.gz", index=False, compression={"method": "gzip", "compresslevel": 3})
    man.append(dict(combo_id=f"c{i:03d}", n_blocks=len(bl), combo=name, n_features=X.shape[1]-1, n_patients_complete=int(has.all(axis=1).sum()), n_patients_any=int(has.any(axis=1).sum())))
    if i % 25 == 0: print(i, "of", len(COMBOS), flush=True)
pd.DataFrame(man).to_csv(OUT/"manifest_combos.csv", index=False)
print(pd.DataFrame(rows).to_string(index=False)); print(len(man), "combinations")

# one has_<block> flag per block in the clinical sheet (replaces the three embedding-only flags written by build_patient_table.py)
clin = clin.drop(columns=[c for c in clin if c.startswith("has_")])
for k, m in blocks.items(): clin[f"has_{k}"] = clin.patient_id.isin(m.index)
clin.to_csv(OUT/"clinical.csv", index=False)
