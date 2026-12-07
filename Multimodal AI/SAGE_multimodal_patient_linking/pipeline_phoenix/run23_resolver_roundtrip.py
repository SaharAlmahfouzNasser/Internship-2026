"""Run 23: round trip of run 22 entity IDs through SAGE's own node resolver.

Rules: run23_resolver_roundtrip_plan.md (Final version). Replicates
GraphReasoning.graph_tools.generate_node_embeddings / find_best_fitting_node_list:
BGE-large, last hidden state averaged over every token (special tokens included),
no normalisation, cosine similarity over the giant component's node-ID strings.

Usage (ICE):
  python run23_resolver_roundtrip.py --graph <graphml> --map_dir <run22 v1.1 release> --out <dir> [--smoke]
"""
import argparse, hashlib, json, os, pickle, random, sys, time
from pathlib import Path
import numpy as np, pandas as pd, networkx as nx, torch
from transformers import AutoTokenizer, AutoModel

sys.path.insert(0, str(Path(__file__).resolve().parent))
import safe_io

MODEL = "BAAI/bge-large-en-v1.5"
SEED = 20261128
STRICT = {"exact", "phospho_exact", "relation", "curated"}
REL_PHRASE = {"has_mutation": "{} mutation", "has_deep_deletion": "{} deep deletion",
              "has_amplification": "{} amplification"}

ap = argparse.ArgumentParser()
ap.add_argument("--graph", required=True); ap.add_argument("--map_dir", required=True)
ap.add_argument("--out", required=True); ap.add_argument("--smoke", action="store_true")
ap.add_argument("--batch", type=int, default=256)
a = ap.parse_args()
OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
dev = "cuda" if torch.cuda.is_available() else "cpu"
t0 = time.time()

# 1. graph exactly as run_pipeline.py: read_graphml -> giant component -> undirected view
G = nx.read_graphml(a.graph)
cc = max(nx.connected_components(G if not G.is_directed() else G.to_undirected()), key=len)
G = nx.Graph(G.subgraph(cc).copy())
nodes = list(G.nodes())
print("giant component", len(nodes), G.number_of_edges(), flush=True)
if not a.smoke:
    assert len(nodes) == 36431, len(nodes)

from huggingface_hub import snapshot_download
from transformers import AutoConfig
# only config/tokenizer JSON + safetensors weights: no pickle file is downloaded or unpickled
MPATH = Path(snapshot_download(MODEL, allow_patterns=["*.json", "vocab.txt", "model.safetensors"]))
rev = MPATH.name  # snapshots/<commit hash>


def read_safetensors(p):
    """Minimal safetensors reader (8-byte header length, JSON header, raw little-endian tensors)."""
    raw = open(p, "rb").read()
    n = int.from_bytes(raw[:8], "little"); hdr = json.loads(raw[8:8 + n]); base = 8 + n
    dt = {"F32": np.float32, "F16": np.float16, "I64": np.int64}
    sd = {}
    for k, v in hdr.items():
        if k == "__metadata__":
            continue
        s, e = v["data_offsets"]
        arr = np.frombuffer(raw[base + s:base + e], dtype=dt[v["dtype"]]).reshape(v["shape"])
        sd[k[5:] if k.startswith("bert.") else k] = torch.from_numpy(arr.astype(np.float32 if v["dtype"] != "I64" else np.int64))
    return sd


SD = read_safetensors(MPATH / "model.safetensors")


def load_model():
    cfg = AutoConfig.from_pretrained(MPATH)
    try:
        m = AutoModel.from_config(cfg, attn_implementation="eager")
    except TypeError:  # older transformers: BERT attention is eager only
        m = AutoModel.from_config(cfg)
    missing, unexpected = m.load_state_dict(SD, strict=False)
    missing = [k for k in missing if not k.endswith("position_ids")]
    unexpected = [k for k in unexpected if not k.endswith("position_ids")]
    assert not missing and not unexpected, (missing, unexpected)
    return m.float().eval()


tok = AutoTokenizer.from_pretrained(MPATH)
mdl = load_model()


def sage_embed_one(text, m):
    """Verbatim SAGE pooling (graph_tools.py generate_node_embeddings / find_best_fitting_node_list)."""
    inputs = tok(str(text), return_tensors="pt")
    with torch.no_grad():
        out = m(**inputs)
    return out.last_hidden_state.mean(dim=1).detach().cpu().numpy().flatten()


@torch.no_grad()
def embed(texts, m, device):
    """Batched; attention-mask mean == SAGE's unbatched mean over all tokens incl. [CLS]/[SEP]."""
    order = np.argsort([len(t) for t in texts])
    res = np.zeros((len(texts), m.config.hidden_size), dtype=np.float32)
    for i in range(0, len(texts), a.batch):
        idx = order[i:i + a.batch]
        enc = tok([str(texts[j]) for j in idx], return_tensors="pt", padding=True).to(device)
        h = m(**enc).last_hidden_state
        mask = enc["attention_mask"].unsqueeze(-1).to(h.dtype)
        res[idx] = ((h * mask).sum(1) / mask.sum(1)).float().cpu().numpy()
    return res


mdl_dev = mdl.to(dev)
if a.smoke:
    rng0 = random.Random(SEED); nodes_e = rng0.sample(nodes, 2000)
else:
    nodes_e = nodes
E = embed(nodes_e, mdl_dev, dev)
print(f"embedded {len(nodes_e)} nodes in {time.time()-t0:.0f}s on {dev}", flush=True)
En = E / np.linalg.norm(E, axis=1, keepdims=True)
node_idx = {n: i for i, n in enumerate(nodes_e)}

# 2. replication check: 200 random nodes, SAGE's own function on CPU vs batched device embedding
mdl_cpu = load_model() if dev != "cpu" else mdl
rng = random.Random(SEED)
chk = rng.sample(nodes_e, 200)
cos_chk, absdiff = [], []
for n in chk:
    v = sage_embed_one(n, mdl_cpu)
    w = E[node_idx[n]]
    cos_chk.append(float(v @ w / np.linalg.norm(v) / np.linalg.norm(w)))
    absdiff.append(float(np.abs(v - w).max()))
cos_chk = np.array(cos_chk)
print("replication cosine min", cos_chk.min(), flush=True)

import re
def extract_keywords(sentence, max_k=3):
    """Verbatim copy of HypothesisGeneration/utils.py:2522 extract_keywords."""
    toks = re.findall(r"[A-Za-z0-9+\-_/]+", sentence.lower())
    stop = {"the", "a", "an", "and", "or", "of", "to", "in", "on", "for",
            "with", "between", "from", "into", "as", "by"}
    cand = [t for t in toks if t not in stop and len(t) > 2]
    uniq, seen = [], set()
    for t in cand:
        if t not in seen:
            uniq.append(t); seen.add(t)
    uniq.sort(key=len, reverse=True)
    return uniq[:max_k]
TEMPLATE = "Discover research idea between {} and bladder cancer"

# 3. queries
REL = Path(a.map_dir); tag = REL.name
ents = pd.read_csv(REL / f"{tag}_entities.csv")
mp = pd.read_csv(REL / f"{tag}_entity_kg_map.csv")
prim = mp[mp.is_primary].set_index("entity")
same = mp[mp.tier.isin(STRICT)].groupby("entity").kg_node_id.agg(set).to_dict()
allmapped = mp.groupby("entity").kg_node_id.agg(set).to_dict()
Q = []
for _, r in ents.iterrows():
    e = r.entity
    p = prim.loc[e] if e in prim.index else None
    base = dict(entity=e, entity_type=r.entity_type, non_input=bool(r.non_input),
                primary=None if p is None else p.kg_node_id,
                primary_tier=None if p is None else p.tier,
                added_from_audit=False if p is None else bool(p.added_from_audit),
                primary_degree=None if p is None else int(p.kg_degree))
    if p is not None:
        Q.append({**base, "form": "pin", "query": p.kg_node_id})
        Q.append({**base, "form": "name", "query": p.kg_name})
    Q.append({**base, "form": "entity", "query": e})
    phrases = [e]
    if r.non_input:
        rels = str(r.relations).split()
        for rl in rels:
            if rl in REL_PHRASE:
                Q.append({**base, "form": "relation", "query": REL_PHRASE[rl].format(e), "relation": rl})
                phrases.append(REL_PHRASE[rl].format(e))
    for ph in phrases:
        for tk in extract_keywords(TEMPLATE.format(ph), max_k=5):
            Q.append({**base, "form": "sentence_token", "query": tk, "sentence": TEMPLATE.format(ph)})
Q = pd.DataFrame(Q)
qtexts = Q["query"].tolist()
QE = embed(qtexts, mdl_dev, dev)
QEn = QE / np.linalg.norm(QE, axis=1, keepdims=True)
S = QEn @ En.T
top = np.argsort(-S, axis=1)[:, :5]
for k in range(5):
    Q[f"top{k+1}"] = [nodes_e[j] for j in top[:, k]]
    Q[f"sim{k+1}"] = S[np.arange(len(Q)), top[:, k]].round(5)
Q["margin"] = (Q.sim1 - Q.sim2).round(5)
deg = dict(G.degree())
Q["top1_degree"] = [deg[t] for t in Q.top1]
Q["top1_type"] = [t.split("||", 1)[1] if "||" in t else "" for t in Q.top1]
Q["primary_reachable"] = [isinstance(p, str) and p in node_idx for p in Q.primary]
Q["hit_primary"] = [t == p for t, p in zip(Q.top1, Q.primary)]
Q["hit_same_entity"] = [t in same.get(e, set()) for t, e in zip(Q.top1, Q.entity)]
Q["hit_any_mapped"] = [t in allmapped.get(e, set()) for t, e in zip(Q.top1, Q.entity)]
Q["primary_in_top5"] = [p in {r.top1, r.top2, r.top3, r.top4, r.top5} if isinstance(p, str) else False
                        for p, (_, r) in zip(Q.primary, Q.iterrows())]

# 4. CPU top-1 agreement with SAGE's own scoring loop (scipy cosine over unnormalised vectors)
from scipy.spatial.distance import cosine
cpu_rows = rng.sample(range(len(Q)), min(200, len(Q)))
agree, disagree = [], []
for i in cpu_rows:
    kv = sage_embed_one(qtexts[i], mdl_cpu)
    sims = 1 - np.array([cosine(kv, E[j]) for j in range(len(nodes_e))])
    ok = nodes_e[int(np.argmax(sims))] == Q.top1.iat[i]
    agree.append(ok)
    if not ok:
        disagree.append(dict(query=qtexts[i], gpu_top1=Q.top1.iat[i], cpu_top1=nodes_e[int(np.argmax(sims))], margin=float(Q.margin.iat[i])))

# 5. self-resolution of every node ID (chunked)
Et = torch.from_numpy(En).to(dev)
self_top = np.empty(len(nodes_e), dtype=np.int64)
for i in range(0, len(nodes_e), 2048):
    self_top[i:i + 2048] = (Et[i:i + 2048] @ Et.T).argmax(1).cpu().numpy()
self_fail = [dict(node=nodes_e[i], resolves_to=nodes_e[j]) for i, j in enumerate(self_top) if i != j]
safe_io.write_csv(pd.DataFrame(self_fail, columns=["node", "resolves_to"]), OUT / "self_resolution_failures.csv", index=False)
gate = bool(cos_chk.min() >= 0.9999 and all(d["margin"] < 1e-3 for d in disagree))
import transformers
manifest = dict(gate_pass=gate, replication_absdiff_max=float(max(absdiff)), cpu_disagreements=disagree,
                self_resolution=f"{len(nodes_e)-len(self_fail)}/{len(nodes_e)}", transformers=transformers.__version__,
                tokenizer_lowercases=bool(tok("FGFR3")["input_ids"] == tok("fgfr3")["input_ids"]),model=MODEL, model_revision=rev, device=dev, torch=torch.__version__, n_nodes=len(nodes_e),
                n_edges=G.number_of_edges(), graph_md5=hashlib.md5(open(a.graph, "rb").read()).hexdigest(),
                map_release=tag, replication_cos_min=float(cos_chk.min()), replication_cos_mean=float(cos_chk.mean()),
                cpu_top1_agreement=f"{sum(agree)}/{len(agree)}", smoke=a.smoke, seconds=round(time.time() - t0),
                code_md5=hashlib.md5(open(__file__, "rb").read()).hexdigest())
safe_io.write_csv(Q, OUT / "resolver_queries.csv", index=False)
safe_io.dump_json(manifest, OUT / "manifest.json", indent=1)
if not a.smoke:
    # SAGE's cache format: {node: (1, 1024) float array}, name as run_pipeline.py expects
    emb = {n: E[i][None, :] for i, n in enumerate(nodes_e)}
    tmp = OUT / f"embeddings-bladder_cancer_kg_latest-bge_large_en_v1.5.run23_{dev}.pkl.tmp"
    with open(tmp, "wb") as f:
        pickle.dump(emb, f)
    os.replace(tmp, OUT / f"embeddings-bladder_cancer_kg_latest-bge_large_en_v1.5.run23_{dev}.pkl")
print(json.dumps(manifest, indent=1))
print(Q.groupby("form")[["hit_primary", "hit_same_entity", "primary_in_top5"]].mean().round(3))
