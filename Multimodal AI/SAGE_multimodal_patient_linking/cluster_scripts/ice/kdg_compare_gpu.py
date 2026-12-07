"""Read-only: compare the second GPU run with the original run. Writes nothing."""
import glob, hashlib, json, os, re
import numpy as np

A = "/path/to/ice_scratch/knowing-doing-gap/results/probe"   # original
B = "/path/to/ice_scratch/kdg_repro/results_repro_gpu"       # second run
C = "/path/to/ice_scratch/kdg_repro/results/probe"           # committed (f7c9a8a): same CPU code as B
NUM = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
hashed = set()


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def load(d, f):
    hashed.add(f)
    x = json.load(open(f"{d}/{f}"))
    x = x["questions"] if isinstance(x, dict) else x
    return {r["id"]: r for r in x}


def pair(f):
    a, b = load(A, f), load(B, f)
    if set(a) != set(b):
        print(f"  WARNING id sets differ: only A {len(set(a)-set(b))}, only B {len(set(b)-set(a))}")
    return a, b, [i for i in a if i in b]


print("A (original):", A, "\nB (second):  ", B)
for d in (A, B):
    ri = json.load(open(f"{d}/run_info.json"))
    print({k: (v["precision"], v["gpu"], v["torch"], v["transformers"]) for k, v in ri.items()})
hashed.add("run_info.json")

print("\n(a) questions_probe_labeled.json")
a, b, ids = pair("questions_probe_labeled.json")
diff = np.array([b[i]["necessity_correct_count"] - a[i]["necessity_correct_count"] for i in ids])
need = [i for i in ids if a[i]["tool_needed"] != b[i]["tool_needed"]]
print(f"  ids {len(ids)}; correct_count differs {int((diff != 0).sum())} (max |change| {int(abs(diff).max())}); tool_needed differs {len(need)}")
print("  needed total A/B:", sum(a[i]["tool_needed"] for i in ids), sum(b[i]["tool_needed"] for i in ids), " flipped ids:", need[:20])

print("\n(b) necessity_runs_local.json")
a, b, ids = pair("necessity_runs_local.json")
print(f"  identical answer lists: {sum(a[i]['answers'] == b[i]['answers'] for i in ids)} of {len(ids)}; "
      f"identical as multisets: {sum(sorted(map(str, a[i]['answers'])) == sorted(map(str, b[i]['answers'])) for i in ids)}")

print("\n(c) behaviour")
for f in ("action_local_baseline.json", "action_local_intervention.json"):
    a, b, ids = pair(f)
    ch = [i for i in ids if a[i]["tool_called"] != b[i]["tool_called"]]
    print(f"  {f}: tool_called differs {len(ch)} {ch[:20]}; raw_choice identical {sum(a[i]['raw_choice'] == b[i]['raw_choice'] for i in ids)} of {len(ids)}; "
          f"calls A/B {sum(a[i]['tool_called'] for i in ids)}/{sum(b[i]['tool_called'] for i in ids)}")

print("\n(d) activations, last_token. rel = ||B-A|| / ||A|| per question; cos = cosine similarity per question")
for f in ("activations.npz", "activations_intervention.npz"):
    hashed.add(f)
    with np.load(f"{A}/{f}", allow_pickle=False) as za, np.load(f"{B}/{f}", allow_pickle=False) as zb:
        ia, ib = za["ids"], zb["ids"]
        print(f"  {f}: ids equal {bool(np.array_equal(ia, ib))}")
        print("    meta equal:", str(za["meta"]) == str(zb["meta"]))
        x, y = za["last_token"], zb["last_token"]
        print("    shapes", x.shape, y.shape, " last_token bit-identical:", bool(np.array_equal(x, y)),
              " mean_pool bit-identical:", bool(np.array_equal(za["mean_pool"], zb["mean_pool"])))
    if not np.array_equal(ia, ib) or x.shape != y.shape:
        print("    SKIP per-layer comparison: ids or shapes differ")
        continue
    worst = (0.0, -1, -1)
    mincos = (2.0, -1, -1)
    for L in range(x.shape[0]):
        p, q = x[L].astype(np.float64), y[L].astype(np.float64)
        np_, nq = np.linalg.norm(p, axis=1), np.linalg.norm(q, axis=1)
        rel = np.linalg.norm(q - p, axis=1) / np.maximum(np_, 1e-12)
        cos = (p * q).sum(1) / np.maximum(np_ * nq, 1e-12)
        print(f"    layer {L:2d}: rel median {np.median(rel):.3e} max {rel.max():.3e}  min cos {cos.min():.8f}")
        if rel.max() > worst[0]:
            worst = (float(rel.max()), L, str(ia[int(rel.argmax())]))
        if cos.min() < mincos[0]:
            mincos = (float(cos.min()), L, str(ia[int(cos.argmin())]))
    print(f"    WORST rel {worst}  MIN cos {mincos}  (value, layer, id)")

print("\n(e) CPU-stage outputs. vs original = old analysis code for knowing_doing*.json and summary.md;"
      " vs committed = same code as B")
pats = ("probe_layer_curve*.csv", "probe_nested*.json", "oof_*.csv", "knowing_doing*.json", "knowing_doing*.csv", "calibration*.csv", "summary.json", "summary.md")
names = sorted({os.path.basename(p) for d in (A, B) for pat in pats for p in glob.glob(f"{d}/{pat}")})
for f in names:
    hashed.add(f)
    for label, d in (("original", A), ("committed", C)):
        if not (os.path.exists(f"{d}/{f}") and os.path.exists(f"{B}/{f}")):
            print(f"  {f} vs {label}: MISSING"); continue
        s, t = open(f"{d}/{f}").read().splitlines(), open(f"{B}/{f}").read().splitlines()
        if s == t:
            print(f"  {f} vs {label}: identical"); continue
        m, same = 0.0, len(s) == len(t)
        nd = 0
        for u, v in zip(s, t):
            nd += u != v
            p, q = NUM.findall(u), NUM.findall(v)
            if len(p) != len(q):
                same = False
                continue
            m = max([m] + [abs(float(i) - float(j)) for i, j in zip(p, q)])
        print(f"  {f} vs {label}: DIFFERS, lines {len(s)}/{len(t)}, {nd} differ" +
              (f", largest numeric difference {m:.6g}" if same else ", layout differs (numeric diff not comparable)"))

print("\n(f) sha256 (A original / B second)")
for f in sorted(hashed):
    print(" ", f, *(sha(f"{d}/{f}") if os.path.exists(f"{d}/{f}") else "MISSING" for d in (A, B)))
