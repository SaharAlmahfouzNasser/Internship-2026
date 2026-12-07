"""Run 22: map entity-link entities (el_blca_v1_20261127) to SAGE KG node IDs.

Rules: run22_kg_mapping_plan.md, "Final version". Node ID = "name||Type" (SAGE's pin form).
Writes the long mapping table, an entities copy with kg_node_id filled, the blinded audit sheets
and a manifest. The audit itself is rated separately (run22_score_audit.py).
"""
import hashlib, json, os, re, sys, unicodedata
from pathlib import Path
import numpy as np, pandas as pd, networkx as nx

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sage_phoenix_notebooks"))
import safe_io

V11 = os.environ.get("R22_VERSION", "1") == "1.1"
VERSION = "kg_map_blca_v1.1_20261128" if V11 else "kg_map_blca_v1_20261128"
RULE_VERSION = "run22 v1.1 amendment 2026-11-28" if V11 else "run22 final 2026-11-28"
EL = ROOT / "phoenix_results/run21/el_blca_v1_20261127"
KG = ROOT / "external/sage_repo/UI/default_graphs/bladder_cancer_kg_latest.graphml"
OUT = ROOT / "phoenix_results/run22" / VERSION
OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(0)

MOLECULAR = {"Gene", "Protein", "Enzyme", "Receptor", "Transcript", "RNA", "Biomarker", "Marker",
             "Antigen", "Molecule", "Cytokine", "Hormone"}
RELATION_TYPES = {"Mutation", "Variant", "Gene", "Process"}
GENE_FIX = {"GUSP4": "DUSP4", "IGFR1": "IGF1R", "MRE11A": "MRE11"}
ENTITY_GENE_FIX = {"NF-kB-p65_pS536": ["RELA"]}
if V11:  # pre-registered class: source-label corrections
    ENTITY_GENE_FIX.update({"PDK1": ["PDPK1"], "PDK1_pS241": ["PDPK1"], "AMPK_alpha": ["PRKAA1", "PRKAA2"],
                            "AMPK_pT172": ["PRKAA1", "PRKAA2"], "JNK_pT183_pY185": ["MAPK8", "MAPK9", "MAPK10"]})
AUDIT_ALIASES = {"RB1": ["RB"], "ERBB2": ["Erb-B2 Receptor Tyrosine Kinase 2"], "RPS6": ["ribosomal protein S6"],
                 "RPS6KB1": ["S6K1", "P70 S6 kinase"], "PRKAA1": ["AMPKalpha1"]} if V11 else {}
FAMILY_AB = {"Akt", "Akt_pS473", "Akt_pT308", "GSK3-alpha-beta", "GSK3-alpha-beta_pS21_S9", "GSK3_pS9",
             "MAPK_pT202_Y204", "PI3K-p85", "Rab11", "ACC_pS79", "PKC-pan_BetaII_pS660"}
ALIASES = {
    "TP53": ["p53"], "CD274": ["PD-L1", "B7-H1"], "PDCD1": ["PD-1"], "CTLA4": ["CTLA-4"],
    "ERBB2": ["HER2", "HER-2", "HER2/neu", "neu"], "ERBB3": ["HER3"],
    "CDKN2A": ["p16", "p16INK4a", "p14ARF"], "CDKN1A": ["p21", "p21WAF1", "p21Cip1"],
    "CDKN1B": ["p27", "p27Kip1"], "MYC": ["c-Myc"], "CCND1": ["cyclin D1"],
    "PIK3CA": ["p110alpha", "PI3Kalpha"],
    "KRT20": ["CK20", "cytokeratin 20"], "KRT5": ["CK5", "cytokeratin 5"], "KRT14": ["CK14", "cytokeratin 14"],
    "KRT6A": ["CK6", "cytokeratin 6"], "KRT16": ["CK16", "cytokeratin 16"],
    "CHGA": ["chromogranin A"], "SYP": ["synaptophysin"], "ENO2": ["NSE", "neuron-specific enolase"],
    "UPK1B": ["uroplakin 1B", "uroplakin Ib"], "UPK2": ["uroplakin 2", "uroplakin II"],
    "UPK3A": ["uroplakin 3A", "uroplakin III"], "PPARG": ["PPARgamma", "PPAR-gamma"],
    "EP300": ["p300"], "CREBBP": ["CBP"], "KMT2D": ["MLL2"], "KMT2C": ["MLL3"], "KDM6A": ["UTX"],
    "ERCC2": ["XPD"], "RB1": ["Rb", "pRb", "retinoblastoma protein"], "NF1": ["neurofibromin"],
    "DSC3": ["desmocollin 3"], "CDH1": ["E-cadherin"], "CDH2": ["N-cadherin"], "CDH3": ["P-cadherin"],
    "CTNNB1": ["beta-catenin"], "BECN1": ["Beclin 1"], "CCNB1": ["cyclin B1"], "CCNE1": ["cyclin E1"],
    "CCNE2": ["cyclin E2"], "BCL2L1": ["Bcl-xL"], "BCL2L11": ["Bim"], "SQSTM1": ["p62"], "MTOR": ["mTOR"],
    "ESR1": ["ER-alpha", "estrogen receptor alpha"], "PGR": ["progesterone receptor"],
    "AR": ["androgen receptor"], "CASP3": ["caspase-3"], "CASP7": ["caspase-7"], "CASP8": ["caspase-8"],
    "PARP1": ["PARP"], "SERPINE1": ["PAI-1"], "MAPK1": ["ERK2", "ERK"], "MAPK3": ["ERK1"],
    "MAPK14": ["p38 MAPK", "p38"], "MAPK8": ["JNK", "JNK1"], "MAPK9": ["JNK2"],
    "RELA": ["NF-kB p65", "p65"], "YAP1": ["YAP"], "WWTR1": ["TAZ"], "SNAI1": ["Snail"], "STK11": ["LKB1"],
    "KDR": ["VEGFR2"], "MET": ["c-Met"], "KIT": ["c-Kit"], "IGF1R": ["IGF-1R"], "FN1": ["fibronectin"],
    "CAV1": ["caveolin-1"], "TGM2": ["transglutaminase 2"], "XRCC5": ["Ku80"], "MS4A1": ["CD20"],
    "PECAM1": ["CD31"], "DPP4": ["CD26"], "CHEK1": ["Chk1"], "CHEK2": ["Chk2"], "TP53BP1": ["53BP1"],
    "ANXA1": ["annexin A1"], "HSPA1A": ["HSP70"], "NRG1": ["heregulin", "neuregulin 1"],
    "FOXO3": ["FOXO3a"], "EIF4EBP1": ["4E-BP1"], "RPS6KB1": ["p70S6K"], "RPS6KA1": ["p90RSK"],
}
CURATED = {  # entity -> (primary, [alternatives], flag)
    "positive nodes": ("lymph node metastasis||Disease", [], ""),
    "high": ("higher immune cell infiltration||Process",
             ["tumor-infiltrating immune cells||Cell", "immune, stromal, and ESTIMATE scores||Measurement"], ""),
    "papillary": ("papillary||Phenotype", [], "generic"),
    "stage III-IV": (None, [], "no bladder-specific node"),
    "pT3-4": (None, [], "only 'stage T3 tumors' (T3 only)"),
}
MIR200 = {"200a", "200b", "200c", "141", "429"}
GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "κ": "kappa", "δ": "delta", "ε": "epsilon"}


def norm(s):
    s = unicodedata.normalize("NFKC", str(s))
    for g, r in GREEK.items():
        s = s.replace(g, r)
    return re.sub(r"[\s\-_/\.–—]+", "", s.lower())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------- KG ----------------
G = nx.read_graphml(KG)
deg = dict(G.degree())
und = nx.Graph(G)
giant = max(nx.connected_components(und), key=len)
kg = pd.DataFrame([(n, d.get("name"), d.get("type"), deg[n], n in giant) for n, d in G.nodes(data=True)],
                  columns=["kg_node_id", "kg_name", "kg_type", "kg_degree", "in_giant_component"])
kg["n"] = kg.kg_name.map(norm)
by_norm = {k: v for k, v in kg.groupby("n")}
by_exact = {k: v for k, v in kg.groupby("kg_name")}
print(f"KG {len(kg)} nodes, giant component {len(giant)}")

# ---------------- entities ----------------
ent = pd.read_csv(EL / "el_blca_v1_20261127_entities.csv")
edges = pd.read_csv(EL / "el_blca_v1_20261127_patient_entity_edges.csv", usecols=["entity", "relation"])
rels = edges.drop_duplicates().groupby("entity").relation.apply(set).to_dict()
NONINPUT_REL = {"has_mutation", "has_deep_deletion", "has_amplification", "has_clinical_finding"}


def gene_list(r):
    if r.entity in ENTITY_GENE_FIX:
        return ENTITY_GENE_FIX[r.entity]
    gl = str(r.genes).split() if isinstance(r.genes, str) else ([r.entity] if r.entity_type == "gene" else [])
    return [GENE_FIX.get(g, g) for g in gl]


def ab_base(name):
    return re.split(r"_p[STY]\d|_cleaved", name.split(";")[0])[0]


def lookup(name, types):
    """Exact normalized match (case-sensitive raw match for names of <= 3 characters)."""
    if len(norm(name)) <= 3:
        hit = by_exact.get(name)
    else:
        hit = by_norm.get(norm(name))
    if hit is None:
        return hit
    hit = hit[hit.kg_type.isin(types)]
    return hit if len(hit) else None


rows = []
def add(e, hit, tier, rule, flag=""):
    for _, h in hit.iterrows():
        rows.append(dict(entity=e, kg_node_id=h.kg_node_id, kg_name=h.kg_name, kg_type=h.kg_type,
                         kg_degree=h.kg_degree, in_giant_component=h.in_giant_component,
                         tier=tier, rule=rule, flag=flag))

token_cache = {}
def mention_hits(name):
    if len(norm(name)) <= 3 or name in token_cache:
        return token_cache.get(name)
    pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(name) + r"(?![A-Za-z0-9])")
    m = kg[kg.kg_name.str.contains(pat, na=False) & (kg.kg_name != name)]
    token_cache[name] = m
    return m

for r in ent.itertuples():
    e, et = r.entity, r.entity_type
    if et == "concept":
        prim, alts, flag = CURATED[e]
        for i, nid in enumerate(([prim] if prim else []) + alts):
            add(e, kg[kg.kg_node_id == nid], "curated" if not (flag or V11) else "curated_partial",
                "curated concept" + (" (alternative)" if i else ""), flag)
        continue
    if et == "mirna_precursor":
        m = re.match(r"hsa-mir-(\d+[a-z]?)(-\d)?$", e)
        base, sub = m.group(1), m.group(2)
        pat = re.compile(rf"^(hsa)?(mir|microrna|mirna){re.escape(base)}(3p|5p|\*)?$")
        hit = kg[kg.n.str.match(pat) & kg.kg_type.isin(MOLECULAR)]
        if V11 and sub and base[-1].isalpha():  # bug fix: '9'+'3' would read as miR-93
            pat2 = re.compile(rf"^(hsa)?(mir|microrna|mirna){re.escape(base + sub[1:])}(3p|5p|\*)?$")
            h2 = kg[kg.n.str.match(pat2) & kg.kg_type.isin(MOLECULAR)]
            if len(h2):
                add(e, h2, "exact", "rule d: miRNA precursor -N form")
        if len(hit):
            add(e, hit, "shared_mature" if sub else "exact", "miRNA mature/precursor form",
                "several precursors share this node" if sub else "")
        if base in MIR200:
            fam = kg[kg.n.str.match(r"^(mir|microrna)200(family|cluster)$") & kg.kg_type.isin(MOLECULAR | {"Pathway"})]
            add(e, fam, "family_partial", "miR-200 family node")
        continue
    genes = gene_list(r)
    names = []  # (name, source)
    phospho = bool(r.phospho)
    cleaved = V11 and "cleaved" in e.lower()
    family = e in FAMILY_AB or len(genes) > 1
    LABEL_ERR = {"PDK1", "PDK1_pS241"} if V11 else set()  # antibody name itself is the mislabel
    if et == "protein_antibody" and e not in LABEL_ERR:
        names.append((ab_base(e), "antibody name"))
    for g in genes:
        names.append((g, "gene symbol"))
        names += [(a, "alias table") for a in ALIASES.get(g, [])]
        names += [(a, "added from audit") for a in AUDIT_ALIASES.get(g, [])]
    seen = set()
    for nm, src in names:
        if nm in seen:
            continue
        seen.add(nm)
        hit = lookup(nm, MOLECULAR)
        if hit is not None:
            tier = ("phospho_to_total" if phospho else "cleaved_to_total" if cleaved
                    else ("family_partial" if family else "exact"))
            add(e, hit, tier, f"{src}: {nm}", "short" if len(norm(nm)) <= 3 else "")
        if V11 and len(norm(nm)) > 3:
            # rule a: parenthetical names; rule b: "<name> protein/gene"
            pn = norm(nm)
            hit = kg[kg.kg_type.isin(MOLECULAR) & (
                kg.kg_name.map(lambda x: bool(re.search(r"\(([^()]*)\)\s*$", x)) and
                               (norm(re.sub(r"^.*\(([^()]*)\)\s*$", r"\1", x)) == pn or
                                norm(re.sub(r"\s*\([^()]*\)\s*$", "", x)) == pn))
                | kg.n.isin({pn + "protein", pn + "gene"}))]
            if len(hit):
                tier = ("phospho_to_total" if phospho else "cleaved_to_total" if cleaved
                        else ("family_partial" if family else "exact"))
                add(e, hit, tier, f"rule a/b: {src}: {nm}", "")
        if V11 and phospho:
            # rule c: phospho-node forms
            forms = {norm(x) for x in (f"p{nm}", f"p-{nm}", f"phospho-{nm}", f"phosphorylated {nm}", f"phospho {nm}")}
            hit = kg[kg.n.isin(forms) & kg.kg_type.isin(MOLECULAR | {"Process"})]
            if len(norm(nm)) >= 3 and len(hit):
                add(e, hit, "family_partial" if family else "phospho_exact", f"rule c: phospho form of {nm}", "")
    # relation-specific
    er = rels.get(e, set())
    for g in genes:
        for nm in [g] + ALIASES.get(g, []):
            forms = []
            if "has_mutation" in er:
                forms += [f"{nm} mutation", f"{nm} mutations", f"{nm} mutant", f"mutant {nm}", f"{nm} mutated",
                          f"{nm} gene mutation", f"{nm} gene mutations"]
            if "has_amplification" in er:
                forms += [f"{nm} amplification", f"{nm} gain"]
            if "has_deep_deletion" in er:
                forms += [f"{nm} deletion", f"{nm} loss", f"homozygous deletion of {nm}"]
            for f in forms:
                hit = by_norm.get(norm(f))
                if hit is not None:
                    hit = hit[hit.kg_type.isin(RELATION_TYPES | MOLECULAR)]
                    if len(hit):
                        add(e, hit, "relation", f"relation form: {f}")
    # mentions (context only)
    for nm in dict.fromkeys([g for g in genes] + [a for g in genes for a in ALIASES.get(g, [])]):
        m = mention_hits(nm)
        if m is not None and len(m):
            add(e, m, "mention", f"token in longer name: {nm}")

mp = pd.DataFrame(rows)
mp["added_from_audit"] = mp.rule.str.contains("added from audit")
# a node keeps its best tier per entity
order = {"exact": 0, "phospho_exact": 0, "curated": 0, "relation": 1, "cleaved_to_total": 2, "shared_mature": 2, "phospho_to_total": 2,
         "family_partial": 2, "curated_partial": 2, "mention": 3}
mp["_o"] = mp.tier.map(order)
mp = mp.sort_values(["entity", "_o", "kg_degree"], ascending=[True, True, False]).drop_duplicates(["entity", "kg_node_id"])
mp["low_degree"] = mp.kg_degree <= 2

# primary: best non-mention tier with non-relation nodes first, highest degree, Gene over Protein
TYPE_PREF = {"Gene": 0, "Protein": 1}
cand = mp[(mp.tier != "mention") & (mp.tier != "relation")].copy()
if V11:
    no_ex = set(mp.entity) - set(cand.entity)
    cand = pd.concat([cand, mp[(mp.tier == "relation") & mp.entity.isin(no_ex)]])
cand = cand[~cand.rule.str.endswith("(alternative)")]
cand["_t"] = cand.kg_type.map(TYPE_PREF).fillna(2)
cand = cand.sort_values(["entity", "_o", "kg_degree", "_t"], ascending=[True, True, False, True])
prim = cand.groupby("entity").head(1).set_index("entity")
mp["is_primary"] = [(e in prim.index) and prim.loc[e, "kg_node_id"] == n for e, n in zip(mp.entity, mp.kg_node_id)]
# was the primary chosen by degree among several exact nodes?
n_ex = cand.groupby("entity").size()
mp["degree_choice"] = mp.is_primary & mp.entity.map(n_ex).fillna(0).gt(1).values
mp = mp.drop(columns="_o")

# ---------------- entities copy ----------------
e2 = ent.copy()
e2["genes_corrected"] = [" ".join(gene_list(r)) for r in ent.itertuples()]
e2["kg_node_id"] = e2.entity.map(prim.kg_node_id)
e2["kg_primary_tier"] = e2.entity.map(prim.tier)
e2["kg_primary_degree"] = e2.entity.map(prim.kg_degree)
e2["kg_equivalent_nodes"] = e2.entity.map(
    mp[(mp.tier.isin(["exact", "phospho_exact", "curated", "shared_mature", "phospho_to_total", "cleaved_to_total", "family_partial", "curated_partial"]))
       & ~mp.is_primary].groupby("entity").kg_node_id.apply(lambda s: " | ".join(s)))
e2["kg_relation_nodes"] = e2.entity.map(mp[mp.tier == "relation"].groupby("entity").kg_node_id.apply(lambda s: " | ".join(s)))
e2["non_input"] = [bool(rels.get(x, set()) & NONINPUT_REL) for x in e2.entity]

# nearest KG name for unmapped (character 3-gram Jaccard over molecular nodes; for the report only)
def grams(s):
    s = f"  {norm(s)} "
    return {s[i:i + 3] for i in range(len(s) - 2)}
mol = kg[kg.kg_type.isin(MOLECULAR)].reset_index(drop=True)
mol_g = [grams(x) for x in mol.kg_name]
def nearest(names):
    best = (0, None)
    for nm in names:
        q = grams(nm)
        for i, g in enumerate(mol_g):
            j = len(q & g) / len(q | g)
            if j > best[0]:
                best = (j, mol.kg_node_id[i])
    return best
un = e2[e2.kg_node_id.isna()]
near = {}
for r in un.itertuples():
    nms = [ab_base(r.entity)] + r.genes_corrected.split() if r.entity_type != "mirna_precursor" else [r.entity.replace("hsa-mir-", "miR-")]
    j, nid = nearest(nms)
    near[r.entity] = (nid, round(j, 2))
e2["nearest_kg_name_if_unmapped"] = e2.entity.map(lambda x: near.get(x, (None,))[0])
e2["nearest_similarity"] = e2.entity.map(lambda x: near.get(x, (None, None))[1])

# ---------------- coverage ----------------
cov = []
for lab, sub in [("all", e2), *[(t, g) for t, g in e2.groupby("entity_type")], ("non_input (34)", e2[e2.non_input]),
                 ("input-derived only", e2[~e2.non_input])]:
    m = sub.kg_node_id.notna()
    exact_like = sub.kg_primary_tier.isin(["exact", "phospho_exact", "relation", "curated"])
    pg = sub.kg_node_id.map(kg.set_index("kg_node_id").in_giant_component)
    cov.append(dict(group=lab, entities=len(sub), with_primary=int(m.sum()), share=round(m.mean(), 3),
                    primary_exact_or_curated=int(exact_like.sum()), primary_partial=int((m & ~exact_like).sum()),
                    primary_in_giant=int(pg.fillna(False).astype(bool).sum()),
                    with_relation_node=int(sub.kg_relation_nodes.notna().sum())))
cov = pd.DataFrame(cov)
print(cov.to_string(index=False))
print(mp.tier.value_counts().to_string())

# ---------------- audit sheets (blinded) ----------------
nbr = lambda n: "; ".join(sorted({G.nodes[x].get("name") for x in und.neighbors(n)},
                                  key=lambda s: -deg.get(f"{s}", 0))[:5])
desc = e2.set_index("entity")
def sheet_row(e, nid):
    d = desc.loc[e]
    return dict(entity=e, entity_kind=d.entity_type, genes=d.genes_corrected, kg_node_id=nid,
                kg_name=G.nodes[nid].get("name"), kg_type=G.nodes[nid].get("type"), kg_neighbours=nbr(nid))

pool = mp[mp.tier != "mention"].copy()
pool["stratum"] = [f"{desc.loc[e, 'entity_type']}|{t}" for e, t in zip(pool.entity, pool.tier)]
must = pool[(pool.flag == "short") | pool.degree_choice]
sel = [must]
rest = pool.drop(must.index)
for s, g in rest.groupby("stratum"):
    k = min(len(g), 10)
    sel.append(g.sample(k, random_state=0))
A = pd.concat(sel).drop_duplicates(["entity", "kg_node_id"])
if len(A) < 100:
    A = pd.concat([A, rest.drop(A.index, errors="ignore").sample(min(100 - len(A), len(rest) - len(A)), random_state=0)])
if V11:  # census of unrated strict primaries, audit-added rows excluded
    old = pd.read_csv(OUT.parent / "audit/precision_key.csv")
    done = set(zip(old.entity, old.kg_node_id))
    A = pool[pool.is_primary & pool.tier.isin(["exact", "phospho_exact", "relation"]) & ~pool.added_from_audit]
    A = A[[(e, n) not in done for e, n in zip(A.entity, A.kg_node_id)]]
A = A.sample(frac=1, random_state=1).reset_index(drop=True)
A["item"] = [f"P{i:03d}" for i in range(len(A))]
key = A[["item", "entity", "kg_node_id", "tier", "stratum", "flag", "is_primary", "degree_choice", "added_from_audit"]]
blind = pd.DataFrame([sheet_row(e, n) for e, n in zip(A.entity, A.kg_node_id)])
blind.insert(0, "item", A.item)

# recall (a): 20 headline entities; candidates = every node whose normalized name contains a name or alias
HEAD = ["TP53", "CD274", "ERBB2", "CDKN2A", "CDKN1A", "RB1", "FGFR3", "KDM6A", "PIK3CA", "MYC", "CCND1", "E2F3",
        "MDM2", "PPARG", "GATA3", "KRT5", "beta-Catenin", "E-Cadherin", "hsa-mir-200c", "hsa-mir-205"]
def candidates(e):
    d = desc.loc[e]
    if d.entity_type == "mirna_precursor":
        b = re.match(r"hsa-mir-(\d+[a-z]?)", e).group(1)
        names = [f"mir{b}", f"microrna{b}"]
    else:
        gl = d.genes_corrected.split()
        names = [norm(ab_base(e))] + [norm(g) for g in gl] + [norm(a) for g in gl for a in ALIASES.get(g, [])]
    names = [n for n in dict.fromkeys(names) if len(n) >= 3]
    m = kg[kg.n.apply(lambda s: any(n in s for n in names)) & kg.kg_type.isin(MOLECULAR | {"Mutation", "Variant"})]
    return m.sort_values("kg_degree", ascending=False).head(25)
rec_rows = []
SEP = " ;; " if V11 else " || "
for e in ([] if V11 else HEAD):
    c = candidates(e)
    rec_rows.append(dict(item=f"R{len(rec_rows):03d}", entity=e, genes=desc.loc[e, "genes_corrected"],
                         candidates=SEP.join(f"{a} [{t}, degree {d}]" for a, t, d in zip(c.kg_node_id, c.kg_type, c.kg_degree))))
un_ids = e2[e2.kg_node_id.isna()].entity
if V11:
    prev = set(pd.read_csv(OUT.parent / "audit/recall_key.csv").entity)
    un_ids = un_ids[~un_ids.isin(prev)]
un_s = un_ids.sample(min(40, len(un_ids)), random_state=0)
for e in un_s:
    c = candidates(e)
    rec_rows.append(dict(item=f"U{len(rec_rows):03d}", entity=e, genes=desc.loc[e, "genes_corrected"],
                         candidates=SEP.join(f"{a} [{t}, degree {d}]" for a, t, d in zip(c.kg_node_id, c.kg_type, c.kg_degree)) or "(none)"))
rec = pd.DataFrame(rec_rows)
rec_key = pd.DataFrame(dict(item=rec.item, entity=rec.entity,
                            mapped_nodes=[" | ".join(mp[(mp.entity == e) & (mp.tier != "mention")].kg_node_id) for e in rec.entity]))

# ---------------- write ----------------
safe_io.write_csv(mp, OUT / f"{VERSION}_entity_kg_map.csv", index=False)
safe_io.write_csv(e2, OUT / f"{VERSION}_entities.csv", index=False)
safe_io.write_csv(cov, OUT / f"{VERSION}_coverage.csv", index=False)
AD = OUT.parent / ("audit_v1.1" if V11 else "audit"); AD.mkdir(exist_ok=True)
WRITE_AUDIT = not (AD / "precision_ratings.csv").exists()  # never overwrite sheets that were already rated
if WRITE_AUDIT:
    safe_io.write_csv(blind, AD / "precision_sheet_blind.csv", index=False)
    safe_io.write_csv(key, AD / "precision_key.csv", index=False)
    safe_io.write_csv(rec, AD / "recall_sheet.csv", index=False)
    safe_io.write_csv(rec_key, AD / "recall_key.csv", index=False)
else:
    print("audit sheets already rated: left unchanged")
safe_io.dump_json(dict(version=VERSION, rule_version=RULE_VERSION, kg_file=str(KG.relative_to(ROOT)), kg_sha256=sha(KG),
                       sage_repo_commit="ae6fa07", kg_nodes=len(kg), kg_edges=G.number_of_edges(), giant_component_nodes=len(giant),
                       entity_link=str(EL.name), entities_sha256=sha(EL / "el_blca_v1_20261127_entities.csv"),
                       code_sha256=sha(__file__), node_id_form="name||Type (SAGE pin form)",
                       not_checked="round trip through SAGE's embedding resolver (find_best_fitting_node_list)",
                       coverage=cov.to_dict("records"), tiers=mp.tier.value_counts().to_dict(),
                       audit_items=len(blind), recall_items=len(rec)), OUT / f"{VERSION}_manifest.json", indent=1)
print("audit items", len(blind), "recall items", len(rec), "\nRUN 22 MAPPING COMPLETE")
