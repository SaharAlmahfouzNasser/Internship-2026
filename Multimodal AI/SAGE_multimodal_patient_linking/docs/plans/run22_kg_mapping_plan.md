# Run 22: map entity-link entities to SAGE KG node IDs (plan and rules)

Nov 28 2026, written before any mapping code runs. Input: the 313 entities of `el_blca_v1_20261127` (run 21: 43 genes, 215 RPPA antibodies, 50 miRNA precursors, 5 clinical concepts). Target: the SAGE bladder literature graph `external/sage_repo/UI/default_graphs/bladder_cancer_kg_latest.graphml` (repo commit ae6fa07, same as the remote HEAD on Nov 28; identical to `bladder_cancer_kg.graphml`). 41,053 nodes, 56,338 edges.

## What the KG looks like (checked)
- Node ID = `name||Type`, the same form SAGE uses to pin a query entity (`run_pipeline.py`: "use 'entity||Type' to pin an entity"). So `kg_node_id` = that string.
- Names are free text extracted from papers by an LLM, merged by embedding similarity; no HGNC / Entrez / miRBase IDs. Types from SAGE's ontology (Gene 2,635, Protein 1,810, Mutation 349, Variant 708, Transcript 309, Disease 5,574, Phenotype 2,185, ...).
- One symbol can appear as several nodes: `FGFR3||Gene`, `FGFR3||Protein`, plus phrases (`TERT and FGFR3 mutation||Mutation`). Case varies (`Kdm6a||Gene`, `Gata3||Gene`). The graph also contains off-topic nodes (e.g. retinal imaging), so it is not bladder-only.

## Draft mapping rule (to be reviewed)
Output is long format, one row per (entity, KG node), with a match tier; `entities.csv` gets the single primary node in `kg_node_id`.
1. **exact** (primary candidates): KG name, case-insensitive and trimmed, equals the entity's symbol (genes), one of its gene-list symbols (antibodies), or a mature/precursor form of the miRNA (`miR-200a`, `miR-200a-3p`, `miR-200a-5p`, `hsa-miR-200a...`, `microRNA-200a`, `mir-200a`), restricted to molecular types (Gene, Protein, Enzyme, Receptor, Transcript, RNA, Biomarker, Marker, Antigen). Primary = Gene node if present, else Protein, else the exact node with highest degree.
2. **relation-specific exact**: for `has_mutation` the node(s) of type Mutation/Variant whose name is `<symbol> mutation(s)` / `mutant <symbol>` / `<symbol> mutated`; for deletions/amplifications `<symbol> deletion / loss / amplification / gain`; for phospho-antibodies `p-<symbol>` / `phospho-<symbol>` / `phosphorylated <symbol>`. Same normalization.
3. **curated concept**: the 5 clinical concepts (papillary, stage III-IV, pT3-4, positive nodes, immune/stromal high) mapped by hand to nodes found by keyword search, listed in the plan before use, bladder/urothelial-specific names preferred.
4. **mention** (not primary, for context only): the symbol appears as a case-sensitive whole token inside a longer node name (`TP53 and RB1 alterations`). Short or word-like symbols (2-3 letters, or an English word such as MET, SET, KIT, CAT) are excluded from this tier.
No HGNC alias lookup in v1 (would need a download); aliases column stays empty.

## Checks, fixed before mapping
- **Precision audit:** a stratified random sample of 60 primary mappings (or all, if fewer), seed 0, judged by hand as right / wrong for "same biological entity". Accept v1 if precision >= 0.95 on exact + relation-specific + curated. Mention-tier: sample of 40, precision reported, not ruled.
- **Coverage report:** share of entities with a primary node, by entity type; share of the 34 non-input entities (run 21's fair test) with a primary node; KG degree of mapped nodes.
- **Not done here:** whether the links improve SAGE's hypotheses.

## Release
`kg_map_blca_v1_20261128/` beside the entity link: `entity_kg_map.csv` (entity, kg_node_id, kg_name, kg_type, tier, rule, kg_degree), updated `entities.csv` copy with `kg_node_id` filled, `audit.csv`, `manifest.json` (KG file hash, commit), `README.md`. Written atomically. The original run 21 release stays unchanged.

## Final version (after three judges, 28 Nov; supersedes the draft rule and checks above)
All three judges: "run with changes". Adopted where at least two agreed; one-judge items listed separately.

**Matching (adopted, 2-3 judges each).**
- **Names compared after normalization:** lowercase, Greek letters spelled out (α→alpha, β→beta, γ→gamma, κ→kappa), hyphens, spaces, underscores, slashes and dots removed (`BCL-2` = `BCL2`, `β-catenin` = `beta-Catenin`).
- **Names tried per entity:** gene symbol; for antibodies also the antibody's own name with the `_p...`/`_cleaved...` suffix removed, and every gene in its list; plus a hand-written alias table fixed below before mapping (no download).
- **Source errors corrected in the gene list:** GUSP4 → DUSP4, IGFR1 → IGF1R, MRE11A → MRE11, NF-kB-p65 → RELA (listed as NFKB1 in the source).
- **Molecular types only** for gene/protein/miRNA matches: Gene, Protein, Enzyme, Receptor, Transcript, RNA, Biomarker, Marker, Antigen, Molecule, Cytokine, Hormone. Antibody-reagent nodes (`anti-X`) are excluded.
- **Names of 3 characters or fewer** (AR, PR, Rb, SCD, SRC, MET, KIT, p53, ...) match case-sensitively and are flagged `short`; all of them go into the audit.
- **Every exact node is kept** (tier `exact`), plus **one primary** = the exact node with the highest degree (ties: Gene over Protein); SAGE resolves one node per keyword. Nodes of degree 1-2 are flagged `low_degree`; each node gets `in_giant_component` (SAGE paths run on the giant component).
- **Relation-specific nodes** (tier `relation`): for `has_mutation`, names `<name> mutation(s)`, `<name> mutant`, `mutant <name>`, `<name> mutated`, `<name> gene mutation(s)`; for copy number, `<name> amplification`, `<name> gain`, `<name> deletion`, `<name> loss`, `homozygous deletion of <name>`, types Mutation/Variant/Gene/Process.
- **Partial tiers, never counted as exact:**
  - `phospho_to_total`: a phospho-antibody mapped to its total-protein node (no `p-<symbol>` nodes exist for the panel).
  - `family_partial`: a multi-gene antibody (Akt, GSK3-alpha-beta, MAPK, PI3K-p85, Rab11, ACC, PKC-pan) or a family node.
  - `shared_mature`: miRNA precursors that share one mature form (-1/-2/-3).
- **miRNA:** precursor `hsa-mir-200a` matches normalized `mir200a`, `mir200a3p`, `mir200a5p`, `hsamir200a...`, `microrna200a...`. The miR-200 family members (200a, 200b, 200c, 141, 429) also get a `family_partial` link to `miR-200 family` nodes if present.
- **Mention tier** (context only, never primary): the name is a case-sensitive whole token inside a longer node name; names of 3 characters or fewer are excluded.

**Clinical concepts (curated before mapping, from a keyword search of the KG on 28 Nov).**
- positive nodes → `lymph node metastasis||Disease` (degree 38).
- immune/stromal high → `higher immune cell infiltration||Process` (59); alternatives `tumor-infiltrating immune cells||Cell`, `immune, stromal, and ESTIMATE scores||Measurement`.
- papillary → `papillary||Phenotype` (4), flagged `generic` (partial): no bladder-specific papillary node; renal/thyroid nodes dominate the keyword.
- stage III-IV and pT3-4 → **unmapped**: only other cancers' stage nodes, and `stage T3 tumors`, which covers T3 only.

**Alias table (fixed now).**
- TP53: p53.
- CD274: PD-L1, B7-H1. PDCD1: PD-1. CTLA4: CTLA-4.
- ERBB2: HER2, HER-2, HER2/neu, neu. ERBB3: HER3.
- CDKN2A: p16, p16INK4a, p14ARF. CDKN1A: p21, p21WAF1, p21Cip1. CDKN1B: p27, p27Kip1.
- MYC: c-Myc. CCND1: cyclin D1. PIK3CA: p110alpha, PI3Kalpha.
- Cytokeratins: KRT20 → CK20, cytokeratin 20; KRT5 → CK5, cytokeratin 5; KRT14 → CK14, cytokeratin 14; KRT6A → CK6, cytokeratin 6; KRT16 → CK16, cytokeratin 16.
- Neuroendocrine: CHGA → chromogranin A; SYP → synaptophysin; ENO2 → NSE, neuron-specific enolase.
- Uroplakins: UPK1B → uroplakin 1B, uroplakin Ib; UPK2 → uroplakin 2, uroplakin II; UPK3A → uroplakin 3A, uroplakin III.
- PPARG: PPARgamma, PPAR-gamma.
- Chromatin and DNA repair: EP300 → p300; CREBBP → CBP; KMT2D → MLL2; KMT2C → MLL3; KDM6A → UTX; ERCC2 → XPD.
- RB1: Rb, pRb, retinoblastoma protein. NF1: neurofibromin. DSC3: desmocollin 3.
- CDH1: E-cadherin. CDH2: N-cadherin. CDH3: P-cadherin. CTNNB1: beta-catenin.
- BECN1: Beclin 1. CCNB1: cyclin B1. CCNE1: cyclin E1. CCNE2: cyclin E2.
- BCL2L1: Bcl-xL. BCL2L11: Bim. SQSTM1: p62. MTOR: mTOR.
- ESR1: ER-alpha, estrogen receptor alpha. PGR: progesterone receptor. AR: androgen receptor.
- CASP3: caspase-3. CASP7: caspase-7. CASP8: caspase-8. PARP1: PARP.
- SERPINE1: PAI-1.
- MAPK1: ERK2, ERK. MAPK3: ERK1. MAPK14: p38 MAPK, p38. MAPK8: JNK, JNK1. MAPK9: JNK2.
- RELA: NF-kB p65, p65. YAP1: YAP. WWTR1: TAZ. SNAI1: Snail. STK11: LKB1.
- Receptors: KDR → VEGFR2; MET → c-Met; KIT → c-Kit; IGF1R → IGF-1R.
- Adhesion and structure: FN1 → fibronectin; CAV1 → caveolin-1; TGM2 → transglutaminase 2.
- XRCC5: Ku80. MS4A1: CD20. PECAM1: CD31. DPP4: CD26.
- CHEK1: Chk1. CHEK2: Chk2. TP53BP1: 53BP1. ANXA1: annexin A1. HSPA1A: HSP70.
- NRG1: heregulin, neuregulin 1. FOXO3: FOXO3a. EIF4EBP1: 4E-BP1. RPS6KB1: p70S6K. RPS6KA1: p90RSK.

**Checks (adopted).**
- **Precision:**
  - 100 mappings, seed 0, stratified by entity type × tier, at least 10 per non-empty cell, with all `short` matches and all degree-fallback primaries included.
  - Judged from a shuffled sheet showing only entity, gene list, KG node name/type and up to 5 neighbour names. No tier or rule is shown.
  - Rubric, written now:
    - **right:** same biological entity; Gene vs Protein node of one symbol counts as right; mouse/ortholog casing counts as right and is flagged.
    - **partial:** phospho-antibody to total protein, isoform to family node, generic concept.
    - **wrong:** a different entity, a composite node as primary, or a non-biological sense (e.g. PR = partial response).
  - **Accept v1 if the Wilson 95% lower bound ≥ 0.90** on the exact + relation + curated primaries, partial counted as wrong. Also reported with partial counted as right, and per stratum.
- **Recall:**
  - (a) 20 headline entities (TP53, CD274, ERBB2, CDKN2A, CDKN1A, RB1, FGFR3, KDM6A, PIK3CA, MYC, CCND1, E2F3, MDM2, PPARG, GATA3, KRT5, CTNNB1, CDH1, hsa-mir-200c, hsa-mir-205): was the highest-degree true node captured?
  - (b) 40 random unmapped entities: does a true node exist? Candidates by substring and normalized search are shown to the rater. Miss rate reported with a Wilson interval.
- **Coverage:** by entity type; for the 34 non-input entities; with and without the run 21 input-derived entities; mapped nodes in the giant component.

**One-judge items.**
- **Adopted, as they change nothing else:**
  - the audit is rated by an independent agent that did not write the rules;
  - every unmapped entity is listed with its nearest KG name;
  - the manifest records the KG hash, the giant-component size and the rule version.
- **Not adopted in v1 (follow-up):**
  - **Round trip through SAGE's own resolver** (`find_best_fitting_node_list`, BGE-large embedding nearest node): it needs the BGE-large model and embeddings of the 36k giant-component nodes. Until then, a pinned ID is only guaranteed to resolve if SAGE looks up the exact string.
  - **A second rater with kappa.**

## Result of v1 and amendment for v1.1 (28 Nov, after the audit; three judges)
**v1 fails as pre-registered.**
- Ruled primaries: 78/82 right = 0.951 (Wilson 0.881-0.981), below the 0.90 lower bound.
- The four that are not right:
  - one wrong: PDK1 antibody → pyruvate dehydrogenase kinase node; RPPA "PDK1" targets PDPK1, so this is a source-label error;
  - three tier mismatches: two curated clinical concepts rated "generic" (the rubric itself calls a generic concept partial, so the plan contradicted itself) and cleaved PARP → total PARP.
- With partial counted as right: 0.988 (0.934-0.998). v1 is frozen unchanged in `kg_map_blca_v1_20261128/`.

**v1.1 (judges B and C agreed on option b; rule-level changes only, not item patches).**
1. **Source-label table:**
   - PDK1 and PDK1_pS241 → PDPK1.
   - Pan-family antibodies get their family gene list: AMPK_alpha and AMPK_pT172 → PRKAA1 PRKAA2; JNK_pT183_pY185 → MAPK8 MAPK9 MAPK10.
   - All 215 antibody labels were checked against the known antibody target (from knowledge, not a vendor sheet; no download); no other mislabel found.
2. **Cleaved antibodies** (`_cleaved`, Caspase-7_cleavedD198, PARP_cleaved) → tier `cleaved_to_total` (partial).
3. **All curated clinical concepts** → tier `curated_partial`, outside the strict metric.
4. **New rules for the failure types the audit found** (tagged by rule name; the audit-found strings themselves are tagged `added from audit`):
   - (a) parenthetical names: `X (SYMBOL)` or `SYMBOL (X)` → exact;
   - (b) `<name> protein` / `<name> gene` → exact;
   - (c) phospho-node forms `p<name>`, `p-<name>`, `phospho-<name>`, `phosphorylated <name>` for phospho antibodies → tier `phospho_exact` (strict);
   - (d) miRNA precursor `-N` also matches `mir<base><N>` (e.g. miR-196a2);
   - (e) when an entity has no exact node, its relation node (e.g. `KMT2D mutation`) can be the primary.
   - Aliases added from audit: RB1 → RB; ERBB2 → Erb-B2 Receptor Tyrosine Kinase 2; RPS6 → ribosomal protein S6; RPS6KB1 → S6K1, P70 S6 kinase; PRKAA1 → AMPKalpha1.
5. **Re-audit on fresh items:**
   - every v1.1 primary in the strict tiers (exact, phospho_exact, relation) that was not among the 82 already audited, plus 40 fresh unmapped entities for recall;
   - same blinded rater setup and rubric; same rule: Wilson 95% lower bound ≥ 0.90, partial = wrong;
   - v1.1 is labelled provisional until it passes. Its precision on the 82 v1 items is not an independent estimate and is not reported as one.
6. **README states:**
   - v1 failed;
   - recall is the main weakness (no mapping ≠ absent from the KG);
   - the `tier` column must be read, and phospho/cleaved/family mappings are related nodes, not the same entity;
   - the SAGE resolver round trip is not done.

**Judge A (also option b), adopted as it agrees with B and C:**
- Correction: the v1 ruled set was 80 exact + 2 curated primaries (no relation primaries).
- The re-audit is a census of every unrated strict primary. The number of non-right items it can allow is computed and written here before rating.
- Rows matched only through `added from audit` aliases are excluded from every precision figure.
- The changelog tags each change as "pre-registered class" (source-label fixes) or "from audit".

**v1.1 re-audit, fixed before rating (28 Nov).**
- Census of 64 unrated strict primaries (62 exact, 2 phospho_exact; audit-added rows excluded) and 40 fresh unmapped entities (none from the v1 recall sample).
- **Pass:** at most 1 non-right of 64 (Wilson lower bound 0.917; 2 non-right gives 0.893, a fail).
- Rated by a new independent agent, blinded, with the same rubric.
- Also reported, as an exact count without an interval: all strict primaries rated so far (v1 items still mapped the same way, plus the census).
