# Fusion vs alignment: one-page comparison (27 Nov 2026)

All numbers TCGA-BLCA, same patients and folds within each block (runs 9, 11, 1, 10; CoMM from the 19 Nov cross-cohort run). Lift is top-5 over chance; C-index is clinical (age, stage, high grade, sex) + 10 components of the embedding.

## What each approach is for

| Approach | What it builds | Good for |
|---|---|---|
| Direct alignment (contrastive, linear heads) | one space where each modality of a patient lands near the others | retrieval, cross-modal links, patients with missing modalities |
| CCA | linear shared directions | same as direct; ties it |
| Text-anchored | each modality aligned only to a clinical sentence | linking to the literature graph's text space; weak for slide↔omics |
| Fusion: concatenation | one long vector, no learning | prediction (survival) |
| Fusion: aligned mean | mean of the aligned modality vectors | prediction and retrieval in one vector |
| Fusion: late (risk averaging) | one model per modality, risks averaged | prediction |
| Fusion objective (CoMM) | one joint vector trained for shared + synergistic information | prediction; not built for retrieval |

## Head to head

| Task | Best | Ties | Worse |
|---|---|---|---|
| Gene↔frozen slide retrieval (pool 76) | direct 11.1, CCA 11.2, TEMI-style 11.0 | all genes 11.7 (not a method change) | SOTAlign 9.8, orthogonal map 8.6, text-anchored 5.8, CoMM 4.9 |
| Survival, gene + frozen slide | concatenation 0.686, aligned mean 0.682 (both +0.025 to +0.030 over clinical, pass) | — | late fusion 0.666, gene alone 0.673, slide alone 0.651, random 0.649 |
| Survival, all five modalities | aligned shared space 0.684 (beats random; +0.015 over omics only, below the +0.02 rule) | — | — |
| Patient missing modalities | average of the aligned vectors present (slide only 0.73) | nearest-patient fill (−0.04, not significant) | clinical fill 0.34, linked graphs 0.56 |
| Dataset with no omics | none usable (raw slide 0.57, borrowed space 0.55, slide + text 0.54) | — | — |
| Stability (drop one modality) | keeps ≥ 66% of the survival gain; vectors move 5–9% of the nearest-patient distance | — | — |

## Reading

1. Alignment and fusion answer different questions. Alignment (direct or CCA) is the right tool for retrieval and for placing patients with missing modalities; no fusion objective or text anchor comes close there.
2. For survival, a simple concatenation does as well as the aligned vector; alignment adds no prognostic value of its own.
3. The averaged aligned vector is a reasonable single patient vector for SAGE: near-best for survival, best for missing modalities, stable to losing one modality.
4. What mattered most in every comparison was the tissue match (frozen vs diagnostic: 8.1 → 11.1), not the method.
