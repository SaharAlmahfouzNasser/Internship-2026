# Concept review: questions and answers from the notebook walkthrough

Every concept question asked while walking through notebooks 00 to 11 (and the Oct 21 follow-ups), with the answer given, copied from the project's Notion Q&A page as of 22 Oct 2026 and anonymized. Each question is a level-4 heading. Numbers marked illustrative are made up to show how a formula works; they are not results. For results see `09_notebook_results_log.md`.

## Notebook 00: data setup

#### What does "409 with survival" mean?

Survival analysis needs two numbers per patient: a time (months from diagnosis to death, or to the last time the patient was known to be alive, column OS_MONTHS) and a status (whether death was observed, OS_STATUS). "Has survival" in notebook 00 means the time is a number and the status is present. Of the 411 clinical patients, 409 qualify. Two (TCGA-GD-A76B and TCGA-GV-A3QG) are recorded as deceased but their time says "[Not Available]", so they cannot be used.

Among the 409: 179 died (the event) and 230 were alive at last contact (censored). Median follow-up is 17.6 months overall, 13.4 for those who died and 21.0 for those still alive. The 181 deaths in the clinical table are these 179 plus the two patients without a time.

Data oddity found while checking: patient TCGA-CF-A9FH has a survival time of -2.1 months (alive). The notebook rule counts it as valid because it is a number. How the Cox code treats it has not been traced; it is one patient of 409 and needs a cleanup decision (set to missing, or to 0).

## Notebook 01: whole-slide image encoding

#### Stain normalization: what are we trying to understand, what was the experiment, what was the conclusion?

What the stain is. The slides are stained with H&E (hematoxylin makes nuclei purple, eosin makes the rest pink). The exact colors depend on the hospital's stain recipe, the batch, the age of the slide and the scanner. A model can learn the color, which tells it which hospital the slide came from. That hospital signature is a shortcut for the model, not biology.

What normalization does. Reinhard normalization shifts each slide's color statistics (the per-channel mean and spread in LAB color space) to match one fixed reference. In principle that removes color differences between hospitals. It might also remove real information, and it costs extra processing.

The question. Should stain normalization be part of the standard pipeline before encoding?

The experiment (a pilot). 198 slides from 127 patients (all patients with two or more slides, plus up to 6 slides per site), encoder UNI, at most 2,000 tiles per slide. Arms: A, our pipeline without normalization; B, the same tiles with Reinhard normalization; C, HoneyBee's default tiling (about 2.5x magnification); D, HoneyBee forced to 20x, which crashed the notebook kernel and was dropped. Metrics, defined before running: site predictability (lower is better), papillary versus non-papillary AUC (biology kept, higher is better) and same-patient retrieval. Rule fixed in advance: adopt Reinhard only if site predictability drops by at least 0.05, the papillary AUC drops by at most 0.02 and the top-5 retrieval drops by at most 0.05.

| Arm | Site predictability | Papillary AUC | Same-patient top-1 | Top-5 |
|---|---|---|---|---|
| A: no normalization | 0.750 | 0.764 | 0.928 | 0.948 |
| B: Reinhard | 0.630 | 0.734 | 0.856 | 0.948 |
| C: HoneyBee, 2.5x | 0.401 | 0.728 | 0.835 | 0.876 |

Conclusion. Reinhard cut site predictability by 0.12, but the papillary AUC fell by 0.030, above the 0.02 limit, so the rule said do not adopt; normalization was off for the full run. Caveats: the AUC drop is uncertain (its 95 percent interval, minus 0.019 to 0.079, includes zero, and the pilot cannot resolve AUC differences below about 0.1), so "the rule said no" is a pre-agreed decision on a point estimate, not proof that Reinhard hurts. Reinhard did not remove the site signal (still 0.63, about 12 times chance), so site-held-out splits remain the real safeguard. HoneyBee's lower site signal came with lower retrieval and zoomed-out tiles, while the encoders expect 20x. The frozen Reinhard reference is saved for external data such as CHIMERA.

#### How are the whole-slide images stored? What file is it?

- Raw slides: Aperio .svs files, downloaded from GDC into TCGA-BLCA/svs on Phoenix: 457 slides, about 711 GB. A file is a pyramid of the same image at several zoom levels (downsample 1, 4, 16, 64), with the sharpest level at 0.23 to 0.25 microns per pixel (40x). There is no 20x level, so we read the 40x level and downsample. Reading uses OpenSlide.
- Names: TCGA-2F-A9KO-01Z-00-DX1.(id).svs. The first 12 characters are the patient, and DX marks a diagnostic slide.
- Tile positions: TRIDENT finds the tissue and writes an h5 coordinates file per slide.
- Tile features: one h5 file per slide per encoder (fp16 feature vectors plus coordinates), under sage_outputs/wsi/features_none/.
- Slide vectors: the tile vectors averaged into one vector per slide, saved as slide_embeddings_(encoder).npy with a slide_order_(encoder).csv listing slide IDs. Later notebooks average a patient's slides into one patient vector.

#### What does "site" mean?

The tissue source site: the hospital or institution that collected the tumor. It is the two characters after "TCGA-" in a barcode; in TCGA-2F-A9KP, 2F is the site (characters 6 and 7 of the ID in the code). It does not mean where in the body the tissue is from. Sites differ in staining, scanners, sample handling, and sometimes the kind of patient. TCGA slides come from 33 sites. A model that learns the site is not learning biology, which is why we measure site predictability, subtract site means and hold out whole sites.

#### What do top-1, top-5, chance, site predictability and papillary AUC mean in notebook 01?

Same-patient retrieval (top-1 and top-5). A sanity check on the slide vectors; it applies only to patients with more than one slide. For each such slide, rank all other slides by cosine similarity. Top-1 is the share of slides whose nearest neighbor is the same patient's other slide; top-5 is the share where it is among the five nearest. Chance is 1 divided by the number of candidates (chance top-5 is 0.011 in the full run, about 450 candidates). Example: UNI's top-1 of 0.897 means 89.7 percent of such slides have their patient's other slide as their single nearest neighbor. Caveat: it is not a pure identity score, because one patient's slides share a stain batch, so part of it is site similarity.

Site predictability. A classifier predicts the site from the slide vector, scored by balanced accuracy (each site counts equally). Chance is 0.05 for 20 sites with at least 5 patients. UNI's 0.84 is about 17 times chance.

Papillary AUC. A simple classifier tries to tell papillary from non-papillary tumors from the slide vector. 0.5 is chance, 1.0 is perfect. It is a rough check that the slide still carries tumor morphology. In the full run it sat at the site-only baseline (about 0.71), so it cannot separate the encoders.

From notebook 02 on, top-1 and top-5 mean something different: matching a patient's gene vector to their slide vector among held-out patients.

#### What does a 20x tile mean?

20x is a magnification, and what matters for the model is the pixel size it implies: 40x is about 0.25 microns per pixel, 20x about 0.5, 10x about 1 and 2.5x about 4. So a 256 pixel tile at 20x covers 256 times 0.5 = 128 microns, about 0.13 mm, a square roughly ten cells across. At 40x the same 256 pixels would cover only 64 microns (more detail, smaller field). At 2.5x, as in HoneyBee's default, a 224 pixel tile covers about 0.9 mm: the tissue architecture is visible but individual cells are blurred.

Our slides were scanned at 40x only. To get a 20x tile, the code reads a 512 pixel square from the 40x level (128 microns across) and shrinks it to 256 pixels. The encoders were pretrained on tiles at about 20x, so we feed them that scale. CONCH takes 512 pixel tiles at 20x, which cover 256 microns.

#### Is TRIDENT a pre-processing step that comes before tiling?

Yes, and it is part of the tiling. TRIDENT does two things: (1) segmentation, which draws a mask of tissue versus background and removes pen marks and artifacts (the HEST segmenter); (2) coordinates, which lays a grid of 256 pixel tiles at 20x over the tissue and stores each tile's position in an h5 file. It does not produce the embeddings in our setup. Our own loop then reads each tile from the .svs file at those positions and passes it to the encoders.

#### Do the four encoders output vectors of the same size? How was that handled?

No. Slide vector sizes: UNI 1,024; UNI2-h 1,536; CONCH 512 (text-aligned) plus 512 (backbone); KEEP 768 (text-aligned) plus 1,024 (backbone). Nothing needs to match, because each encoder is used on its own and its vectors are never concatenated with another encoder's. Downstream, every modality is reduced to the same size before use: in alignment each input goes through PCA to 64 components (fitted on training patients only) and then a learned linear head; in the survival models each branch is standardized and projected to 64 dimensions. The vector lengths also differ by encoder (median about 18, 8, 19 and 0.7), so downstream code normalizes them.

#### What other ways of pooling are there, and are they worth trying?

Mean pooling averages all tile vectors into one slide vector. Alternatives:

- Mean plus spread: also store the standard deviation or a few quantiles across tiles. Cheap, keeps some of the heterogeneity that a mean erases.
- Max pooling: keeps the strongest tile response per feature; sensitive to outlier tiles.
- Cluster-based pooling: cluster tiles into prototype tissue types and use the share of tiles in each cluster (or a Fisher-vector style summary).
- Attention pooling (multiple-instance learning, such as ABMIL or CLAM): a small network learns a weight per tile. It needs a training signal, so with about 330 patients it overfits easily.
- Pretrained slide encoders (TITAN, PRISM, Prov-GigaPath): a model trained on whole slides gives one vector per slide with no training on our side.
- Patch-level alignment: align individual tile vectors to the patient's other modalities.

Worth trying first, in my view: mean plus standard deviation (a few minutes, since the tile features are saved) and a pretrained slide encoder, which is just another encoder in the existing comparison. Attention pooling only if the training signal and data allow. The literature cited in the notebook (the TITAN paper) reports mean pooling as competitive with attention-based methods, but that is not shown on our data.

#### What is fp16 for UNI, UNI2-h and KEEP and fp32 for CONCH?

They are two ways of storing a number. fp32 uses 32 bits (about seven decimal digits of precision), fp16 uses 16 bits (about three digits). fp16 halves memory and runs faster on a GPU, which matters when encoding millions of tiles. The cost is tiny rounding differences. UNI, UNI2-h and KEEP run in fp16; CONCH is small and TRIDENT also runs it in full precision, so it stays at fp32. Part D checks the shortcut numerically: the cosine similarity between fp16 and fp32 outputs was at least 0.99996, so the difference is negligible. The saved tile features are stored in half precision.

#### Stain normalization: what was the conclusion and the final decision?

Reinhard normalization lowered site predictability from 0.750 to 0.630, a drop of 0.12, which is more than the 0.05 required. But it also lowered the papillary AUC by 0.030 (limit 0.02) and the same-patient top-1 retrieval by 0.072, so the rule fixed in advance said do not adopt. Final decision: no stain normalization for the full run (STAIN = none). Caveats: the AUC drop has a 95 percent interval of minus 0.019 to 0.079 and the pilot cannot resolve differences below about 0.1; Reinhard still left site predictability at about 12 times chance, so site-held-out splits remain the real safeguard. The frozen Reinhard reference is saved for external datasets such as CHIMERA.

#### Why two feature sets for CONCH and KEEP?

Both are vision-language models: an image encoder (the backbone) followed by a projection that maps the image vector into a space shared with text. The notebook saves both. The projected vector (CONCH 512, KEEP 768) lives in the model's own image-text space, intended for text-anchored alignment through that model's own text encoder. The backbone vector (CONCH 512, KEEP 1,024) is taken before the projection and keeps more of the image information, because the projection is trained to match text.

Our experiments tested both. The KEEP backbone did best (gene-to-slide top-5 0.510 on random splits against 0.478 for projected KEEP) and became the main slide embedding. Note that our text anchors used GatorTron and BGE, not CONCH's or KEEP's own text encoders, so the projected vectors are not aligned with our text.

#### How do the Part D checks guard against weak or shortcut-driven vectors, and what do the results mean?

Part D detects problems; the actual guards come in later notebooks. Weak vectors: if the slide vectors were noise, two slides from the same patient would not sit close, so the same-patient retrieval is a check. Shortcut risk: site predictability measures how much hospital information a vector carries; high values flag that a later alignment could succeed by matching hospital instead of biology.

"Retrieval 0.81 to 0.90 top-1" means that for slides whose patient has another slide, the other slide is the single nearest neighbor of the query 81 to 90 percent of the time, across the four encoders, against a chance of well under 1 percent. "Site predictability 0.48 (CONCH) to 0.84 (UNI)" means a classifier can name the hospital from the vector with 48 to 84 percent balanced accuracy, against 5 percent by chance, so every encoder carries a strong hospital signature, UNI most and CONCH least.

Both numbers can be inflated by the same cause: one patient's slides were stained and scanned together, so part of the retrieval is site and stain similarity. The guards used later: site centering, site-held-out splits, shuffled-pairing controls and same-site retrieval (notebooks 02 to 04).

#### What is the papillary AUC?

A check that the slide vector still carries tumor morphology. The label is the histological subtype from the clinical table, papillary (133 patients) against non-papillary (273), a visible growth pattern. Grade is unusable because 95 percent of tumors are high grade. A logistic regression is trained on the patient-level slide vector with cross-validation, and the AUC is the probability that a random papillary patient gets a higher score than a random non-papillary patient: 0.5 is chance, 1.0 is perfect.

It is reported with a site-only baseline, because the subtype is partly confounded with the hospital: predicting the label from the site alone gives an AUC of about 0.71. In the full run all four encoders scored 0.69 to 0.73, at that baseline, so the metric cannot show that the vectors capture morphology beyond site and cannot separate the encoders. It is not known whether the probe is too weak or the label too noisy.

#### What is split-half reliability?

For a sample of slides, the tiles are randomly split into two halves, each half is averaged into a slide vector, and the cosine similarity between the two vectors is computed. Close to 1 means the slide vector is stable: it does not depend on which tiles were included. All four encoders scored about 0.9995. The caveat is that this is probably inflated, because every slide vector contains a large component shared across slides (the average appearance of tissue), so any two slide vectors, even from different patients, may already have a cosine close to 1. A between-slide baseline would make the number informative.

#### What should be added to notebook 01 to fill gaps or be more robust?

In priority order: (1) a site-controlled retrieval check (candidates restricted to the same site); (2) a site-held-out version of the papillary check, or a better label, so the biology check is not at the site baseline; (3) a stronger reliability check (half-slide retrieval against all slides, or split-half after removing the shared mean, with a between-slide baseline); (4) a full-run quality check of tissue masks (tile-count outliers and an image grid) and the effect of the 20,000-tile cap; (5) a provenance file recording the settings, model versions and package versions; (6) optional: mean plus standard deviation pooling and a similarity (CKA) comparison between the four encoders. Also fix the slide count in the intro (457, not 456).

#### Should we add other pooling methods?

Yes, two, as exploratory work with a rule set in advance. (1) Mean plus standard deviation pooling: the tile features are saved, so it needs only a re-read of the tile files (about 10 to 30 minutes per encoder on CPU, as in notebook 03). Build patient vectors from the KEEP backbone and UNI2-h, run notebook 04's gene-to-slide direct alignment on the same folds, and adopt it only if the held-out-site top-5 improves by more than the fold spread (about 0.03) in most folds. The reason it might help: bulk gene expression reflects a mixture of cell states across the tumor, and the spread of tile vectors carries heterogeneity that a mean erases. That is a hypothesis. (2) A pretrained slide encoder (TITAN, PRISM, Prov-GigaPath) as another encoder in the comparison; it needs access and GPU time, so later. Not now: attention pooling, which needs a training signal and overfits with about 330 patients.

#### Papillary AUC explained again, with an example

Pick one papillary patient and one non-papillary patient at random. The AUC is the chance that the model gives the papillary patient the higher score. 0.5 means the model cannot tell them apart; 1.0 means it always can. How it is computed: the patient's slide vector (the average of their slides) goes into a logistic regression that predicts papillary versus non-papillary, scored on held-out patients by cross-validation.

Why there is a site-only baseline: hospitals differ in how many papillary cases they contributed, so a model that only knows the hospital already scores about 0.71 (95 percent interval 0.60 to 0.81). If the slide vector scores about the same, it may simply be recognizing the hospital. All four encoders scored 0.69 to 0.73, so the check could not show the vectors capture morphology beyond the hospital.

#### What does "the AUC drop is uncertain and Reinhard left the site signal at about 12 times chance" mean?

The AUC drop of 0.030 was measured on 127 patients. To see how much it could move by chance, patients were resampled 2,000 times and the drop recomputed each time. The 95 percent range was minus 0.019 to plus 0.079: it includes zero, so the data cannot tell whether Reinhard hurts at all, and the observed 0.030 may be noise. The pre-agreed rule said do not adopt because the point estimate was above its 0.02 limit; that is a conservative rule followed as written, not evidence of harm.

Site predictability after Reinhard was still 0.63, against 0.05 by chance, about 12 times chance: even after the color normalization, a classifier can name the hospital from the vector 63 percent of the time. Hospitals also differ in scanner, section thickness, tissue preparation and patient mix, which color normalization does not touch. So normalization or not, downstream tests must hold out whole hospitals (site-held-out splits) to check that results do not depend on recognizing a hospital.

#### Does it make sense to use GatorTron and BGE instead of CONCH's or KEEP's own text encoders?

Yes, and it is true that this removes most of the original reason to prefer CONCH and KEEP. The notebook 01 design table chose them partly because their vectors are text-aligned, which was meant for text-anchored alignment through their own text encoders. Our project changed: the text target is a patient-level description (age, stage, mutated genes) and the knowledge graph is built in BGE space, so BGE is needed regardless. As I understand them, CONCH's text encoder was trained on short image captions and KEEP's on diagnostic knowledge, so neither is likely to handle patient-level sentences well (not tested). Text anchoring also lost to direct alignment for every encoder.

In practice the encoder was chosen on performance: the KEEP backbone (the vector before the text projection) did best in gene-to-slide alignment, and UNI2-h and CONCH were close; the encoders are within about 0.05 of each other. One use of the text-aligned encoders we have not tried: zero-shot matching of slides to diagnostic phrases (for example "papillary carcinoma") through their own text encoder, which could matter if the knowledge graph has such nodes.

#### What are site centering, site-held-out splits, shuffled-pairing controls and same-site retrieval?

- Site centering: for each modality, subtract the average vector of each site's patients from that site's patients (sites with at least 5 patients), so a site's overall offset (stain, batch) is removed. It uses no pairing or outcome information.
- Site-held-out splits: the test patients come from whole hospitals that are not in the training set. This tests whether the model works on hospitals it has never seen, and prevents it from succeeding by memorizing a hospital's fingerprint.
- Shuffled-pairing control: train the same model with each patient's slide paired to a wrong patient's gene vector. It must score at chance; if it does not, there is a leak or a bug. It also shows how much apparent alignment arises without the true pairing.
- Same-site retrieval: two checks. How often the top match comes from the query's own site, against the rate expected by chance. And top-1 accuracy when the candidates are restricted to the query's own site, so the site cannot help.

#### What did we do about stain and site bias inflating the retrieval numbers?

We did not remove the bias from the embeddings: normalization was rejected by the pilot, and the vectors still carry the hospital signature. What we did, in the alignment notebooks: site centering of the features before alignment, evaluation on site-held-out splits as well as random splits, shuffled-pairing controls (at chance for every encoder), and the same-site checks. Notebook 02 results: the top match came from the query's own site 14 to 22 percent of the time (7.7 percent by chance), but with candidates restricted to the same site direct alignment still reached 0.41 to 0.53 top-1 against 0.22 by chance, so the alignment carries signal beyond site. On held-out sites omics pairs lose almost nothing and gene-to-slide goes from 0.509 to 0.434 top-5.

What we did not do: the same-patient retrieval in notebook 01 has no site-controlled version, so it remains a sanity check only.

#### Is it a problem that the papillary AUC cannot show the vectors keep tumor morphology?

"Cannot show" is not "does not". The check is uninformative, not negative, so the concern is legitimate but not confirmed. Indirect evidence that the slide vectors carry biology: gene-to-slide retrieval is about 6.6 to 7.8 times chance on held-out sites with the shuffled control at 1 time; within a single site direct alignment still beats chance by a wide margin (0.41 to 0.53 against 0.22); and the raw slide vector alone has a survival C-index of 0.597, comparable to the clinical sentence network. All of that is indirect. What is missing is a clean direct test, which is why a site-adjusted or leave-site-out morphology check is on the list of additions.

#### Shouldn't we make the inflated checks more rigorous?

Yes. Fixes: (1) same-patient retrieval with candidates restricted to the same site, and with the shared mean removed; (2) a between-slide baseline for the split-half check, plus half-slide retrieval; (3) the papillary check with whole sites held out, and a second label if the clinical table has a less site-confounded one; (4) bootstrap intervals on every full-run metric (they are point estimates now); (5) a full-run quality check of the tissue masks and of the 20,000-tile cap; (6) a provenance file. These are planned as a Part E of notebook 01.

#### Split-half reliability in plain Chinese (the result is about 0.9995)

做法：把同一張切片的 tile 隨機分成兩半，各自平均成一個切片向量，再算兩個向量的 cosine 相似度。0.9995 的意思是：兩半幾乎一模一樣，所以切片向量不太會因為抽到哪些 tile 而改變，tile 數量夠多、結果穩定。

但這個數字可能太樂觀：所有切片的向量都有一個很大的共同成分（像是組織切片的平均長相），所以就算是兩個不同病人的切片，cosine 也可能已經有 0.98 或 0.99。比喻：所有人的座標都在同一個城市裡，兩個點很近，不代表它們是同一個地點。所以 0.9995 只能說明同一張切片的兩半很像，不能說明這個向量能分辨不同病人。要讓它有意義，必須和不同切片之間的相似度比較，或先扣掉共同成分再算。

#### Pooling follow-ups: mean plus standard deviation, pretrained slide encoders, max pooling

Mean plus standard deviation: added to the plan, with the paired test against mean pooling described earlier.

Pretrained slide encoders are not plain mean pooling. They take the tile embeddings together with the tile coordinates and run a transformer that was trained on whole slides, so it learns how much each tile matters and uses where the tiles are. Examples, as I understand them: TITAN (built on CONCH v1.5 tile features), PRISM (Virchow tile features) and Prov-GigaPath (a LongNet slide encoder). Each needs its own tile encoder at its own magnification, so our UNI and KEEP tile features cannot be fed in; using one means re-encoding the slides, getting access (some are gated) and GPU time.

Max pooling: cheap to compute in the same pass over the tile files, but with low expectations: a maximum over 10,000 or more tiles is dominated by outlier tiles (pen marks, blur, folds). A high quantile or the mean of the top-k tiles is more stable. To avoid picking the best of many variants, the primary comparison is mean plus standard deviation against mean; max and quantile are reported as descriptive only.

#### Is text anchoring losing because of poor text? Can we test it with CONCH's and KEEP's own text encoders?

Mostly yes, with a correction. The text in this cohort carries little patient-specific information: text-to-gene retrieval is about 4.6 times chance against 16 times between omics, and each modality aligns to the text anchor itself only weakly (top-1 0.03 to 0.06 against 0.013 chance). Two modalities that connect only through text cannot match each other better than the text can tell patients apart. The setting also favors direct alignment, because every patient has every modality; the case anchoring is meant for (modalities never observed together) was not tested. The correction: even with the much better molecular sentence, anchored modality-to-modality alignment (gene pairs about 10 times chance, other pairs about 6) stayed below the shared space (11.7 and 7.3), so the bottleneck is not only the wording of the text. The conclusion is that anchoring is not a bad method, but with the text this cohort can supply, in this setting, it is worse.

A test with their own text encoders (not yet run, inference only): (1) embed each patient's sentences (base clinical, molecular, report-field) with the CONCH or KEEP text encoder; (2) take the saved projected slide vectors (CONCH 512, KEEP 768), which already live in that text space; (3) with no training at all, measure how often a slide is nearest to its own patient's sentence among held-out patients, on random and site-held-out splits, with shuffled controls; (4) then add a small trained linear head and align gene expression to the same text space, to compare slide-to-gene retrieval through their text space against the GatorTron and BGE anchors (3.6 and 3.3 times chance for text-to-slide on the base sentence). Cautions: these encoders have short text limits (about 128 to 256 tokens), so the rich sentences must be truncated; and they were trained on captions and diagnostic knowledge, so patient-level sentences may be a poor fit. Slides could also be matched zero-shot to diagnostic phrases such as papillary or non-papillary carcinoma.

#### What does "within the same site direct alignment reached 0.41" mean? Are 41 of 100 pairs matched?

Close, but with a caveat. For each query (a patient's gene vector), the candidates are limited to the other patients from the query's own site, and top-1 accuracy is the share of queries whose true slide is ranked first among them. 0.41 means about 41 of 100 queries put the true partner first. Chance on that same task was 0.22, because a site has only about four or five patients (1 divided by that number). So within a site the lift is about 2 times chance (0.41 to 0.53 against 0.22), while on the full test pool of about 76 patients top-1 was about 0.08 to 0.14 against 0.013, roughly 7 times chance. The within-site pool is much smaller and easier, so the numbers are not comparable; and each query is ranked independently (two queries may pick the same slide), so it is not a one-to-one matching. The honest reading: the signal beyond site is real, but smaller than the overall retrieval suggests; part of the overall retrieval comes from site cues. This statistic comes from notebook 02, before site centering was introduced.

#### Does the split-half result mean slides from different patients are very similar?

Partly, but the split-half number does not show that. It only says two halves of the same slide are nearly identical. How similar slides of different patients are has not been measured. Foundation-model vectors typically share a large common component, so the raw cosine between any two slides is probably high, but that does not mean they cannot be told apart: retrieval works on ranks, not on absolute similarity, and the same-patient top-1 of 0.81 to 0.90 among about 450 slides shows that a patient's slides are closer to each other than to others (partly because of shared site and stain). To measure it: report the cosine for four groups (two halves of one slide, two slides of one patient, different patients at the same site, different sites), raw and after subtracting the mean vector.

#### What do the Part E results of notebook 01 show, and how far can we trust them?

Part E (run Oct 19) fills the blind spots of Part D. In plain words:

- E1, how similar are slide vectors? After removing the shared mean, two halves of one slide have cosine 0.999, two slides of one patient 0.86 to 0.93, different patients at the same site 0.24 to 0.28, and different sites about -0.04. That ladder is what a healthy vector looks like. The same-site rung stays above the cross-site rung, so some site or stain signal is left. Raw cosines for CONCH and KEEP look high everywhere (0.70 to 0.73 between different sites) because all vectors share a large common direction, so only the centered numbers are informative.
- E2, same-patient retrieval. A slide's nearest neighbour is the patient's other slide in 0.81 to 0.90 of cases over all slides, and in 0.88 to 0.94 when only same-site candidates are allowed (chance 0.12). So it is not just a site shortcut. It can still partly reflect a stain batch shared by a patient's slides, so it is a weaker claim than "the vector captures morphology". With 97 queries the intervals are wide (about plus or minus 0.08), so UNI (0.897) and CONCH (0.814) cannot be told apart.
- E3, half-slide retrieval is 1.0 for every encoder. Two random halves of one slide always find each other, so the vector is stable, but the test is saturated and says nothing about which encoder is better.
- E4, papillary AUC with sites controlled. With whole sites held out the AUC is 0.63 to 0.71 (KEEP 0.706, interval 0.64 to 0.76); within a single site it is 0.57 to 0.63. Both are above 0.5, so morphology survives when the site cannot help, but the signal is modest. The earlier random-split AUC (about 0.7) sat at the site-only baseline (0.709) and could not show that.
- E5, intervals. The 95 percent intervals come from resampling patients 1,000 times. Site balanced accuracy is UNI 0.84, UNI2-h 0.83, KEEP 0.69, CONCH 0.49 (chance far lower), so CONCH carries the least site signal. The repeated warning "y_pred contains classes not in y_true" is harmless: small sites vanish from some resamples.
- E6, tile cap. 162 of 457 slides hit the 20,000-tile cap, but the mean of only 250 random tiles already has cosine 0.998 with the mean of all tiles, so the cap changes nothing. 23 slides have unusually few tiles (803 to about 3,000); the mask overlays should be checked by eye.
- E7, provenance. A JSON file records the settings, package versions, model commit hashes and a hash of the slide list so the run can be reproduced.

What Part E cannot show: that mean-pooled vectors keep fine tumor morphology (the AUCs are modest), or that stain batch has no part in same-patient retrieval.

#### Did richer pooling (mean plus standard deviation, maximum, 90th percentile) help? How was the decision made?

The test (notebook 12, run Oct 19). Each slide's tile features were summarized four ways: the mean (what we use), the mean plus the per-feature standard deviation, the per-feature maximum, and the per-feature 90th percentile. Each was fed into the same direct gene-to-slide alignment on identical folds (KEEP backbone and UNI2-h; fixed settings; random and held-out-site splits; 5 folds, 2 repeats, 2 seeds). The rule was written before the run: adopt mean plus standard deviation only if its held-out-site top-5 improves by at least 0.03 over the mean and it wins in at least 8 of the 10 folds. Max and 90th percentile were descriptive, so that the best of several variants could not be picked after the fact.

Result. Mean plus standard deviation: -0.002 (KEEP backbone, better in 4 of 10 folds) and +0.003 (UNI2-h, 5 of 10) on held-out sites, with a fold spread of about 0.03. Maximum was worse by 0.05 to 0.10. The 90th percentile matched the mean. The shuffled-pairing control sat at chance (0.058 to 0.071), so nothing leaked. Decision: keep the plain mean.

Why it makes sense. A mean can hide how much tiles vary, and bulk gene expression is a mixture, so the spread seemed worth testing. It did not help: the information a bulk slide summary can carry about gene expression, and the number of paired patients (about 330 for training), look like the limits, not the pooling. The maximum is dominated by outlier tiles such as pen marks or blur, which fits it being worse. Mean plus standard deviation also lowered site predictability (balanced accuracy 0.79 to 0.74) and the held-out-site papillary AUC (0.677 to 0.641) for KEEP, so there is no hidden gain it traded against.

What it does not show: pretrained slide-level encoders and attention pooling were not tested, and a gain below the fold spread of about 0.03 would not have been detectable.

PCA-size check (Oct 20). Because mean plus standard deviation doubles the features before the reduction, the test was repeated with 32 instead of 64 components (a sensitivity check; the rule stays at 64). Mean plus standard deviation minus the plain mean on held-out sites was +0.006 (KEEP backbone, 7 of 10 folds) and +0.007 (UNI2-h, 5 of 10) at 32, against -0.002 and +0.003 at 64; on random splits +0.015 (8 of 10) and +0.002 at 32. The rule needs +0.03 and 8 of 10 folds, so it fails at both sizes for both encoders, and the fold spread is 0.02 to 0.03, so the 32-component hints for KEEP are inside the noise. The maximum is still clearly worse (-0.05 to -0.11) and the 90th percentile is about equal to the mean. So the null is not an artefact of the PCA size: the plain mean stays.

## Survival analysis basics

#### What does censored data mean?

Censored means we know part of the answer but not all of it. In survival data the event is death. For a patient still alive at the last follow-up, we do not know when, or whether, they died afterwards; we only know the survival time is at least their follow-up time. This is right censoring, the usual kind.

| Patient | Follow-up (months) | What we know |
|---|---|---|
| A | 6 | died at 6 |
| B | 14 | died at 14 |
| C | 20 and still alive | alive at 20, then lost to follow-up |
| D | 30 and still alive | alive at 30, study ended |

Do not drop C and D: that throws away the information that they survived long and biases results toward early deaths. Do not treat them as deaths at 20 and 30: that is wrong. Survival methods use them as evidence of survival up to a point. In our data, 230 of 409 patients are censored. The key assumption is that censoring is unrelated to prognosis; if sicker patients dropped out more, estimates would be biased, and we cannot test that here.

#### Overview: survival models, Cox loss, C-index and the standard evaluation metrics

Survival models relate features to the time until an event. Two quantities matter: the survival function S(t), the probability of surviving beyond time t, and the hazard h(t), the instantaneous risk of the event at time t among patients still alive. Kaplan-Meier estimates S(t) without a feature model. Cox proportional hazards is the standard regression model. Ours is a neural-network Cox model: a small network outputs a risk score, trained with the Cox loss.

C-index (concordance index). Take every comparable pair of patients: one had the event at time t and the other was known to survive past t (died later or was censored later). A pair is concordant if the patient who died earlier has the higher risk score; tied scores count half. C-index = concordant pairs divided by comparable pairs. 0.5 is random and 1.0 is perfect. Pairs where both patients are censored, or one is censored before the other's death, are not comparable. For the four patients above, A should have the highest score, then B; C and D cannot be ordered. Our values: a plain Cox model on age, stage, grade and sex scored 0.657 and the best fusion 0.672; the fold-to-fold spread is 0.04 to 0.05, so differences under about 0.02 are noise. Limits: it measures ranking only, depends on the amount of censoring, and compresses the whole follow-up into one number. Harrell's version is the common one; Uno's corrects for censoring.

Common metrics.

| Metric | What it answers | Notes |
|---|---|---|
| C-index | Does the score order patients correctly? | Standard first number; Harrell's or Uno's |
| Time-dependent AUC | At a horizon such as 2 years, does the score separate those who died by then from those who survived? | Needs a time horizon |
| Brier score, integrated Brier | Are predicted survival probabilities close to what happened? | Needs probabilities; the Cox-loss network gives none without a baseline-hazard step |
| Calibration plot, D-calibration | Do predicted risks match observed rates? | Same limitation |
| Kaplan-Meier curves | Do low-risk and high-risk groups separate visually? | Split by score, for example at the median |
| Log-rank p-value | Is the difference between the two curves bigger than chance? | Requested by the lead |
| Hazard ratio with 95 percent interval | How much higher is the high group's risk, and is it reliably different from 1? | Interval should not cross 1; depends on the cutpoint |

The lead asked for more than the C-index because the group-based metrics answer a different, more clinical question: does the score separate two groups well enough to matter?

Cautions: choose the high and low threshold without looking at test outcomes (for example the training patients' median score); out-of-fold scores from different models are not on one scale, so use each fold's own threshold or pool ranks; a new model adds value only if it beats age, stage, grade and sex. Notebooks 09 and 10 do not yet report Kaplan-Meier curves, log-rank p-values, hazard ratios or calibration.

#### What do you mean Kaplan-Meier is the standard no-model estimate of S(t)?

"No-model" means no features and no assumed shape for the curve. Kaplan-Meier needs only each patient's follow-up time and whether the event was observed, and returns an estimate of S(t) for that group. A Cox model, by contrast, uses features to give each patient a risk score. Kaplan-Meier describes a group; it cannot say which patient is higher risk and cannot adjust for age or stage. To compare groups you draw one curve per group.

How it works: S(t) starts at 1. At each time when someone died, it drops by the fraction of patients still at risk who died; between deaths it stays flat. Censored patients leave the at-risk group without causing a drop.

```javascript
S(t) = product over death times t_k up to t of (1 - d_k / n_k)
d_k = deaths at t_k,  n_k = patients still at risk just before t_k
```

Worked example, six patients: died at 6, censored at 8, died at 14, censored at 20, died at 25, censored at 30.

| Time | At risk | Deaths | S(t) after this time |
|---|---|---|---|
| 6 | 6 | 1 | 1 x 5/6 = 0.833 |
| 8 | (censored, leaves) | 0 | 0.833 |
| 14 | 4 | 1 | 0.833 x 3/4 = 0.625 |
| 20 | (censored, leaves) | 0 | 0.625 |
| 25 | 2 | 1 | 0.625 x 1/2 = 0.313 |

Median survival is where S(t) first falls to 0.5 or below: 25 months here. The tail of a curve is unreliable when few patients remain.

#### What is the classic Cox model like?

The classic Cox model gives each patient a risk score that is a weighted sum of their features:

```javascript
r(x) = b1*x1 + b2*x2 + ... + bp*xp
h(t | x) = h0(t) * exp(r(x))
```

The weights b are found by minimizing the Cox loss (explained in the Cox loss question below); h0(t) is a shared baseline hazard that the model never has to specify. Each weight is readable: exp(b) is the hazard ratio for a one-unit increase of that feature. Illustrative numbers: a weight of 0.03 for age means each extra year multiplies the hazard by exp(0.03) = 1.03, and ten extra years by exp(0.3) = 1.35; a weight of 0.5 per stage step means each stage step multiplies it by exp(0.5) = 1.65.

Our plain baseline is this model (lifelines CoxPHFitter with a ridge penalty of 0.1) on age, stage (1 to 4), high grade and sex, standardized. It scored a C-index of 0.657.

Limits: the score is linear in the features (no interactions unless added by hand); it needs few features compared with the number of events (a common rule of thumb is about 10 events per feature, so about 18 features for our 179 events); high-dimensional embeddings need dimension reduction or a strong penalty, as in notebook 09. It outputs a risk score; predicted survival probabilities need the baseline hazard estimated afterwards (the Breslow estimator).

#### Cox proportional hazards in more detail: hazard ratio and "proportional"

Hazard. h(t) is the rate at which events occur at time t among patients still alive at t (events per unit time). It is a rate, not a probability, and can exceed 1.

Hazard ratio (HR). The ratio of two patients' hazards, or two groups': HR = h_A(t) / h_B(t) = exp(r_A - r_B). HR 2 means that at any moment, A's risk of dying is twice B's, among those alive. HR 1 means no difference; below 1 means lower risk. For a yes/no feature such as high grade, HR = exp(b). A result such as HR 1.4 with 95 percent interval 1.1 to 1.8 does not cross 1, so the difference is statistically reliable at the 5 percent level; an interval of 0.9 to 2.1 crosses 1 and does not rule out no effect. HR describes a rate, not "twice as long to survive".

"Proportional". The model assumes the hazard ratio between any two patients is the same at every time: the baseline h0(t) can rise and fall arbitrarily, but it is shared, so the two patients' hazards move together, always in the same ratio. If high grade has HR 1.5 at 6 months, the model assumes it also has HR 1.5 at 5 years. The curves are tied by:

```javascript
S_A(t) = S_B(t) ^ HR
```

Illustrative: if B's 24-month survival is 0.60 and HR is 2, A's is 0.60 squared, 0.36.

When it fails. An effect that fades (for example a surgery risk that is front-loaded) or a treatment whose benefit appears late. Warning signs: Kaplan-Meier curves that cross, and a significant Schoenfeld residual test. Then the single HR is only an average over time. For ranking patients (the C-index) the assumption matters much less than for interpreting the HR.

#### How is a neural-network Cox model built?

Idea: keep the Cox setup (one risk score per patient, trained with the Cox loss) but let a neural network produce the score from many inputs, nonlinearly.

Our implementation (the file fusion_lib.py, used in notebooks 09 and 10):

- Inputs, called branches: each is a feature table, such as the clinical-sentence embedding, a modality's PCA features, an aligned embedding, the mean aligned vector, CT or slide embeddings, or the Cox-screened omics block. Each branch is standardized on the training patients.
- Per-branch encoder: a linear layer to a common 64-dimensional space followed by ReLU. The omics block first goes through a small MLP of 128, 64 and 48 units with dropout.
- Fusion operator: combines the branches into one vector. Options: single (one branch only), average, learned gate, concatenation with a linear or MLP head, product, late fusion (a score per branch, averaged), low-rank bilinear, cross-attention and Kronecker product.
- Head: a final linear layer gives one number per patient, the log-hazard r. There is no final activation.
- Training: the Cox loss over the whole training fold at once (about 330 patients), Adam with learning rate 0.001 and weight decay 0.0001, dropout 0.3, 200 epochs, 3 seeds.
- Evaluation: the held-out fold's C-index, using minus r as the predicted survival ordering; mean over 5 folds.

With one branch and the single operator this is a small Cox network on one embedding. The trade-off against the classic Cox model: it can capture nonlinear patterns and take high-dimensional inputs, but with about 330 training patients and 179 events it overfits easily, which is why the four-variable Cox model is hard to beat.

#### The Cox loss in more detail

The loss asks, at each death, how likely it was that this particular patient was the one who died, given everyone still at risk and their scores.

```javascript
loss = - average over patients i who died of [ r_i - log( sum over j in risk set of exp(r_j) ) ]
risk set at time t_i = all patients whose follow-up time is at least t_i
```

The bracket is the log of a softmax: exp(r_i) divided by the sum of exp(r_j) over the risk set is the probability that i is the one who died. Illustrative example: three patients are at risk at month 6, with scores A 1.0, B 0.0 and C 0.5, and A dies. A's probability is e\^1.0 / (e\^1.0 + e\^0.0 + e\^0.5) = 2.718 / 5.367 = 0.51, so A's loss term is minus log 0.51 = 0.68. If A's score had been minus 1.0, the probability would be 0.12 and the term 2.10. So the loss is high when the patient who died had a low score, and the model learns to give higher scores to people who die earlier.

Details:

- Censored patients have no loss term of their own. They count in the risk set while they are being followed and drop out after their last follow-up, which is how censoring is handled correctly.
- Only differences matter: adding the same number to every score cancels out of the ratio, so the scores are relative. The baseline hazard also cancels, which is why it is called a partial likelihood and why the model needs no assumption about the baseline. The price is that the output is a ranking score, not a probability or a time.
- In the code: patients are sorted by time, longest first; a running log-sum-exp of the scores gives the log of the risk-set sum for each patient; deaths are averaged. Tied times use the Breslow approximation (all tied patients share a risk set).
- Full batch: the whole training fold is one batch, so every risk set is complete. Small random mini-batches would shrink the risk sets and make the loss noisy.
- Overfitting: the loss can be pushed down by memorizing the training patients, so we use dropout, weight decay, a fixed number of epochs and out-of-fold evaluation.

#### Should a neural-network Cox model beat the linear one? What is the four-variable model? Would simplifying the network help?

Is the reading right? A neural network can represent more than a linear model, but it does better only when there is enough data to learn the extra flexibility reliably. With limited data the extra flexibility mostly fits noise (the bias-variance trade-off). For survival data the number of deaths matters more than the number of patients; we have 179.

Correction 1: the comparison mixes two things. The 0.609 is a network on the GatorTron clinical-sentence embedding (1,024 numbers that only indirectly encode age, stage and grade); the 0.657 is the classic Cox model on four clean structured variables. The cleaner comparison uses the same four variables in both: the network scored 0.647 and the Cox model 0.657. That 0.01 gap is far inside the 0.04 to 0.05 fold spread, so they are effectively equal. We have no evidence that nonlinearity helps here; age, stage, grade and sex may act close to linearly on the log-hazard.

Correction 2: too little data is one explanation, not the only one. The other is that the extra inputs hold no usable information beyond the four variables; the placebo and confirmation results lean that way. A learning curve (train on 25, 50, 75 and 100 percent of the patients) would separate them: a network that keeps improving with more data is data-limited, and one that stays flat is missing signal.

Four-variable Cox model. Four input features means four learned weights, one per feature, and no intercept (the baseline hazard is handled separately). The features are age, stage, high grade and sex. Stage enters as one number from 1 to 4, so each step up is assumed to add the same amount to the risk; it is not one weight per stage category.

Would simplifying the network help? Probably, but it would most likely bring the network up to the Cox baseline, not clearly above it. Options:

- Fewer inputs: reduce the embeddings to a few principal components. Notebook 09 did a version of this (penalized Cox with the first k components of one extra branch): at k = 10 it looked like +0.015 to +0.02, but the pre-specified confirmation gave +0.004.
- Smaller network: fewer units, or no hidden layer. A network with no hidden layer and a linear head is the classic Cox model.
- Stronger regularization: more weight decay and dropout, early stopping, averaging over seeds; tune with nested cross-validation (already an open item).
- Clinical score plus residual: keep the four-variable Cox score fixed and let a small network learn only what the embeddings add. Any gain would be clean evidence that the embeddings add something.

The honest limit: simplifying makes the network a more stable version of the same model. It beats the Cox baseline only if the extra inputs carry information the four variables do not, and so far that has not been detected.

#### Did we run a learning-curve experiment showing we are data-limited?

For alignment, yes. For survival, no. The learning curve was run in notebook 03, Part A, and it is about the alignment model (direct gene-to-slide contrastive alignment), not the survival network. The alignment model was trained on 25, 50, 75 and 100 percent of the training patients and tested on the full test fold. The curve was still rising at 100 percent, with no flattening: UNI2-h on random splits 0.174, 0.215, 0.289, 0.371; KEEP backbone 0.171, 0.195, 0.280, 0.365; the last 25 percent of patients added +0.06 to +0.085 top-5. So alignment is data-limited.

That statement does not carry over to the survival network, which is a different model with a different loss and different data (409 patients, 179 deaths). No learning curve was run for survival, so we cannot say the survival network is data-limited. It is plausible, but not shown.

How to test it: train the neural network and the four-variable Cox model on 25, 50, 75 and 100 percent of the training patients, scoring on the same test folds. A network that keeps improving and closes the gap is data-limited; one that stays flat is missing signal.

#### How did we decide to use only four features in the Cox baseline?

It was not the result of a selection process. The four variables (age, AJCC pathologic stage, high grade, sex) were chosen by hand as the conventional, minimal set of prognostic clinical variables in the table, to calibrate what the clinical data alone can do. No search over other clinical columns was run. The earlier ICE notebooks used a stage-only baseline (0.627); the four-variable Cox model scored 0.657 on the same folds.

How they are coded: age as a number; stage as one number, 1 to 4, from the strings Stage I to Stage IV (2 of 411 patients have no stage and are filled with the training median); high grade as yes or no; sex as yes or no. Everything is standardized on the training patients, with a ridge penalty of 0.1.

Two things about the baseline worth knowing: the cohort is almost all stage II to IV (131, 141 and 135 patients, only 2 at stage I), and grade is almost constant (387 of 408 high grade, 21 low), so grade carries little information. In practice the baseline is mostly age, stage and sex.

The baseline sets the bar. A richer clinical model (for example adding lymph-node status, lymphovascular invasion or smoking) could score higher and make the embeddings harder to beat; a weaker baseline would make them look better than they are. The conclusion "no demonstrated benefit" is relative to these four variables, and a systematically selected clinical set has not been tested.

#### The linear Cox model does as well as the neural network, so why evaluate with the neural network?

The network is the vehicle, the linear Cox model is the reference. The aim is not to find the best survival predictor. It is to test whether the aligned or fused multimodal embeddings add prognostic information beyond clinical variables. A linear Cox model on four variables cannot take a 1,024-dimensional embedding or combine several branches; the neural-network Cox model can, and it can be trained end to end. The lead confirmed this setup in the meeting.

The two are compared directly in every notebook: fusion of aligned embeddings 0.660 and the best Cox-screened fusion 0.672, against the plain Cox model at 0.657. The conclusion is drawn from that comparison.

The linear Cox model is not only a baseline. The pre-specified confirmation on new split seeds used a penalized linear Cox model on the clinical variables plus the first 10 components of the mean aligned vector, not the neural network; it gave +0.004.

Also, "does better" is too strong: the four-variable Cox model scored 0.657 and the network on the same four variables 0.647, a gap well inside the 0.04 to 0.05 fold spread. Treat them as tied.

#### Should we add code to choose the clinical variable set systematically?

Yes, but carefully, and a pre-specified second baseline comes first. The four variables were picked by hand, so the bar the embeddings have to clear was never tested against a better clinical model. A stronger clinical baseline answers the objection "you compared against a weak baseline".

Why it needs care. With 179 deaths, choosing among many variables overfits easily, and selecting on the same folds that are scored makes the baseline look better than it is. The rules I would use:

- Candidates fixed in advance: clinically sensible variables known at diagnosis or surgery (for example lymph-node status, lymphovascular invasion, smoking, tumor mutational burden, histologic subtype), about 10 to 15 of them. Never survival or follow-up fields, tumor status, new tumor events, treatment response, adjuvant therapy, or the tissue source site. Leave out variables already contained in stage (the T and N components).
- Selection inside the training folds only (nested cross-validation): a penalized Cox model (lasso or elastic net) or forward selection by inner-fold C-index, never looking at the test fold.
- A cap on size: roughly 10 deaths per variable, so at most about 18.
- Report how stable the choice is: how often each variable is selected across folds, and compare with the fixed four variables on the same outer folds.

Order I would do it in: (1) a fixed second baseline with a handful of added variables chosen before looking at results; (2) the nested selection as a check. Expect the differences between clinical sets to sit mostly inside the fold noise of 0.04 to 0.05; the main value is a defensible baseline, not discovery. A stronger baseline will make the embeddings harder to beat, which is the point.

#### What did the survival learning curve on new splits show? Is the gain from the aligned embeddings real?

The question. Earlier, a penalized Cox model with the four clinical variables plus 10 principal components of the aligned vector looked slightly better than the clinical-only model, and its curve kept rising as more training patients were used. That model was the winner among 30 comparisons on the original folds, so some of that is winner's curse (the best of many noisy results is biased upward). Step 11 of notebook 09 reran only this comparison on the 15 folds from three new split seeds, at 25, 50, 75 and 100 percent of the training patients.

The numbers. Gap = C-index with the extra components minus clinical-only, paired by fold:

- 25 percent of patients: -0.014 (better in 5 of 15 folds)
- 50 percent: -0.005 (6 of 15)
- 75 percent: +0.001 (10 of 15)
- 100 percent: +0.004 (10 of 15), fold sd 0.033

How to read it.

- The 100 percent row is the same 15 folds and the same model as the earlier confirmation (+0.004), so it repeats that result and is not new evidence. What is new is the shape: the gap rises with data, by +0.008 from 50 to 100 percent (positive in 12 of 15 folds).
- Part of that rise is expected even if the components carry nothing. A model with 14 weights estimates the extra 10 weights noisily when it has few patients, which pulls it below the 4-weight model; with more patients that noise shrinks and the model converges toward the clinical baseline. Only a gap clearly above zero would mean the components add information.
- At 100 percent the gap (+0.004) is far inside the fold spread (0.033), and the 15 folds reuse the same patients, so "12 of 15 folds" is descriptive, not a significance test.
- Seed by seed at 100 percent: +0.012, -0.003, +0.002. The result is not driven by one seed, but it is not consistent either.

Wording for the write-up: no detectable gain from the aligned embeddings over the clinical variables; a weak, non-significant trend with more training data cannot be excluded.

The neural networks (0.609 to 0.647) stay below the plain Cox model (0.658). Adding the aligned vector to the network on the four clinical variables lowers it by 0.011 at 100 percent. The networks with clinical inputs rise by about 0.03 from 25 to 100 percent, so they are partly data-limited, but they start and end below the simple model.

## Notebook 02: alignment comparison (gene expression and slide, direct versus text-anchored)

#### Why are a patient's slides averaged, and why six variants instead of choosing one?

Two separate things. Averaging a patient's slides: there are 457 slides but 386 patients, because some patients have 2 or 3 slides. Gene expression is measured once per patient, so each patient needs exactly one slide vector to be matched with the gene vector; a patient's slides are averaged into one (a patient with one slide is unchanged).

The six variants are not averaged together. They are six alternative slide vectors, each run through the whole experiment on its own: four encoders (UNI, UNI2-h, CONCH, KEEP), with CONCH and KEEP each in two forms (projected, and backbone before projection). The notebook asks which works best, which needs all six on the same patients and folds. The answer is that they are about equal: the fold-to-fold spread (0.03 to 0.056) is as large as the differences between them, so no encoder was chosen here. Later notebooks used the KEEP backbone as the main slide vector, and the pooling notebook also checked UNI2-h.

#### Notebook 02 from the beginning in simple terms: goal, inputs, where the text comes from, contrastive learning, steps, scores

Goal. One shared map where a patient's modalities sit near each other. This notebook tests the first simple version with two modalities, gene expression and the slide image, and asks which of two ways puts them on the same map better.

Inputs. Gene expression (log1p RSEM, about 20,000 genes, numbers, not text); the slide vector from an encoder (numbers, not text); and one clinical sentence per patient, turned into a vector by GatorTron (the text anchor). There is no separate text for genes and none for slides: the one sentence belongs to the patient. It is built from the clinical table with fixed templates, for example: Patient is a 52-year-old Male, race WHITE. Diagnosed with Papillary bladder urothelial carcinoma. AJCC stage Stage II (T2a N0 M0) tumor grade High Grade. Tumor mutational burden: 2.6 mutations/Mb. Smoking history: 4. Survival, follow-up and tissue-site fields are never used. The vector was made once on PACE-ICE and the notebook loads it from a file.

Contrastive learning, no maths. A matching game: shown 64 gene profiles and 64 slides from 64 patients, shuffled, pair them up. A small model turns each gene profile and each slide into short lists of numbers of the same length, scores each pair by similarity (cosine), and is adjusted so that the true pair scores high and all wrong pairings score low. The other patients in the batch are the wrong answers (negatives). For patients A and B, training pulls gene-A towards slide-A and pushes gene-A away from slide-B. The loss (InfoNCE, symmetric) also checks the reverse direction.

Approach 2, direct: train that game between gene and slide; positive pair = same patient.

Approach 1, text-anchored: gene and slide never meet in training. Each is trained to match the patient's clinical-sentence vector (gene-A towards sentence-A, slide-A towards sentence-A). If both land near sentence-A they land near each other, so at test time a patient's gene and slide vectors are compared in text space although they were never trained together (the ImageBind idea). It is worth trying because modalities may in future never be recorded on the same patients; the downside is that the sentence says little about the individual patient.

Steps. Load; keep patients with all three views (381 patients, 33 sites); split five folds twice, either random or with whole sites held out; reduce inputs (genes: 2,000 most variable, then standardize and PCA to 128; slides and text also to 128; PCA fitted on training patients only); train the heads (dropout, then one linear layer into a 64-number space); test by retrieval: rank about 76 held-out slides for each held-out gene vector (and the reverse) and see where the patient's own slide lands.

References. CCA (classical linear method, 16 components); a shuffled control (pairing scrambled, must fall to chance); and the anchored heads scored against the text itself.

Scores. Top-1: the true partner is ranked first (chance about 0.013). Top-5: among the first five (chance about 0.066). Only results well above chance and above the shuffled control are interesting.

Results (fixed, untuned settings). Shuffled controls sit at chance (top-5 0.057 to 0.072). Direct beats text-anchored for all six slide variants: top-5 gap +0.03 to +0.08 on random splits and +0.06 to +0.09 on held-out sites (direct better in 9 to 10 of 10 folds on held-out sites); direct top-5 is 0.27 to 0.36. Text-anchored is about the same as CCA; direct is modestly above it. On unseen sites alignment still works, about 6 to 7 times chance for top-1. Encoders cannot be ranked. Each modality aligns only weakly to the text itself (top-1 0.03 to 0.06 against 0.013 chance). The top match comes from the query's own site 14 to 22 percent of the time (chance 7.7 percent), but within the same site direct reaches 0.41 to 0.53 against 0.22, so there is signal beyond site.

What it does not test. Only two modalities, with the clinical sentence as anchor; gene, slide and text are all available for every patient, which favors direct training; settings were untuned (the anchored side used 128 dimensions, the direct side 64).

#### Does pairing by patient ID make sense without a known causal link between gene expression and slide?

You do not need a causal link. The pairing assumes only that both measurements come from the same tumor, so they share information. A caption describes its image; a gene profile and a slide are two different measurements of one underlying tumor, and a tumor with a given set of active genes tends to look a certain way. Contrastive learning learns only what is shared between the two; it does not claim that one causes the other.

The evidence that it makes sense is empirical: with the pairing scrambled, retrieval falls to chance (the shuffled control); with the true pairing it is 6 to 16 times chance on held-out patients.

Two caveats. (1) The two samples are not the same piece of tissue: in TCGA the slide is a diagnostic section and the RNA comes from another portion of the tumor, and bulk RNA averages over the sample, so the pairing is same patient, same tumor, not same cells. (2) Shared does not mean biological: shared signal can also be hospital, stain or batch, or something like stage that affects both; that is why we run site-held-out splits and same-site retrieval.

For the knowledge graph the patient is the natural node, and the patient ID is the label saying these data belong to the same node.

#### How can we come up with better text?

Tried so far (notebooks 05 to 08): richer clinical sentences (did not help on held-out sites; gains tracked how well the text reveals the hospital); fields extracted from pathology reports (no reliable gain on held-out sites; raw reports reveal the site with 0.95 accuracy); a molecular sentence of mutated, amplified and deleted known bladder-cancer genes (best; roughly doubled the text link).

Principles: the text should be specific to the patient (not just male, 52), describe something both gene and slide reflect (molecular state, tumor morphology), and not reveal the hospital. Each candidate is judged on two numbers: how well it retrieves gene and slide on held-out sites, and how well it predicts the site. See the later question on what could be obtained and what each route costs.

#### Can we use CONCH's and KEEP's own text encoders at this stage?

Not in notebook 02: there the text anchor is GatorTron, which lives in a space unrelated to the slide vectors, so the heads must learn the whole map. CONCH and KEEP are vision-language models, so each has a text encoder whose output already shares a space with its slide encoder. Notebook 13 (built, waiting for a GPU session) embeds the sentences with each tower, then does (a) zero-shot retrieval against slide vectors with no training, (b) trained text-to-slide alignment with each text source, and (c) text-anchored gene-to-slide alignment with each text source. The decision rule is fixed in advance: native text must beat BGE and GatorTron by more than the fold spread on held-out sites. Caveats: those towers were trained on short pathology captions, so sentences about age, stage and mutation burden may be unfamiliar to them; the CONCH text call was written from memory and may need a fix.

#### What is PCA, and how do we know it gives a good representation?

Each patient has about 20,000 gene values, many of which move together. PCA finds the directions along which patients differ most and re-describes each patient with the top few (like describing people by height and weight instead of 20,000 body measurements). In notebook 02 the genes go from the 2,000 most variable genes, standardized, to 128 numbers. It is fitted on the training patients only, then applied to train and test patients, and the output is whitened (every kept component rescaled to the same spread). Keeping few components matters because with about 300 training patients and 20,000 features a model would otherwise memorize.

How do we know it is good? Large variance does not prove usefulness, because variation can be hospital or batch rather than biology. Checks: held-out retrieval at different component counts (notebook 03 found 128 too many and 32 to 64 best); subtracting each site's mean before the reduction so components are not spent on hospital differences; and variance explained, which was added to notebook 02 (Step 4) together with the share of each component that is site.

#### What does it mean that the head is dropout?

The head is the small model that maps one modality into the shared space. In notebook 02 it is two layers: dropout, then a linear layer (128 numbers in, 64 out). They are not the same thing. The linear layer mixes the 128 inputs into 64 outputs. Dropout (0.2) randomly sets 20 percent of the input numbers to zero at each training step, so the model cannot rely on any single feature; this fights overfitting, like studying with random pages hidden so you learn the general idea. At test time dropout is off. Weight decay (0.01) is a second regularizer.

#### What is CCA?

Canonical correlation analysis links two sets of measurements on the same people. Imagine two judges scoring the same contestants with different criteria (gene components versus slide components). CCA finds a weighting of each judge's criteria so that their scores agree as much as possible across patients, then a second pair of weightings unrelated to the first, and so on; with 16 components each patient gets 16 numbers from each side, which are then compared. Compared with the contrastive heads: CCA is solved in one step with no training and no negatives; it is linear and can overfit with few patients, which is why it runs on PCA-reduced inputs. Our heads are also linear in this notebook, so the real difference is the objective (agreement versus contrast against wrong patients), which probably explains why they perform about equally.

#### Did we decide direct or text-anchored alignment in this notebook?

Not by notebook 02 alone. It showed direct ahead by +0.03 to +0.09 top-5, but with fixed untuned settings and unequal sizes (anchored 128-d, direct 64-d), so it was a first signal. The decision came afterwards: notebook 03 studied what limits direct alignment (learning curve and tuning); notebook 04 Part 1 tuned direct, anchored and CCA the same way and found direct 0.15 to 0.27 top-5 higher than anchored in all 12 settings; after that we continued with direct alignment for the 28 modality pairs (notebook 04 Part 2) and the gene-centred shared space (notebook 07).

Text did not disappear: it is still used as a final projection into BGE (for knowledge-graph compatibility) and as a comparison arm (anchored versus two-stage in notebooks 07 and 13). Still untested: anchoring when text is the only link (see the last question in this section).

#### Why are the three kinds of text evaluated on held-out sites?

In TCGA each hospital (tissue source site) has its own stain, scanner, patient population, era and recording habits. In a random split, test patients come from the same hospitals as training patients, so a model can learn hospital X looks and reads like this and use it on test patients from X. Text that reveals the hospital and slides that carry the stain batch would then match through the hospital, not through the patient's biology. Holding out whole sites removes that route, because the model has never seen the test hospitals. It is also the situation that matters in use (a new hospital or an external cohort).

The evidence that this matters: richer clinical sentences gained on slides on random splits and lost on held-out sites, and the gain tracked how well the text predicts the site (extended sentence with GatorTron: site predictability 0.56, the highest random-split slide lift, 5.72x, but only 2.78x on held-out sites against 3.26x for the base sentence).

#### How can the gain from richer clinical sentences track how well they reveal the hospital? Do different sites use different codes for stage?

Not different codes for stage itself. In the clinical table, the stage fields are not site-predictable: guessing the site from stage, grade, sex or age gives 0.03 to 0.14 accuracy against a 0.127 baseline (always guessing the biggest site). The extra fields in the richer sentences are the problem, because what is recorded, when and how differs by site. Checked on the 411 patients (leave-one-out guess of the site from one field; baseline 0.127):

- Year of diagnosis: 0.34. Site XF diagnosed its patients in 2004 to 2008, FD in 2008 to 2013, E7 in 2011 to 2013.
- Primary site detail 0.29, clinical T stage 0.25, performance score 0.27, AJCC staging edition 0.24, pathologic T 0.23, metastatic site 0.23.
- Staging edition: of 48 FD patients, 45 were staged with the 7th edition; of 51 XF patients, 43 with the 6th and none with the 7th; all 22 E7 and 16 4Z patients with the 7th. The stage values come from different rulebooks.
- Whether a field is filled in: occupation is recorded for 96 percent of XF patients, 56 percent of FD, 30 percent of BT and 0 percent of the 22 CF patients, so occupation: not specified is a fingerprint of the site. Performance score is missing for 67 percent of patients overall and clinical T for 57 percent.

Text made of such fields lets the model match slide and gene through the hospital; on random splits that looks like gain, on held-out sites it disappears.

#### What do the pathology report texts look like?

The reports come from the public TCGA-Reports collection (378 of 411 patients, one report each; OCR output of scanned reports). The median report is about 1,000 words and some run to 17,000 characters; about 67 percent exceed 512 tokens, so they need chunking or extraction. A short example (112 words, a cystectomy report): PRIMARY SITE: Bladder. Product of cystectomy: Papillary urothelial carcinoma of high grade infiltrating the corion and focally the. detrusor muscle with free surgical margins. Absence of angiolymphatic, sanguineous and perineural invasions. Margin of right and left ureters free of neoplasia. Urethral margin free of neoplasia. Prostate free of cancer. Lymph nodes free of tumor: (0/2). Left pelvic lymph nodes: Absence of neoplasia: (0/13)... Typical reports have sections for the final diagnosis, gross description, microscopic description and staging, in each hospital's own template. Their wording and style reveal the hospital: a simple word-based classifier predicts the site from the report with 0.951 balanced accuracy (chance 0.05), even after trimming headers and removing digits, and even using only the 44 words used in every site (0.58). So raw reports cannot be used as an anchor; we extract fixed fields (growth pattern, grade, depth of invasion, lymphovascular invasion, nodes and so on, each from a closed list with a quoted evidence phrase) into a fixed-format sentence.

#### What do the molecular sentences look like, and where did they come from?

Example for one patient: Somatic non-silent mutations: ARID2, FGFR3, KDM6A, KMT2C, TSC1. Copy-number amplification: none. Copy-number deletion: none.

Source: the cBioPortal export of the TCGA 2017 bladder paper. Mutations come from data_mutations.txt (non-silent calls); copy-number calls from data_cna.txt (high-level amplification, score 2 or more; deep deletion, score minus 2 or less). Gene lists: candidate lists of known bladder-cancer genes (38 mutated, 15 amplified, 11 deleted candidates) that I wrote from the literature, not checked against the paper's tables, then filtered to those altered often enough in this cohort (at least 4 percent), leaving 32 mutated, 12 amplified and 5 deleted genes. Mutated candidates include TP53, ARID1A, KDM6A, PIK3CA, KMT2D, RB1, FGFR3, STAG2; amplified include CCND1, E2F3, PPARG, MDM2, EGFR, ERBB2, SOX4; deleted include CDKN2A, CDKN2B, RB1, PTEN. Caveat: copy-number calls also drive expression, so part of the stronger text link is real multi-omic signal; and the lists are my own choice.

#### Can we get a morphology description of the slide, a sentence about expression programs, or subtype labels?

The key rule: any text derived from one modality makes the link to that modality trivial, so it cannot serve as an independent bridge for that modality.

(1) Morphology description of the slide. The independent route is the human pathologist's report: done, as extracted fields (but written for the cystectomy and carrying a site signature). Another route is to generate captions from the slide with a pathology vision-language model (for example CONCH zero-shot prompts such as papillary architecture or necrosis, or an open captioning model); that is possible if the model is accessible, but the text is then a function of the slide, so slide to text becomes trivial. Pathologist annotations of these slides are not part of the TCGA download.

(2) Expression-program sentence (which pathways are high or low). Fully computable from the gene table plus a free gene-set collection such as MSigDB Hallmark (per-patient pathway scores, then high and low pathways). But it is a deterministic function of gene expression, so gene to text becomes trivial and the text is not an independent anchor; it is better seen as an interpretable summary of the gene profile. The molecular sentence has a milder version of the same issue.

(3) Subtype labels. The cBioPortal clinical files here have no subtype column (the only subtype field is papillary versus non-papillary). The TCGA 2017 paper defines expression-based subtypes (I believe luminal-papillary, luminal-infiltrated, luminal, basal-squamous and neuronal), and its supplementary tables should list them per sample; alternatively a published classifier can be run on our expression; I have not checked either route. Subtypes derive from expression, so they carry the same triviality caveat; they are best used as a label to evaluate against, or as text only with that caveat stated.

#### Should we test more PCA components than 128 and 64?

Notebook 03 already tried 16, 32, 64 and 128 (KEEP backbone, random splits, direct top-5: 0.339, 0.454, 0.487, 0.365; UNI2-h 0.255, 0.357, 0.457, 0.371) and the nested search chose 32 or 64 in 19 of 20 folds. So it is an inverted U with the peak at 32 to 64, and 128 is already past it. More than 128 is not expected to help: the output is whitened, so late components, which are mostly noise, get the same weight as early ones, and with about 305 training patients there are at most about 304 components. Finer steps (48, 96) would change top-5 by less than the run-to-run noise of about 0.02. Notebook 02 now includes 256 in a size sweep (Step 4c) only to confirm the downside side of the curve.

#### What was added to notebook 02 (variance explained and the size sweep)?

A new Step 4, placed before the closing how-to-read cell; Steps 1 to 3 are unchanged and resume from their saved results file. 4a: cumulative share of variance at 16, 32, 64, 128 and 256 components, and the number of components for 50, 80 and 90 percent, for genes, text and each slide variant, plus a plot (fitted on all patients, so it describes the data and is not an evaluation). 4b: for each component, the share of its variance that is differences between tissue sites, compared with the chance baseline of about 8 percent (33 sites, 381 patients); a high share in the first components means the biggest directions encode the hospital. 4c: direct gene-to-slide alignment with 16, 32, 64, 128 and 256 components (KEEP backbone and UNI2-h, random and site-held-out splits, 1 repeat, about 100 small trainings, saved to pca_size_sweep.csv and resumable), with top-5 per size and the change against 64 paired by fold. Tested on synthetic data with a stand-in trainer; the mock numbers mean nothing. How to read it: variance explained describes, held-out retrieval decides; an inverted U with a peak at 32 or 64 confirms notebook 03.

#### What is untested: anchoring when text is the only link between two modalities that were never recorded together?

The case text anchoring was designed for. Suppose dataset 1 has slides and clinical text for its patients (for example a slide cohort), and dataset 2 has gene expression and clinical text for different patients, so no patient has both slide and gene. Direct alignment cannot be trained for gene to slide at all (zero pairs). Text anchoring can: train slide to text on dataset 1 and gene to text on dataset 2, and the two modalities then meet in text space (the ImageBind promise of emergent alignment).

In our tests every patient had all three, so direct training had every pair and, unsurprisingly, won; at a quarter of the data it still had pairs. We never tested the regime with zero or very few direct pairs. It could be simulated in TCGA: split patients into two groups, group A providing only slide and text and group B only gene and text, train the anchored heads that way, and score gene to slide retrieval on held-out patients who have both; compare with direct trained on just 10 to 100 true pairs and with unpaired methods (notebook 11, which found no benefit for slide to RNA at about 330 patients). Given how weak the clinical sentence is as an anchor (text to gene expression 4.6x against 16x among omics; each modality aligns to the text with top-1 only 0.03 to 0.06), I would expect anchoring to be limited, but that is a guess until tested.

#### So, in conclusion, is there no better way to get text for the text-anchored alignment?

Not that we know of yet, and there is a constraint I had not stated: for the never-co-recorded use, the anchor text has to exist in both datasets. The molecular sentence is the best text we found (gene to text 2.8x to 5.3x, 6.6x with the clinical sentence), but it needs mutation and copy-number data, so it cannot anchor a slide-only dataset. What exists in any clinical cohort is the clinical-table sentence, which is weak (text to gene 4.6x, text to slide 3.5x, against 16x among omics).

A useful anchor text must be (1) from an independent source (a clinical record or a human-written report, not derived from the modality being linked, which would make that link trivial), (2) specific to the patient, (3) not revealing the hospital, and (4) available in both datasets. Very few things meet all four: the clinical table (weak) and pathology reports (human description of morphology, but site-leaky and mixed results after extraction).

Two tests are still open and are the real answer: notebook 13 (CONCH's and KEEP's own text encoders, built, waiting for a GPU session) and notebook 14 (what a text anchor can do with no paired patients at all, built, see the next question). Notebook 14 includes the molecular text as an oracle to show how much a stronger text would help.

#### Can we test anchoring when text is the only link (the point 8 experiment)? What was built?

Built as notebook 14 (14_text_bridge_no_pairs.ipynb, with bridge_[utils.py](http://utils.py)). Design: inside TCGA, held-out test patients (5 folds, random or whole sites) have both modalities and only score the result. The training patients are split into two disjoint cohorts: cohort A keeps only slide and text, cohort B keeps only gene and text, so nobody in training has both. Cohorts are split either at random or by site (whole hospitals to A or B, a closer stand-in for two separate datasets).

Methods: the bridge (slide head to text on A, gene head to text on B, compared in text space); a shuffled-text control (must be chance); direct contrastive alignment and the Procrustes orthogonal map from k true pairs (k = 10, 25, 50, 100); a hybrid (bridge plus a direct term on the k pairs); and two references, direct on all training pairs and the old anchored setting where everybody has all three.

Texts: primary is the GatorTron base clinical sentence (what any clinical cohort has); an oracle adds the molecular sentence (BGE), which a slide-only cohort would not have.

Fixed before running: primary settings are the KEEP backbone, base clinical text and 32 PCA components (each cohort has only about 150 patients; 64 is the sensitivity check); the bridge works only if it beats the shuffled-text control by at least 0.05 top-5 and is better in at least 80 percent of folds, in both split types and both cohort modes; if it works, the number to report is how many true pairs it is worth. Everything else is reported but does not decide.

Checks: a synthetic self-test runs first (an informative synthetic text: bridge 0.81 against 0.06 for the shuffled control; a pure-noise text stays at chance), and the whole notebook ran end to end on synthetic data with the real torch code. No real-data result yet; timing (about 700 small trainings, my guess 30 to 60 minutes on CPU) is untimed.

Limits: both cohorts come from one population, scanner mix and clinical table, so the test is optimistic for the bridge; a positive result would still need a genuinely separate pair of datasets.

#### What did notebook 14 find? Can a text anchor link gene and slide with no paired patients? (Oct 20 run)

Verdict. No, not by the pre-specified rule. The bridge counts as working only if it beats its shuffled-text control by at least 0.05 top-5 and is better in at least 80 percent of folds in every split type and cohort mode; it failed in all four. Primary setting: KEEP backbone, base clinical text, 32 components; chance top-5 is about 0.066.

Numbers. Bridge top-5 is 0.109, 0.118, 0.106 and 0.093 against 0.070, 0.061, 0.066 and 0.068 for the shuffled control (random outer splits with by-site cohorts, random with random, held-out sites with by-site, held-out sites with random); the gain is +0.038 (better in 5 of 5 folds), +0.057 (3 of 5), +0.040 (5 of 5) and +0.025 (4 of 5). That is a faint signal above chance, not strong or consistent enough to claim a link.

Against true pairs. The bridge is worth about 10 true pairs on random outer splits and fewer than 10 on held-out sites. Direct alignment with k pairs reaches 0.09 to 0.12 at k = 10, 0.14 to 0.15 at 25, 0.20 to 0.22 at 50 and 0.31 to 0.34 at 100. The orthogonal map (Procrustes) from the same pairs is much better: 0.17 to 0.19 at 10 pairs, 0.23 to 0.28 at 25 and 0.34 to 0.36 at 100 (equal to direct alignment). So about 10 true pairs with an orthogonal map beat a text bridge built from about 300 unpaired patients.

Price of disjoint cohorts. The old anchored setting with every patient co-recorded scores 0.24 (random) and 0.21 (held-out sites); the bridge scores about 0.11, so never seeing both modalities together costs about half the performance. Direct alignment on all pairs scores 0.55 and 0.46.

Hybrid (bridge plus k pairs). Not reliably better than direct with k pairs; it helps clearly in one place (held-out sites with by-site cohorts at k = 25 and 50: +0.03 and +0.05, 5 of 5 folds), which is a hint, not a finding, because it was not pre-specified.

Better text? With the oracle text (clinical plus molecular sentence) the bridge reaches only 0.10 to 0.13 (two of four settings meet the rule at 32 components), so the limit is not only the weak clinical sentence: the bridge chains two weak links (slide to text and gene to text, each trained on about 150 patients) and loses signal at each step. At 64 components everything is weaker.

What it means. If no pairs exist, a text anchor alone is not a substitute; even about 10 true pairs with an orthogonal map give about three times chance. This fits notebook 11 (no benefit from unpaired alignment for slide to RNA) and supports collecting a few co-recorded pairs for CHIMERA rather than relying on an unpaired or text-bridge aligner.

Limits. Both cohorts come from one population and one clinical table, so the test is optimistic for the bridge and a negative result is, if anything, stronger; one repeat and five folds that share patients; fixed untuned settings; one slide encoder.

#### Should the PCA-size sweep (notebook 02 Step 4c) be in other notebooks?

Not a full sweep everywhere. Where it stands: notebook 03 already has the sweep for gene to slide (16 to 128, with nested selection); notebook 04 chose PCA size and site centering by nested validation for each of the 28 pairs; notebook 09 tested the number of aligned components for survival (5, 10, 20); notebook 14 runs 32 and 64 by design.

Where a check is worth adding, because a result that was a null or fixed at one size could be blamed on the size: notebook 12 (pooling; fixed at 64, and mean plus standard deviation doubles the features, so a two-point check at 32 and 64 is cheap since the pooled summaries are cached); notebook 13 (native text encoders, fixed at 64); notebook 11 (unpaired alignment, whose negative slide-to-RNA result could depend on the dimension, because the orthogonal map is d by d); and notebook 07 (shared space, fixed settings listed as a limitation; lower priority, since notebook 08 showed the 64 PCA features hold the same gene-level information as the joint space).

Rule of thumb: do a two-point or three-point check (32, 64, 128) in notebooks whose conclusion is negative or fixed at one size, and keep the full sweep and the variance-explained table in one place (notebook 02 for the description, notebook 03 for the tuning).

Added Oct 20: the two-point check (32 against the pre-specified 64) is now in notebook 12 (Step 3b reruns the alignment test with 32 components; Step 4b compares the two sizes and says whether the verdict on mean plus standard deviation is the same) and in notebook 13 (Step 5b reruns the trained and anchored grids with 32 components and one seed; Step 6b compares native towers against BGE at both sizes and flags sign changes). They are sensitivity checks only: the decision rules stay at 64, and a different verdict at 32 means the result is reported as size-dependent, not adopted.

#### What are Step 4a to 4c of notebook 02 trying to do, what is the conclusion, and how does it affect later notebooks? (results of the Oct 20 rerun)

Purpose. Before alignment, each modality is shrunk by PCA to its top 64 or 128 directions; notebook 02 used 128 with no justification. Step 4 asks three questions about that step. 4a: how many directions does each modality really have (cumulative variance at 16, 32, 64, 128 and 256 components)? 4b: are the biggest directions biology or hospital (for each component, the share of its variance that is differences between tissue sites, against a chance baseline of about 8 percent)? 4c: does the number of components change alignment quality (direct gene to slide with 16, 32, 64, 128 and 256 components, scored on held-out retrieval)? 4a and 4b describe the data; only 4c decides, because variance explained does not say whether a size is good.

What was found.

- 4a: the effective size differs a lot. For 80 percent of the variance CONCH needs about 12 components, the GatorTron text 13, KEEP 23 to 39, UNI and UNI2-h about 60, genes about 100. CONCH's 64 components hold 99.9 percent of its variance, so with whitening (every component gets equal weight) its later components are near noise with full weight (untested). The clinical sentence has few independent directions, consistent with it carrying little patient-specific information.
- 4b: slides' largest directions are heavily hospital (UNI's first five components 54 percent, KEEP backbone 41 percent, against an 8 percent baseline); genes' are close to baseline (15 percent). Past about 65 components every modality is at baseline, so the tail is noise. This supports subtracting each site's mean before the reduction.
- 4c: an inverted U for both encoders and both split types: 16 and 256 are clearly worse (256 only about twice chance), 128 is worse than 64, and 32 and 64 are close (64 nominally best everywhere; for KEEP backbone the 32-versus-64 gap, -0.04, is inside the fold spread of 0.04 to 0.07). KEEP backbone random top-5: 0.35, 0.47, 0.50, 0.34, 0.14 for 16, 32, 64, 128, 256.

Conclusion. Use about 32 to 64 components, never 128 or more, and centre each site's mean first.

Effect on later notebooks. Notebook 02 Steps 2 and 3 (128 components) were past the peak, which handicapped the direct-versus-anchored comparison by about 0.16 top-5 for direct alignment; the fair comparison is notebook 04, which tunes the size by nested validation. Notebooks 03 and 04 already chose 32 or 64 with site centering, so no change. Notebooks 07 to 09 keep 64. Notebooks 12 and 13 carry a 32-component sensitivity check with the decisions staying at 64. Notebook 14 keeps 32 as primary because each cohort has only about 150 patients (at about 305 patients 64 matched or beat 32 by 0.01 to 0.12), with 64 as sensitivity. Notebook 11 (64 components, not whitened) could use a check at 32 and 128. Any new cohort needs the size chosen again by nested validation, since the best size depends on the number of training patients.

Limits. One pair and two encoders; one repeat; no site centering in 4c, which mostly helps at 32 components, so the best size with centering could shift slightly lower; text and other modalities were not swept.

## Notebook 03: what limits direct gene-to-slide alignment

#### What does notebook 03 do, and what did it find?

Why. Notebook 02 showed direct alignment works above chance but modestly (top-1 about 0.09 to 0.14). Two candidate explanations: too little data (about 305 training patients per fold), or choices made before alignment (number of PCA components, training length). It also tests two cheap tricks. It reuses notebook 02's model, loss, splits and metrics and runs on the two best slide encoders, UNI2-h and KEEP backbone.

Four parts. A, learning curve: train on 25, 50, 75 and 100 percent of the training patients, always test on the full test fold (direct, text-anchored and CCA). B, sensitivity grid: PCA size (16, 32, 64, 128) by training length (100 or 300 epochs). C, ablations: tile-subset views (each epoch every patient's slide input is the mean of a random 25 percent of its tiles, a free augmentation from the saved per-tile features) and site centering (subtract each hospital's mean from the raw gene and slide features; unsupervised, uses no pairing). D, honest tuning by nested selection: inside each training set hold part out, choose the best of 16 settings there, retrain on the whole training set with it, and only then score the test fold, compared with the defaults on the same folds. Picking the best row of Parts B or C is optimistic because it is chosen by looking at the test folds; only Part D says whether tuning helps on unseen patients.

Learning curve in plain words. Train on a quarter of the patients, then half, and so on, and watch the test score. Still climbing at 100 percent means more paired patients would help; flat means more of the same data will not, and the limit is the features or the model.

Results (Oct 12 run). A: direct top-5 for UNI2-h on random splits goes 0.174, 0.215, 0.289, 0.371 at 25, 50, 75 and 100 percent (KEEP backbone 0.171, 0.195, 0.280, 0.365): still rising, the last 25 percent of patients adds +0.06 to +0.085; at 25 percent of the data direct is still at or above text-anchored. B: KEEP backbone random top-5 is 0.339, 0.454, 0.487, 0.365 at 16, 32, 64, 128 components (UNI2-h similar), so 128 was too many; 300 epochs beat 100 by +0.01 to +0.05. C: site centering adds +0.05 to +0.08 top-5 at 32 components on random splits and +0.02 to +0.06 on held-out sites, little at 128; tile-subset views gave no consistent gain (the views are almost identical to the full mean, cosine 0.9999). D: nested selection beats the default by +0.181 (KEEP backbone random, 5 of 5 folds), +0.184 (held-out sites, 5 of 5), +0.088 (UNI2-h random, 4 of 5) and +0.042 (UNI2-h held-out sites, 4 of 5); the inner search chose 32 or 64 components in 19 of 20 folds and site centering in 17 of 20.

Conclusion. Alignment is both data-limited and under-tuned; fewer components plus site centering give gains comparable to doubling the training data and survive honest selection. Run-to-run noise is about 0.02, so gains below about 0.03 are not reliable.

Cautions. Five folds and one repeat; about 60 patients in each inner selection; site centering uses the unlabeled features of the test sites; two encoders, gene to slide only; text-anchored and CCA were not retuned here (notebook 04, Part 1 does that).

#### Is there anything else we should have run in notebook 03? (and what Part E adds)

Should have been run.

- The learning curve at the tuned settings: Part A ran at notebook 02's untuned defaults (128 components, no centering), and an oversized model gains more from extra data, so the curve may overstate how data-limited the tuned model is. No other notebook reruns it, so the data-limited statement in the report rests on that untuned curve. Also useful: more points at small sizes and a rough extrapolation.
- Train score next to test score: the usual companion of a learning curve. A large gap means overfitting; low scores with a small gap point to the features or the model. We only had the test curve.
- Confirmation on fresh splits: Parts B and C were looked at on the same folds Part D scores, so the candidate list of Part D was informed by test folds (the nested step protects only the final selection). The fix is the tuned setting against the default on new split seeds, as for survival; held-out-site splits also vary a lot with which sites land together, so one repeat is thin.
- A shuffled-pairing control for the tuned settings (notebook 02 had one; I could not find one in notebook 03's nested step) and the site-shortcut diagnostics (same-site share of the top match and within-site accuracy), which the metric function computes but the notebook never printed.

Worth adding, lower priority. Whitening on or off (4a suggested whitening gives near-noise components full weight); training length beyond 300 epochs, learning rate, dropout and weight decay, and a small non-linear head instead of one linear layer; a stronger test of augmentation (the views were nearly identical to the full mean, so a null was nearly guaranteed; smaller fractions or contiguous tumor regions would be a real test); site corrections other than mean-centering (regression, ComBat); the number of genes kept.

Covered elsewhere. PCA size above 128 (notebook 02 Step 4c); more encoders and tuned anchored and CCA comparisons (notebook 04); whether a single mean slide vector limits alignment (notebook 12).

Part E (built Oct 20, tested on synthetic data only). E1: learning curve at the tuned settings against the default, on fresh split seeds (1 and 2), with retrieval on the training patients next to the test score (compared as lift over chance because the pools differ in size), points at 10, 25, 50, 75 and 100 percent, and a rough power-law extrapolation with a bootstrap; pre-specified: still rising if the 75-to-100 gain is at least 0.02 and positive in at least 60 percent of folds. E2: tuned settings (64 components with site centering; 32 as a secondary) against the default on the fresh seeds; confirmed if the mean top-5 gain is at least 0.03 and better in at least 80 percent of the 10 folds, for random and held-out-site splits separately. E3: shuffled-pairing control within 0.03 of chance, and the site diagnostics for default against tuned. E4 (optional, descriptive): no whitening, 600 and 1000 epochs, dropout 0.4. About 500 small trainings (my guess 40 to 70 minutes on CPU, not timed). Not built: the stronger augmentation test, other site corrections, the gene-count choice and the non-linear head. tuning_[utils.py](http://utils.py) gained a whitening switch, a split-seed option, a train-test curve and summary functions, and its config ids stay backward compatible so cached results remain valid.

#### What did Part E of notebook 03 find? (Oct 20 run)

Tuned settings confirmed. On fresh split seeds, 64 components with site centering beat the default (128, no centering) by +0.188 and +0.190 top-5 for the KEEP backbone (10 of 10 folds, random and held-out sites) and by +0.108 and +0.069 for UNI2-h (9 and 8 of 10 folds): the pre-specified rule (gain at least 0.03 and better in at least 80 percent of folds) is met everywhere. Shuffled controls are at chance.

Learning curve at the tuned settings. Still rising but bending: for the KEEP backbone on random splits each extra 25 percent of patients adds +0.14, +0.09, +0.05 (0.244 at 76 patients, 0.386 at 152, 0.529 at 305); UNI2-h on held-out sites is flat by the rule (+0.013). Below about 100 patients the model barely learns. A rough extrapolation (saturating curve, bootstrap over folds) puts a doubling of the patients at only about +0.02 to +0.06, so "data-limited" now means diminishing returns, not a steep climb. Not a forecast: five points and a chosen functional form.

Train against test. Retrieval among the training patients is perfect at every size (train lift equals its ceiling, n / 5), while test top-5 is 0.23 to 0.53: heavy overfitting, so the limit is generalization. In top-5 terms the gap narrows from about 0.77 to 0.47 as patients are added.

Site shortcut, read properly. The plain same-site share rises with accuracy because a correct match is always same-site. Removing the correct matches, the same-site rate among the wrong top-1 matches is 1.03 times chance for the tuned KEEP backbone on both split types (default 1.16 and 0.90) and 1.04 and 1.41 for the tuned UNI2-h (held-out sites, random): no visible hospital shortcut in the errors after tuning, except mildly for UNI2-h on random splits, the encoder with the strongest site signal. (Computed from the printed means; a cell E3b now prints it from the saved rows, and notebook 04 Part 3B reports it too.)

Extras. No whitening +0.02 for the KEEP backbone, inside the noise; 600 or 1000 epochs no better and slightly worse on held-out sites (300 is enough); dropout 0.4 about +0.014 for KEEP backbone random. No setting changed.

What changes elsewhere. The report's data-limited sentence now reads as above; notebooks 04, 07 and 09 keep their settings; notebook 14's 32-component primary setting is consistent with 32 equalling 64 for the KEEP backbone.

## Notebook 04: tuned alignment, fair comparison and other modality pairs

#### What does notebook 04 do, and what did it find?

Why. Notebook 03 found that gene to slide alignment was under-tuned (128 PCA components was too many; 32 to 64 plus site centering helped). Notebook 04 applies that, in two parts. Part 1, fair comparison: does direct alignment still beat text-anchored and CCA when every method tunes itself the same way, and does the encoder ranking change (gene to slide, six slide embeddings)? Part 2: which modalities can be aligned directly and how strongly (every pair among gene expression, methylation, copy number, RPPA, mutations, miRNA, clinical text and the slide).

The modalities in plain words. Gene expression: activity of about 20,000 genes. Methylation: chemical marks on DNA that switch genes on or off (we keep the 2,000 most variable probes). Copy number: which stretches of DNA are gained or lost. RPPA: protein levels from an antibody array (a couple of hundred proteins). Mutations: a sparse yes/no matrix of mutated genes. miRNA: small regulatory RNAs (best-effort loader). Clinical text: the GatorTron sentence vector. Slide: KEEP backbone.

Tuning the same way (nested selection). Each method gets the same search over 8 settings (PCA size 16, 32, 64, 128 by site centering off or on): inside each training set hold a slice out, score every setting on it by mean reciprocal rank, pick the best, retrain on the whole training set, and only then score the test fold. Part 2 does the same per pair, with CCA and a shuffled control using the selected settings.

Part 1 results. Tuning helped all methods against notebook 02 on the same folds (direct +0.10 to +0.24, CCA +0.12 to +0.26, text-anchored 0.00 to +0.05). Direct and CCA are now about tied (direct slightly ahead on held-out sites, 4 or 5 of 5 folds for five of six encoders), so the notebook 02 conclusion that direct beats CCA does not hold. Text-anchored is clearly worse than both even when tuned (direct leads by 0.15 to 0.27 top-5, 5 of 5 folds in all 12 settings): the weak text anchor is the bottleneck. On random splits the encoders are within about 0.03 (ties); on held-out sites UNI2-h is lowest (0.368 against 0.42 to 0.46). The search chose 32 to 64 components in 51 of 60 folds and site centering in 58 of 60; shuffled controls were at chance.

Part 2 results (lift over chance, random / held-out sites). Near-perfect: gene-methylation 16.3 / 16.3, gene-miRNA 15.3 / 15.2, methylation-miRNA 14.6 / 14.5. Strong: gene-RPPA 11.2 / 10.3, methylation-RPPA 10.1 / 9.6. Slide with expression-type omics about 6 to 8. Moderate: copy number with gene or methylation about 6. Weak: clinical text with gene expression 4.9, with the slide 3.8. Near chance: mutations with almost anything (1.1 to 1.9). Omics-omics pairs barely change on held-out sites; slide pairs drop a little. Gene expression is the natural hub because its pairs are strongest and it covers nearly every patient.

Cautions. Five folds and one repeat (noise about 0.02 to 0.03 top-5); site centering uses unlabeled features of the test sites; in Part 2, CCA reused the settings selected for direct alignment, so do not over-read direct against CCA there; a shuffled control was sometimes above chance (RPPA-slide on held-out sites 0.118 against 0.077).

#### Why is CT not included in notebook 04, and how do I get the CT embeddings onto Phoenix?

Why not included: the notebook's own note says only 107 patients have CT and the CT embeddings (RadCLIP) were made on PACE-ICE. My additional reasoning (not tested): with 107 patients each test pool is about 21, so chance top-5 is about 0.24 and the lift ceiling about 4 (against about 16 for the omics pairs), and the metric is very noisy; alignment was already data-limited at about 300 patients. CT was used in notebook 10 (survival fusion).

Transfer: nothing to transfer. The ICE to Phoenix move finished and was verified on Oct 14: the RadCLIP, Merlin and RadImageNet CT embeddings are on Phoenix in /storage/scratch1/6/<user>/ice_import/radiology_embeddings (files radiology_\embeddings.npy and radiology\_patient_order.csv), and notebook 10 on Phoenix already loads them from there. Check with: ls -lh /storage/scratch1/6/<user>/ice_import/radiology_embeddings. Thirteen further CT patient folders that are not in the embeddings are in ice_import/blca_radiology_extra13 (encoding them would add a few patients). If something is ever missing, the route that worked is running rsync from an ICE login node inside tmux towards Phoenix (login, Duo once). CT is now Part 3G of notebook 04, with calibration pairs computed on the same 107 patients.

#### What does "gene-methylation 16.3 / 16.3" mean?

It is the top-5 lift over chance, on random splits and then on held-out-site splits. Top-5: for each test patient rank all test patients' methylation vectors by similarity to that patient's gene vector; top-5 is the share of patients whose own methylation is among the first five. Chance: with a test pool of about 82 patients, chance top-5 is 5 / 82 = 0.061. Lift: observed top-5 divided by chance; gene-methylation top-5 is about 0.999, so 0.999 / 0.061 = 16.3.

16.3 is also the ceiling: if every partner is always in the top five the lift is 1 / 0.061 = 16.3, so the pair is essentially perfect (top-1 is 0.97 on random splits), and the equal values mean holding out whole hospitals cost nothing. The ceiling depends on the pool size (gene-RPPA has pools of about 68, so its ceiling is about 13.6).

#### Is there anything else we should have run in notebook 04, given what we learned later? (and Part 3)

Most important. (1) Tune CCA independently in Part 2: in Part 1 tuned CCA tied direct, in Part 2 CCA reused direct's settings, so "direct slightly ahead of CCA on many pairs" (repeated in the report) is probably inflated; in the full 28-pair table direct is ahead by at least 0.03 on 11 pairs and CCA on two. (2) More repeats and fresh splits: everything is one repeat with noise about plus or minus 0.02 top-5 (about 0.3 lift), so tier boundaries are within noise and one shuffled control was above chance. (3) Site diagnostics for the pairs: the same-site share of the top match and the within-site accuracy are computed but were never printed. (4) A check on the near-perfect omics pairs: we said gene, methylation and miRNA agree because they measure one tumor sample (shared purity, immune content), but never tested it. (5) The hub claim: no head-to-head test of another hub (this belongs to notebook 07).

Lower priority. A second slide encoder for the slide pairs (Part 1 showed the ranking is unresolved and UNI2-h behaves differently on held-out sites); per-pair learning curves at tuned settings (which pairs are saturated and which would gain from more patients); whitening (covered for gene to slide in notebook 03 Part E). The PCA grid of 16 to 128 was fine (notebook 02 Step 4c: peak at 32 to 64).

Built as Part 3 (Oct 20, tested on synthetic data only). 3A all 28 pairs on fresh split seeds, an inner search for direct alignment and separately for CCA, shuffled control, and a comparison of lifts with Part 2 (rank correlation); verdict per pair: direct or CCA only if the mean top-5 difference is at least 0.03 and the winner is better in at least 80 percent of folds, else tie. 3B site diagnostics for every pair. 3C retrieval restricted to candidates of the same histologic subtype, stage group (I-II against III-IV) and tertile of a marker-gene immune/stromal score (mean z-score of PTPRC, CD3E, CD8A, CD4, CD68 and COL1A1, COL1A2, DCN, ACTA2, PDGFRB; my own crude choice); retained = within-stratum ratio over overall top-1 lift, robust if at least 0.7 in all three strata. 3D descriptive hub table. 3E slide pairs with UNI2-h. 3F per-pair learning curves for pairs with lift at least 3 (saturated if top-5 at 100 percent is at least 0.95; still rising if the last 25 percent adds at least 0.02 in at least 60 percent of folds). 3G CT (RadCLIP) paired with every other modality plus three calibration pairs on the same patients, fixed config of 16 components with site centering (32 as sensitivity), 3 repeats, because a validation set of about 17 patients makes an inner search mostly noise; read CT results against the calibration pairs, not against the 16x of Part 2. The hub head-to-head is Step 5 of notebook 07.

#### Where is the full table of metrics, and why does Table A show only 9 pairs?

All 28 pairs were run (8 modalities give 28 pairs). Table A in the report is a deliberately simplified version with 9 rows, the ones that lead to the conclusions (as the caption says). The full 28-row table is saved as pair_table_actual_numbers.csv in sage_outputs/alignment_pairings on Phoenix and is now also in the report, in a toggle under Table A: "Table A (full): all 28 pairs", with random-split numbers, lifts and the CCA and shuffled columns. The progress log has the pairs grouped by tier in the section "Notebook 04, Part 2 results (Oct 13)".

#### Is notebook 04 where the lead asked for more metrics than the C-index? (and what Step 12 of notebook 09 does)

No. Notebook 04 scores retrieval only. The request is in the meeting transcript and concerns survival evaluation: keep the small neural network with Cox loss, and report Kaplan-Meier curves (low against high risk), the log-rank p-value, and the hazard ratio with its confidence interval (which should not cross 1), as well as the C-index, because the C-index alone will not be enough to judge whether one alignment is better than another. It is an open action item on the This week's tasks page. Before Oct 20 none of notebooks 09 and 10 reported these.

Built as Step 12 of notebook 09 (tested on synthetic data only): out-of-fold risk scores for five pre-specified models (Cox on 4 clinical variables; Cox on 4 clinical plus 10 aligned PCs; network on 4 clinical variables; network on 4 clinical plus the mean aligned vector; network on the aligned vector alone) on the Step 9 split seeds. Patients are split into high and low risk at the median of their own test fold (scores of different folds' models are not on one scale) and pooled; the log-rank test and a Cox model on the high/low indicator give the p-value and the hazard ratio with interval; a second hazard ratio per 1 SD of the standardized score uses the whole score. Pre-specified criterion: an embedding model adds over its reference only if the mean C-index gain is at least 0.02 and its log hazard ratio is larger in at least 80 percent of the paired runs; single-run p-values are reported but do not decide. Limits: the three split seeds reuse the same patients; hospital is not accounted for (a Cox model with errors clustered by site is the next check).

#### Which later notebooks and report sections need updating because of what we found or decided (as of Oct 20)?

- PCA size and site centering (notebooks 02 to 04): the settings used downstream (64 components, site centering on, in joint_space_utils.CFG for notebooks 07 and 09) agree with the sweep; nothing to change.
- Pooling (notebook 12, plain mean kept): notebooks 07 and 09 already use the mean slide vector; nothing to change.
- CCA tuning (notebook 04 Part 3, pending): if tuned CCA ties direct on most pairs, the report's Table A sentence (direct about equal to CCA or modestly above) stays; if direct stays ahead the claim can be kept; the full-table caveat is already in the report.
- Hub choice (notebook 07 Step 5, pending): if another hub ties or wins, change the report's wording on the hub; if another hub clearly wins, rebuild notebook 07's joint space and the folds of notebook 09 (aligned embeddings, projection into BGE).
- CT (notebook 04 Part 3G, pending): if CT pairs reach the calibration level, add CT as a spoke in notebook 07 and as an aligned branch in notebook 09; notebook 10 already has CT raw.
- Survival metrics (notebook 09 Step 12): the report's survival table and notebook 10's grid report only C-index; add the KM, log-rank and hazard-ratio columns once Step 12 is validated.
- Native text towers (notebook 13, pending): if CONCH or KEEP text beats BGE and GatorTron by more than the fold spread, the text target of notebooks 07 to 09 and the projection into BGE would be revisited.
- CHIMERA validation (decision pending): CHIMERA ships UNI slide features only, so the TCGA alignment must be rebuilt with UNI (notebooks 07 and 09 use the KEEP backbone).
- Notebook 03 Part E (run Oct 20): the tuned settings (64 components, site centering) are confirmed on fresh splits, so notebooks 04, 07 and 09 keep them; the report's data-limited sentence was reworded (diminishing returns, perfect fit of the training pairs); the same-site diagnostic was corrected to count only wrong matches (notebook 04 Part 3B and notebook 03 cell E3b).

Status update, Oct 21 (the pending items above have since been run):

- CCA tuning (notebook 04 Part 3A, done): with CCA tuned independently, direct and CCA tie on 22 of 28 pairs on both split types; the report's Table A wording was updated (direct about equal to CCA, ahead on a few).
- Hub choice (notebook 07 Step 5, done): the rule was not met, so gene expression is a good hub, not a shown best hub; notebooks 07 and 09 keep the gene hub; the report wording was changed.
- CT (notebook 04 Part 3G, done): CT does not align with omics or the slide beyond chance; only the clinical text link is above its control (possibly age and sex). CT does not join the shared space on this evidence; the follow-up (notebook 04b, run Oct 21) found that RadCLIP and Merlin link only to the clinical text, and that for both the link is carried by age, sex and race (RadImageNet does not link); a probe test (notebook 04c, run Oct 21) found that CT embeddings predict sex, age and BMI but none of five tumor-related labels, so CT does not join the shared space and would carry body and demographic information only.
- Survival metrics (notebook 09 Step 12, done): the aligned vector alone has hazard ratio 1.70 but adds nothing over four clinical variables; the report's survival row is updated; notebook 10's grid still reports only the C-index (item 36).
- Native text towers (notebook 13, done): CONCH and KEEP text encoders do not beat BGE or GatorTron, so the text target of notebooks 07 to 09 stays.
- Notebook 05 (reviewed Oct 21): the richer-text conclusion stands, the claim that GatorTron aligns better than BGE was withdrawn (inside the noise of text pairs); nothing downstream changes.

#### What did Part 3 of notebook 04 ask, find, and what does it change? (Oct 21)

Why. Parts 1 and 2 aligned every pair once. A review left seven questions open; Part 3 answers each.

- 3A, all 28 pairs on a fresh split seed with CCA tuned independently. The lifts reproduce (rank correlation 0.98, no pair moved by more than 1 lift) and all 56 shuffled controls sit within 0.03 of chance. Direct alignment and CCA tie on 22 of 28 pairs on both split types; direct is better on 3 pairs (random) and 6 (held-out sites), and CCA is better only on three near-chance mutation pairs. Gene to slide is a tie.
- 3B, is it a hospital shortcut? The plain same-site share rises with accuracy because a correct match is always same-site, so only the wrong matches are counted. Retrieval within one hospital stays far above chance for every informative pair. Some pairs lean towards the query's own hospital in their errors on random splits (clinical text to slide 2.1 times chance, gene to miRNA 1.8, gene to slide 1.3); on held-out sites the lean is 0.9 to 1.4 and gene to slide has none (0.97).
- 3C, do the pairs survive among look-alike patients? Retrieval is restricted to patients of the same histologic subtype, stage group or immune/stromal tertile, so a model that only knows the patient group scores 1 times chance. The 16 pairs with top-1 lift of at least 5 stay at 3.3 to 40 times that chance in every stratum, so they find individual patients. The rule written first (a ratio called retained, at least 0.7) was mis-specified: it is 1 for a model at chance and only about the stratum's share of the pool for perfect retrieval, so it called the weak pairs robust and the strong ones not. It was replaced after seeing the output (a post hoc rule; the direction is not in doubt).
- 3D, hubs. Mean lift over each modality's pairs: gene 9.05, methylation 8.52, miRNA 7.62, RPPA 6.53, slide 4.84, copy number 3.76, clinical text 3.10, mutations 1.92.
- 3E, slide encoder. UNI2-h is lower than the KEEP backbone for gene, methylation and RPPA pairs (0 or 1 of 5 folds better); its edge for the clinical text on random splits disappears on held-out sites.
- 3F, learning curves. 13 of 18 pairs are still rising; gene to methylation is saturated; gene to slide goes 0.28, 0.39, 0.47, 0.55 top-5 at 25, 50, 75 and 100 percent of the training patients.
- 3G, CT. See the next toggle.

What it changes. The claim that direct alignment is a real signal, not an artifact of the training, now rests on a repeat run with a fair CCA, a site check and a look-alike check. KEEP backbone and the gene hub stand. More patients would still help most slide pairs (this supports the team's request for more cases). CT does not join the shared space on this evidence. Notebooks 07, 09 and 10 do not change.

#### How do we know from 3G whether CT aligns with anything?

CT has 107 patients, so each test fold has about 21 patients: guessing puts the true partner in the top 5 about 24 percent of the time (the best possible lift is about 4.2). The shuffled-pairing control, trained with the pairs broken, scatters around chance (0.21 to 0.32 across pairs); that is the noise level, so a link has to clear its control, not only chance. Calibration pairs on the same patients show what a link looks like at this size: gene to methylation lift 4.21 (the ceiling), gene to slide 2.34, gene to text 1.85. Direct top-5 against the control, random splits: CT to text 0.420 against 0.238 (+0.18, also +0.12 on held-out sites and +0.15 at 32 components); CT to copy number +0.05, to slide 0.00, to RPPA -0.01, to methylation -0.03, to gene -0.03, to miRNA -0.04, to mutations -0.03 (several below chance, which is what no signal looks like). CCA agrees. So there is no link as strong as gene to slide, or even gene to text, between RadCLIP CT and the omics or slides; that is not the same as no relationship (a weak link of lift 1.2 cannot be told from noise with 21 candidates), and a CT image and a biopsy slide show different tissue. The one real signal, CT to text, may come from age and sex, which both the sentence and a CT scan carry.

#### What is the CT follow-up (Part 4 of notebook 04, also notebook 04b)?

The team wants CT in the knowledge graph, so two checks were built (tested on synthetic data, not yet run). 4A: the other two CT encoders on Phoenix, Merlin (3D CT model) and RadImageNet, against every modality, with the same fixed-setting test as 3G; a pair links if its top-5 beats its shuffled control by 0.10 on random and held-out-site splits (fixed before the run). 4B: three versions of the base clinical sentence (full, without age, sex and race, and demographics only), embedded with BGE and aligned with CT, with gene expression as the calibration (it carries sex too, through X and Y genes); the verdict says whether the CT-text link is carried by demographics or by the clinical and tumor fields. Reading for the graph: if an omics or slide pair links, CT can join the shared space as a spoke with that encoder; if only the text pair links, CT enters the graph through a text anchor (a projection of CT vectors into BGE space fitted on the 107 patients); if nothing links, a CT node would sit in the graph without any measured similarity to the other modalities.

Result (run Oct 21). Only the link to the clinical text links: RadCLIP lift 1.8, Merlin 2.5 (stronger than gene expression with the same sentence, 1.85), RadImageNet 1.5 (just under the margin). No CT pair with gene expression, methylation, miRNA, RPPA, copy number, mutations or the slide links for any of the three encoders (all within 0.11 of their controls). For RadCLIP the CT-text link is carried by age, sex and race (without them there is no link, lift 1.3 and 0.9; with them alone there is, 1.6 and 1.5), while gene expression's link to the sentence comes from the clinical and tumor fields. The same check with Merlin (run Oct 21) gives the same result: full sentence lift 2.4 and 2.1, without age, sex and race 1.4 and 1.3 (no link), age, sex and race alone 2.4 and 2.3 (links), so the demographic link is stronger in Merlin than in RadCLIP. Provisional reading for the graph: CT does not join the shared space; as a node reached through the text anchor it would carry demographics and no measured link to the molecular or slide data.

#### How do we get the conclusion that the RadCLIP CT-text link is carried by age, sex and race, not by the tumor?

From an ablation (Part 4B of notebook 04, notebook 04b). The base clinical sentence has a first sentence with demographics ("Patient is a 65-year-old Male, race WHITE.") and then the clinical and tumor fields (diagnosis, stage, grade, tumor burden, smoking). Three versions were embedded with BGE and aligned with the RadCLIP CT vectors: the full sentence, the sentence without the demographic sentence, and the demographic sentence alone. If the link came from the tumor and clinical fields, removing demographics should leave it; if it came from demographics, the demographics alone should carry it. Result (top-5 lift random / held-out sites; over the shuffled control): full sentence 1.68 / 1.61 (+0.158 / +0.165, links); without demographics 1.27 / 0.94 (+0.039 / +0.029, no link); demographics alone 1.63 / 1.50 (+0.143 / +0.116, links, nearly as strong as the full sentence). Gene expression behaves the other way (without demographics +0.093 / +0.120, almost links; demographics alone nothing), which shows the test can tell the two cases apart. Limits: "carried by" is an inference from the ablation; with 107 patients only strong links are visible, so the version without demographics may hold a weaker link that cannot be seen; the check was run for RadCLIP and for Merlin (the strongest CT-text link, lift 2.5), which gives the same result (without demographics 1.4 and 1.3, no link; demographics alone 2.4 and 2.3, links), but not for RadImageNet; a weak residual without demographics (+0.06 and +0.08 over the control for Merlin, below the margin) cannot be excluded; age, sex and race cannot be separated from each other in this test; the sentences were embedded with BGE.

#### How do we decide whether a pair has a link or not?

A pair links if its direct top-5 retrieval beats its own shuffled-pairing control by at least 0.10 on random splits and on held-out-site splits. The control (the same model trained with the pairs broken) scatters around chance by about 0.04 to 0.08 in these small pools of about 21 patients, so the test is against the control, not against chance, and the held-out-site requirement stops a hospital shortcut from counting as a link. The margin was fixed before the run, from what notebook 04 Part 3G showed: the only CT pair above 0.10 on both split types was CT-text (+0.18 and +0.12), and no other CT pair came within 0.05 of it. The calibration pairs on the same patients show what a real link looks like at this size: gene to methylation 4.2 times chance, gene to slide 2.3, gene to text 1.85. Limits: 0.10 is a judgment call (RadImageNet's CT-text, +0.097 on random splits, misses it by 0.003 while its held-out-site value is +0.116), so a single number should not carry the conclusion; the stronger evidence is agreement across independent checks (a second encoder, 32 components, CCA, the demographics ablation); and the rule gives no formal p-value, which the probe notebook (04c) adds with a permutation test.

#### Does CT have to be dropped, or can it be improved?

A correction first: CT-text does link (RadCLIP lift 1.8, Merlin 2.5, RadImageNet 1.5 just under the margin), but for RadCLIP it comes from age, sex and race; CT with gene expression, methylation, miRNA, RPPA, copy number, mutations and the slide does not link for any of the three encoders. That is a statement about what is detectable with 107 patients (about 21 per test pool), three encoders and a linear alignment, not proof that no link exists. The graph could hold CT nodes, but their similarity to the molecular and slide nodes would not mean anything yet.

Why CT might be hard (hypotheses, not tested): a whole-scan embedding is dominated by anatomy and body build and the tumor is a small part of it; the sample is small; TCIA scans differ in contrast phase, timing and scanner, and it is not known whether each scan shows the primary tumor at diagnosis.

Options, cheapest first: (1) a probe test, predicting stage, extravesical extension, node status, subtype, grade and the immune/stromal score from the CT embedding with cross-validation, beyond age, sex and BMI (built as notebook 04c); (2) the demographics check with Merlin (done Oct 21, same result); (3) tumor-focused CT, segmenting the bladder or tumor and embedding the crop (needs the raw images, which may not be on Phoenix, plus a segmentation tool; hours to days); (4) other alignment methods (little expected gain, since direct alignment and CCA were both at chance); (5) a larger or different dataset, radiology with matched omics in other cancers such as the TCIA radiogenomic collections for lung or kidney (availability and licenses to check; days; worth it only if the probe shows signal); (6) a different route into the graph, explicit CT findings (tumor size, hydronephrosis, lymph nodes) as structured attributes instead of embeddings, which ties to the open question of symbolic edges.

Recommendation: do not drop CT yet and do not invest heavily; run options 1 and 2 first. If the probe shows tumor-related signal for some encoder, options 3 and 5 become worth pursuing; if it shows nothing, keep CT out of the shared space, describe it in the report as demographic-level on this cohort, and add it to the graph only as a flagged node or through structured findings, because a node whose similarity to the others is not meaningful can mislead retrieval.

#### What does the probe test (notebook 04c) do and how do we read it?

It asks directly whether a simple cross-validated classifier can predict labels from the CT embedding. Positive controls a scan shows (sex, BMI above the median, age above the median) and tumor-related labels (stage III-IV, pT3-4 against pT2 as extravesical extension, positive lymph nodes, papillary subtype, low grade if at least 10 CT patients are in each class, high against low immune/stromal score) are predicted from 16 principal components of each CT encoder with L2 logistic regression, AUC from pooled out-of-fold scores, ten repeats on random folds and ten on held-out-site folds, with a 1,000-shuffle permutation p-value. A baseline of age, sex and BMI is compared with the baseline plus CT on the same folds. Rules fixed before the run: CT carries information if the AUC is at least 0.65 with permutation p at most 0.01 (R1); beyond demographics if the gain over the baseline is at least 0.05 in at least 8 of 10 repeats (R2); not a site effect if the held-out-site AUC is at least 0.60 (R3); all three give "carries tumor information beyond demographics"; R1 alone gives "explained by demographics or sites"; otherwise "nothing detected". If sex AUC is below 0.75 for an encoder, the probe is too weak for it and its nulls are not evidence of absence. Read the controls first: they show what body information the embedding carries, which is what the CT-text link was built from. A pass is a lead (a tumor-focused crop or a larger CT dataset), not a finished result: up to 18 tests and 107 patients; whole-scan embeddings may bury a small tumor, so a null does not rule out information in a tumor crop. Result (run Oct 21, 36 minutes): the probe works (sex AUC 0.90 RadCLIP, 1.00 Merlin, 0.77 RadImageNet; BMI 0.60, 0.74, 0.73; age 0.72, 0.73, 0.53) and nothing was detected for any of the 15 tumor-related tests (CT-only AUC 0.32 to 0.60; highest Merlin with positive nodes, 0.603, permutation p 0.07). The gains over the age, sex and BMI baseline in the table are an artifact: that baseline itself scores below chance on these labels (0.31 to 0.47, the usual downward bias of cross-validated AUC without signal in a small sample), so rule R2 is uninformative and the verdict rests on R1. Whole-scan CT embeddings carry body information and no tumor information that a simple probe finds with 107 patients; a tumor-focused crop was not tried.

## Notebook 05: richer clinical text anchors

#### What does notebook 05 do, what did it find, and what does it change?

Question. Every text pair was weak (clinical text to gene expression 4.9 times chance, to the slide 3.8). The text was one short sentence per patient from about 12 table fields. Would a richer sentence link better?

What it did. (1) Built three sentence tiers from the clinical table: base (the original 12 fields), rich (adds fields known at diagnosis that say little about the hospital, such as BMI, history, ICD codes, lymph node status) and extended (adds fields that mostly reveal the hospital, era or practice, such as occupation, diagnosis year, lymph node counts). Survival, follow-up, tissue site and adjuvant treatment are never used, so the text cannot leak the outcome. (2) Audited site predictability: gene and slide features carry a hospital signature, so a text that reveals the hospital can fake a good alignment. (3) Embedded each tier with GatorTron (a clinical language model) and BGE (the knowledge graph's model) and aligned each with gene expression and with the slide under the tuned recipe, on random and held-out-site splits.

Result (top-5 lift, random / held-out sites; tested against gene expression and the slide only, a scoping choice: they are the project's main modalities and the strongest text partners). Base with GatorTron: gene 4.76 / 4.66, slide 3.60 / 3.26, site predictability 0.21. Rich: gene 3.80 / 3.98, slide 4.24 / 2.36, 0.39. Extended: gene 3.78 / 3.36, slide 5.72 / 2.78, 0.56. For gene expression the base is best in every column. For slides the richer tiers gain on random splits and lose the gain on held-out sites, and the gain follows site predictability, so it is a hospital shortcut, not biology.

Reading. The content of the sentence matters, not the number of fields. The explanation (the added fields carry little of what expression and morphology reflect, and some carry the hospital) was not tested directly; the molecular sentence of notebook 08, which lists mutated, amplified and deleted known bladder-cancer genes, later roughly doubled the text link.

What it changes. The base sentence stays as the clinical text; the next steps were the pathology reports (notebook 06) and the molecular sentence (notebook 08). Nothing downstream is rebuilt.

#### Is it correct that richer text does not help because the table's information is limited, and that GatorTron aligns better than BGE?

The first two parts are right. Richer serialized clinical text did not improve alignment, and the number of fields is not what matters; the content is. The nuance: that the table's information is limited is an interpretation (the added fields are not what expression and morphology reflect, and some reveal the hospital), not something the notebook tested. The third part is not established and was withdrawn. The first run showed GatorTron ahead of BGE by 0.3 to 0.5 lift on the base sentence, but text pairs are noisy (a fresh-split rerun of notebook 04 moved text pairs by up to 0.8 lift), and notebook 13 compared them again on fresh folds and found no consistent difference (anchored gene to slide: GatorTron 0.322 against BGE 0.317 on random splits and 0.264 against 0.291 on held-out sites, where BGE is ahead). GatorTron and BGE embeddings align about equally well.

#### What was changed in notebook 05 after review, and what would it add?

Wording: the noise threshold for text pairs is about 0.6 to 0.8 lift, not 0.3; the GatorTron-against-BGE gap is not a result; the conclusion is stated as content, not number of fields. New Step 4 (run Oct 21, 27 plus 16 minutes on CPU): the three tiers with both embedding models against gene and slide on fresh split seeds 1 and 2, at 64 components with site centering and again at 32, compared paired by fold. Rules fixed in advance: a richer tier helps only if its mean top-5 gain over the base is at least 0.03 and it wins at least 80 percent of the 10 folds; GatorTron beats BGE under the same rule; shuffled controls within 0.03 of chance. It is optional: notebooks 06, 08, 13 and 14 already point the same way, so the decision (keep the base sentence) would not change. Result: the first run's conclusion stands on fresh splits. On held-out sites no richer tier helps in any of 8 comparisons (6 ties, 2 where the base sentence is better); the gains are for slides on random splits only and track site predictability. GatorTron against BGE is mostly ties (21 of 24 comparisons) with a small GatorTron edge for gene expression (+0.02 to +0.05 top-5 in most comparisons; the 0.03 rule met in 3 of 24) and none for the slide.

#### Why did the richer text experiment test only gene expression and the slide, and should all modality pairs be run?

It was a scoping choice, not a finding, and the notebook does not record the reason. The likely reasons: gene expression and the slide are the project's main modalities (the aim was to link slide and gene expression through text, and gene expression is the hub); they were the strongest text partners in notebook 04 (gene 4.9 and slide 3.8 times chance, against 1.6 to 3.1 for the others), so a gain from richer text should show there first; and every extra partner multiplies the run time. The conclusion that richer clinical text does not help therefore covers gene expression and the slide only. Running all pairs is not necessary at this stage: the decision (keep the base sentence) would not change, because the gain in text link came from the molecular sentence, not from richer table fields; the other modalities are weak text partners and text pairs move by up to 0.8 lift between runs, so a tier effect of the size seen for gene expression (0.5 to 1.0) would be at the noise and an expensive null; and the time is better spent on how CT and the molecular text enter the knowledge graph. If it were ever needed, a cheap targeted version would be RPPA and methylation with the base and rich tiers only.

## Notebook 06: report-derived text anchor

#### What does notebook 06 do, what did it find, and what does it change?

Question. The clinical sentence carries little information, but pathology reports describe morphology. Raw reports cannot be used directly: a simple word model guesses the hospital from the raw text with balanced accuracy 0.95 (chance 0.05), and the median report is about 1,000 words, over the 512-token limit of the embedding models. So Claude Haiku filled in a fixed form for each of the 378 reports (growth pattern, grade, depth of invasion, invasion, margins, nodes and so on), every answer from a closed list with a verbatim quote as evidence, and the notebook turns the answers into a fixed-format sentence.

What it did. (1) Checked the extraction against the clinical table: grade 0.997, nodes 0.987, lymphovascular invasion 0.925, depth 0.906, growth pattern 0.861 (on only 101 patients; 220 reports never state it). (2) Measured the hospital signature of each sentence and which fields drive it. (3) Embedded five text variants with BGE (clinical base, clinical rich, report fields only, base plus reports, rich plus reports) and aligned each with gene expression and the slide under the tuned recipe, on identical patients and folds.

Result (top-5 lift, random / held-out sites; site predictability). Base: gene 4.12 / 4.12, slide 3.76 / 2.78, 0.17. Rich: 4.02 / 4.04, 3.18 / 2.32, 0.31. Reports only: 3.72 / 3.48, 5.92 / 3.28, 0.31. Base plus reports: 4.72 / 4.52, 6.24 / 2.62, 0.33. The report form lowers the hospital signature from 0.95 to 0.31 but not to the base sentence's 0.17, so it is not site-free by construction. For slides the gains on random splits are solid (5 of 5 folds, +2.2 to +2.5) and track site predictability; on held-out sites nothing is solid. For gene expression, base plus reports (+0.6 and +0.4 over base) is within the noise and about equal to base in the paired check.

Decision and effects. Keep the base clinical sentence as the text anchor. The report variants carry more site signal, give no solid gain on held-out sites for either partner, and add cost and complexity. The extraction is not used downstream (notebooks 07 to 09 use the clinical and molecular sentences). What helped later was the molecular sentence of notebook 08.

#### What do the pathology reports look like?

They come from the public TCGA-Reports collection (OCR output of the scanned reports, with names and dates removed; 378 of the 411 patients have one). Length varies a lot: the median is about 1,000 words (219 to 17,782 characters), about 67 percent exceed 512 tokens, and 4 are under 300 characters. A short one (TCGA-4Z-AA83, 112 words) reads: "PRIMARY SITE: Bladder. Product of cystectomy: Papillary urothelial carcinoma of high grade infiltrating the corion and focally the. detrusor muscle with free surgical margins. Absence of angiolymphatic, sanguineous and perineural invasions. Margin of right and left ureters free of neoplasia. Urethral margin free of neoplasia. Prostate free of cancer. Right and left seminal vesicles free of neoplasia. Right and left vas deferens free of neoplasia. Lymph nodes free of tumor: (0/2). Left pelvic lymph nodes: Absence of neoplasia: (0/13). Right pelvic lymph nodes: Absence of neoplasia: (0/4). External left iliac lymph nodes: Absence of neoplasia: (0/3). Right iliac lymph nodes: Absence of neoplasia: (0/6). Right common lymph nodes: Absence of neoplasia: (0/3)." The extractor turned it into: papillary growth pattern, high grade, invasion into the muscularis propria, lymphovascular and perineural invasion absent, negative margins, no positive nodes, prostate not involved, specimen cystectomy (each with its verbatim quote); the variant features, carcinoma in situ, necrosis, inflammation, multifocality and tumor size were marked not stated. The hospital signature is in ordinary wording and style, not in headers: trimming headers and footers and removing digits left the site predictability at 0.951, and even the 44 words used in every site still give 0.58.

#### Is it correct that base plus reports does well for gene expression but only through the site, so we keep the base text?

Mostly, with two corrections. First, five variants were compared, not four (clinical base, clinical rich, reports only, base plus reports, rich plus reports). Second, base plus reports does not clearly do well for gene expression: its edge over base (+0.6 and +0.4 top-5 lift) is within the noise of text pairs (up to 0.8 lift between runs) and the paired fold-by-fold check calls it about equal to base. The solid gains were for slides on random splits, and those track the hospital signature. The reasons for keeping the base sentence: no variant beats it solidly on held-out sites for gene expression or for the slide; the report variants carry more site signal (0.31 to 0.40 against 0.17); and they add cost and complexity (an API extraction run, 14 fields of which only 5 can be checked against the clinical table). What actually improved the text link later was the molecular sentence (notebook 08).

## Notebook 07: one shared space that is also a BGE space

#### What does notebook 07 build, and what did it find?

Why. The knowledge graph (SAGE) embeds text with BGE. For it to retrieve patients' multimodal embeddings by similarity, every modality has to sit in one space where (a) a patient's modalities are close together and (b) the space is comparable to BGE text. Notebooks 02 to 06 showed that modalities align well with each other and badly with a text anchor, so notebook 07 tests aligning the modalities first and adding a light projection into BGE second. Fixed settings (64 principal components per modality, site centering, 64-dimensional space, 300 epochs; confirmed later in notebook 03), 5 folds, random and held-out-site splits.

Result (top-5 lift over chance, random splits; held-out sites within about 0.3). Hub pairs (gene with another modality): per-pair models 12.4, shared space 12.4, two-stage with all modalities 11.3, two-stage hub only 9.3, text-anchored 8.8. Pairs never trained together: 8.2, 7.9, 6.7, 4.4, 4.9. Gene to text: 3.6, n/a, 2.8, 2.8, 2.7. Other modality to text: 2.8, n/a, 1.8, 1.6, 2.0. One shared space costs nothing; the BGE projection costs about 10 to 15 percent of the modality alignment but beats text-anchored heads by +2.5 and +1.9 lift (5 of 5 folds); training the projection on gene-text pairs only is worse; text links stay weak for every method (the limit is how little patient-specific information the clinical sentence carries); hubness is mild; zero-shot grounding from words is weak (AUC 0.54 to 0.67). Decision: the two-stage space (all modalities) is the candidate knowledge-graph space. Step 5 (hub head-to-head): gene expression was not shown to be the best hub; methylation and miRNA tie within the fold spread.

#### What are the five methods in plain words?

Picture a translation office. A patient's record comes in five languages (gene expression, slide, methylation, miRNA, RPPA), plus the clinical sentence in English (BGE). The goal is that a record in any language finds the same patient's records in the others.

1. Per-pair models. A separate pair of translators for each pair of languages, each in its own private room. Best quality per pair, but no single space, so it is only the benchmark.
2. Shared space (star). Everyone learns to speak gene expression's language, in one common 64-dimensional room. Slide and methylation never meet directly but both land near gene expression, so they meet there.
3. Text-anchored. Everyone learns English directly: each modality is trained to match the BGE sentence of the same patient. Modalities never see each other and meet only through the sentence. The sentence is short, so everyone's English is rough.
4. Two-stage, all modalities. Build the shared room (method 2), then add one translator W from that room into BGE, trained on examples from every modality.
5. Two-stage, hub only. The same, but W is trained on gene expression's examples only; the other modalities are only run through W afterwards.

#### If gene expression is the hub, do we only move the other modalities toward gene's vector?

No, and the hub is not a fixed anchor. In stage 1 (train_star in joint_space_[utils.py](http://utils.py)) there is one small head per modality (dropout, a linear layer, L2 normalization). Every spoke is paired with the hub head: for each spoke, a symmetric contrastive loss (InfoNCE) over the training patients that have both modalities, with the same patient as the positive and every other patient as a negative. The optimizer updates the parameters of all heads, the hub's included; the hub's embedding is computed once per step and is not detached, so the hub receives gradients from every spoke. What makes it the hub is that it is a member of every pair; spokes are never paired with each other, and their similarity arises because each is pulled toward the hub, which is itself pulled toward all of them. The shared space is a compromise, and the choice of hub shapes it (the hub head-to-head in Step 5 found methylation and miRNA tie with gene expression).

#### How is the two-stage projection trained, for all modalities and for hub only? What is paired with what?

Stage 1 is finished and frozen: the heads are in evaluation mode (no dropout) and each patient's vector for each modality, in the 64-dimensional shared space, is computed once without gradients. Stage 2 trains one linear map W (64 to 1,024 dimensions, with a learned temperature) and nothing else; the stage 1 heads are not updated, and the same W is applied to every modality. The text side is fixed: the base clinical sentence (12 fields) of each patient is embedded with BGE-large (the [CLS] vector, L2-normalized), the mean of the training patients' vectors is subtracted and the result is re-normalized (BGE vectors share a large common component that otherwise swamps the contrastive loss; knowledge-graph entities need the same shift to be comparable). BGE is not trained. The loss is a sum, over the modalities used, of a symmetric InfoNCE between W applied to that modality's vectors and the patient's centered sentence embedding, over all training patients that have that modality (full batch, 300 epochs, AdamW, learning rate 0.001, weight decay 0.01). Negatives are the other patients within the same modality's set; there are no negatives across modalities. All modalities: five such terms (gene, slide, methylation, miRNA, RPPA) sharing the one W, so a patient with several modalities contributes one example per modality, all against the same sentence. Hub only: one term, gene expression only. At test time every modality's held-out vectors go through W and are compared with the held-out patients' centered sentence embeddings (text link) or with each other (modality pairs). The text-anchored baseline has no stage 1: each modality has its own head, from its own PCA features straight to the 1,024-dimensional text space, trained against the same sentence embeddings.

#### Does training the projection on all modalities help if the text is identical for each?

The text targets are identical, so all modalities adds no new text information. It adds variety in the inputs: a patient's slide, methylation and gene vectors sit in different places of the shared space. That helps in three ways: W has to work for every modality's region (a W fitted to gene expression's region extrapolates badly to the others, which sit near gene expression but not on it; the modality gap is about 0.14); it acts as data augmentation (W must send all of a patient's different vectors to the same sentence); and it adds patients who have a modality but no gene expression. The gain shows up mainly in keeping the modalities aligned with each other after projection (hub pairs 11.3 against 9.3, pairs never trained together 6.7 against 4.4) and barely in the text link (other modality to text 1.8 against 1.6, inside the noise).

#### Does it matter whether patient embeddings live in the same space as the literature knowledge graph? What about two graphs, one for patients and one for literature?

It makes sense as a design and our results support considering it; the full discussion is in the meeting note for Oct 22 (Meeting note (Oct 22)). Evidence: patient-to-patient alignment is strong (gene to methylation 16 times chance, gene to slide 6.6 to 8), patient-to-text is weak (2 to 6), the BGE projection costs 10 to 15 percent of the modality alignment, and grounding in gene names is weak (AUC 0.53 to 0.71), so reaching the literature graph through embedding similarity is unreliable. A two-graph design would keep the patient graph in the shared space at full strength and link it to the literature graph through explicit entities (mutated genes, copy-number events, subtype, stage, immune group, morphology terms mapped to Gene, Disease, Pathway, ClinicalEndpoint and TissueRegion nodes), with the two walks combined at shared entities. Easier: it skips the weakest link and the projection loss. Harder: it needs a feature-to-entity mapping and a rule for combining walks, and it loses free-text queries over patient vectors. Not tested: the literature side. Whether SAGE supports two graphs is a question for the team (the symbolic-edge item has been open since Oct 13). The neighborhood test (notebook 07b) checks whether the nearest patients in the shared space share explicit entities.

#### What does the neighborhood test (notebook 07b) do?

For every held-out patient and every query modality, the 5 nearest other held-out patients in the shared space (stage 1 of notebook 07) are found, using gene-expression vectors as the candidate pool for the cross-modal case. The mean of their feature values is the score for the query patient's own feature, and the AUC against the truth says how well neighborhoods recover it (0.5 is chance). Features: non-silent mutations in known bladder-cancer driver genes with at least 30 patients (frequently mutated passenger genes such as TTN mostly track mutational burden), copy-number events of known bladder-cancer genes, subtype, stage, pT, node status, and a top-versus-bottom immune/stromal group (partly circular for gene expression). Neither mutations nor copy number enter the shared space, so those are tested on information it never saw. References: same-modality neighbors in the shared space and in the unaligned PCA space. Rules fixed before the run: a feature is recovered if the AUC is at least 0.60 on random splits and 0.58 on held-out sites with permutation p at most 0.01; the graph claim is supported if the slide and at least two other non-hub modalities each recover at least 2 mutation or copy-number features and at least 2 of the 5 clinical and immune features (an earlier draft asked for half of all mutation features; most driver mutations leave no signature in expression or morphology, so that bar was changed before any run on real data); the list of recovered features per modality is the main result. Limits: about 76 held-out patients per fold, one repeat, many features, and it says nothing about the literature side. Result (run Oct 21, 5.9 minutes): the pre-specified claim is met for methylation, miRNA and RPPA and thinly for the slide. Recovered features: methylation 10, RPPA 8, miRNA 7, slide 4 (two near the thresholds). The neighbors carry the main subtype axes (FGFR3 mutation, AUC 0.68 to 0.78 for every modality; RB1 mutation, E2F3 amplification and CDKN2A deletion; papillary subtype; a partly circular immune/stromal group) but not the whole mutation profile: most driver mutations and stage stay at 0.49 to 0.62, and the mean AUC over the 23 mutation features is 0.52 to 0.58. The clinical part of the claim rests on the circular immune feature plus one borderline clinical feature per modality. Alignment adds little for same-modality neighbors and matters for cross-modal use (slide queries with gene-expression neighbors: FGFR3 0.683 against 0.612 from the slide's own unaligned neighbors).

#### What does it mean to subtract the training patients' mean from the BGE sentence embeddings, and why must the knowledge-graph entities get the same shift?

Why subtract a mean. Every patient sentence has the same shape ("Patient is a ... Diagnosed with ... bladder urothelial carcinoma. AJCC stage ... tumor grade ... Tumor mutational burden ..."), so their BGE vectors all point in almost the same direction; any two patients have a cosine similarity near 0.9. Think of everyone living in one neighborhood and measuring each person's position from the center of the earth: the numbers are dominated by the shared part and the small differences between people are hard to see. The contrastive loss compares cosine similarities, so with that shared component it cannot tell patients apart. Subtracting the mean sentence vector (the average over the training patients) is like measuring from the neighborhood's center instead: what remains is how each patient's sentence differs from the average patient. The result is then rescaled to length 1 so cosine similarity still works. The mean comes from training patients only, so nothing from the test patients leaks in.

What the shift means for the knowledge graph. After stage 2, a patient vector lives in this centered coordinate system (the average sentence is the origin). A knowledge-graph entity, for example the BGE embedding of "TP53" or "bladder cancer", lives in the original BGE coordinates, with the shared component still in it. Comparing the two directly would be like comparing a position measured from the neighborhood center with one measured from the center of the earth: the shared direction would dominate and the cosine would be meaningless. So an entity vector must first be moved into the same coordinates: subtract the same mean vector and rescale to length 1. Caveat: the mean is the average of patient sentences, and an entity name like a gene symbol does not look like a patient sentence, so the shift may not center entities well. That is one reason the grounding of patient embeddings in gene names was weak, and why the two-graph design with explicit entities avoids the problem.

#### Reminder: what is the conclusion of notebook 07?

Aligning the modalities first and adding a light projection into BGE second works as a candidate space for the knowledge graph. One shared space (gene expression as hub) matches one model per pair (12.4 against 12.4 times chance on gene pairs; 7.9 against 8.2 on pairs never trained together). The projection into BGE trained on all modalities costs about 10 to 15 percent of the modality alignment (11.3 and 6.7) but beats text-anchored heads (8.8 and 4.9, 5 of 5 folds). Training the projection on gene-text pairs only is worse. The text link stays weak for every method (1.3 to 2.8 times chance), because the clinical sentence carries little patient-specific information; the molecular sentence of notebook 08 improved it. Grounding in words is weak. Step 5: gene expression is a good hub but was not shown to be the best; methylation and miRNA tie. Decision: use the two-stage space (all modalities) as the candidate knowledge-graph space. Since then: notebook 09 found that the aligned embeddings add nothing to survival prediction beyond four clinical variables; the neighborhood test (07b) showed that the shared space carries the main subtype axes through patient neighborhoods; and the two-graph alternative (a patient graph in the shared space linked to a literature graph through explicit entities) is on the agenda for the Oct 22 meeting.

#### To align our patient embeddings with the current knowledge graph, do we have to change all of the graph's embeddings?

No, the stored graph does not change. Patient vectors from stage 2 are in the centered coordinate system (the mean training-patient sentence vector subtracted, then rescaled to length 1). To compare a patient vector with an entity, the entity's BGE vector is moved into the same coordinates at comparison time: subtract the same mean vector and rescale. It is a fixed transform applied on the fly (or stored as an extra column); the graph's edges, entity merging and original vectors stay as they are. The other direction, moving patient vectors back into the raw BGE coordinates, cannot be done exactly because the rescaling loses the vector's original length. Centering the text targets was a design choice made because the shared component of BGE vectors would otherwise swamp the contrastive loss; training against raw BGE vectors was not tested. Two caveats: the mean is an average of patient sentences, and an entity name such as a gene symbol does not look like one, so entities may not center well; and even after the shift, similarity between a patient and an entity is weak evidence (grounding AUC 0.53 to 0.71). It also needs the knowledge-graph team's retrieval code to apply the shift, which is a question for the meeting.

#### Is the conclusion of notebook 07 that gene expression is the hub and a BGE projection on all modalities pulls patients to the current knowledge graph?

Mostly yes, with three corrections. (1) The shared space is built with gene expression as the hub, and the projection is one linear map W trained on all modalities' vectors against the patient's own sentence; hub only was worse. (2) W does not train against the knowledge graph. It is trained against each patient's own clinical sentence, so patient vectors become comparable to anything embedded with BGE (entities included, after the shift); links to entities then rest on weak text-to-patient similarity, not on a trained connection to the graph's structure. (3) Gene expression is a good hub, not a proven best one (methylation and miRNA tie), and the molecular sentence (notebooks 08 and 09) is a better text target than the clinical sentence. What it influences next: use the two-stage space with the clinical plus molecular sentence as the text target as the candidate; aligned embeddings did not help survival; and the alternative of a patient graph in the shared space linked to the literature graph through explicit entities is the question for the Oct 22 meeting.

#### Neighborhood test (notebook 07b): what is it testing, and what did it find?

Question. In the two-graph idea, the patient graph hands explicit entities (a mutated gene, a copy-number event, subtype, stage, immune group) to a literature graph. That only works if patients that sit close together in the shared space actually share those entities.

Example. A patient has only a slide. Find the 5 patients whose gene-expression vectors are nearest to this slide's vector in the shared space, among the held-out patients of the fold. Those 5 have known mutations. The fraction of them with an FGFR3 mutation is the score for "this patient has an FGFR3 mutation". Over all queries, the AUC of that score against the truth says how well neighborhoods recover FGFR3 (0.5 is chance, 1.0 is perfect). The same is done for 35 features and for each query modality (slide, methylation, miRNA, RPPA, gene expression). A patient's own vectors are excluded. Mutations and copy number never entered the shared space, so they are tested on information it never saw. References: neighbors found within the same modality in the shared space, and in its own unaligned space.

Result. Methylation queries recover 10 features, RPPA 8, miRNA 7, slide 4. What the neighbors carry is the main molecular subtype axes: FGFR3 mutation (AUC 0.68 to 0.78 for every modality), RB1 mutation, E2F3 amplification and CDKN2A deletion, papillary subtype, an immune/stromal group (partly circular for gene expression), and TP53 and PPARG amplification at modest strength. Most driver mutations (PIK3CA, ARID1A, KMT2D, KDM6A and others) and stage stay near chance (0.49 to 0.62); the mean AUC over the 23 mutation features is only 0.52 to 0.58. The pre-specified claim is met for all four modalities, but thinly for the slide (two of its four recoveries sit at the thresholds), and the clinical part rests on the circular immune feature plus one borderline clinical feature per modality. Alignment adds little for same-modality neighbors; it matters for cross-modal use (slide queries borrowing gene-expression neighbors recover FGFR3 at 0.683 against 0.612 from the slide's own unaligned neighbors).

Reading. The patient side can supply a handful of subtype-axis entities through neighbors, at modest strength for slide-only patients. It cannot supply the full mutation profile; for that, and for any patient whose mutations are measured, use the patient's own measured features. The test says nothing about the literature side of the bridge.

#### If the patient modalities are already aligned to the knowledge graph's space, why must an entity's BGE vector still be moved at comparison time, and is there a way to avoid it?

Why. The projection W was not trained against the knowledge graph. It was trained against each patient's own clinical sentence, after the mean sentence vector was subtracted and the result rescaled. So patient vectors are aligned to patient sentences in a centered coordinate system, not to the entities' vectors, which were never in that system. Cosine similarity is measured from the origin, and the two systems have different origins; the shared component that every BGE vector carries then contributes unevenly to the comparison (more for an entity whose vector has a large shared part), so the similarity would reflect that, not relatedness. Moving the entity into the same coordinates (subtract the same mean vector, rescale) puts the two on the same footing.

Ways to avoid it. (1) Train W against the raw, uncentered BGE vectors; outputs then live in the original BGE coordinates and entities need no shift. Not tested: the shared component might weaken the contrastive signal (the learned temperature is capped at 100, so it may still work), and this is a cheap test, a rerun of the two-stage part of notebook 07 with raw targets (about 10 minutes). (2) Store a shifted copy of the entity vectors once, so nothing is done at query time (the stored graph is untouched). (3) The two-graph design: if the patient graph links to the literature graph through explicit entities, patient vectors are never compared with BGE entity vectors, so the problem does not arise. Moving the patient vectors back into raw coordinates instead does not work exactly, because the rescaling loses the original length.

## Notebook 11: does unpaired alignment work? (the gate before CHIMERA)

#### What does notebook 11 do, and what did it find?

The paper "Shared Geometry As A Rosetta Stone" aligns two embedding spaces with no paired examples, by finding one orthogonal map from the shape of the two point clouds. The meeting plan was to use it on CHIMERA. Notebook 11 first checks, on TCGA-BLCA where every correspondence is known, whether it works at all. Gates fixed before the run: (1) top-5 lift at least 3 and FOSCTTM (0.5 is random, 0 perfect) at most 0.40 and better than a random map in every fold; (2) unpaired data on top of k known pairs matches or beats an orthogonal map from the same k pairs; (3) transfer to CHIMERA, only if 1 or 2 pass. Result: gate 1 passed for gene expression to methylation only (unpaired lift 3.0 to 3.5 against 16 for the paired methods; CKA 0.90, the paper's predictor); it failed for gene to slide (1.6 to 2.0, FOSCTTM 0.43 to 0.48, CKA 0.64), gene to miRNA, methylation to slide and gene to RPPA. Gate 2 held only for gene to methylation. Unexpectedly, with 100 pairs or fewer a plain orthogonal map beat our contrastive alignment on every pair (gene to slide at 20 pairs: 3.4 against 1.65 times chance); the contrastive alignment overtook it only with all about 330 pairs. Reading: unpaired alignment recovers patient correspondence weakly, and only where the two geometries are near-identical; it does not recover slide to RNA at this sample size.

#### Is testing the Rosetta Stone approach on CHIMERA blocked by anything in notebooks 08 to 14?

Not technically, but its own gate (notebook 11) already fails for gene expression to slide, the CHIMERA case (slide, RNA and clinical data; 176 public training patients, fewer than the 330 used here). Notebook 14 adds that a text bridge between cohorts with no shared patients does not work, and that about 10 true pairs with an orthogonal map give about 3 times chance, more than the unpaired or text-bridge routes. Notebooks 08, 09, 10, 12 and 13 do not block it (grounding, survival fusion, the CT fusion grid, pooling and native text encoders are independent of the aligner). Practical prerequisites for any transfer test: a UNI-based version of the TCGA alignment (CHIMERA ships UNI slide features only, 224 px tiles at 0.25 micrometers per pixel; ours use the KEEP backbone, 256 px at 20x; notebook 04 Part 1 has UNI within about 0.03 of KEEP on random splits); RNA restricted to shared genes and harmonized (RSEM here, DESeq2 there); the reserved half of CHIMERA untouched until the final score; the license (CC-BY-NC-SA) and the publication embargo; and its endpoint differs (progression in high-risk non-muscle-invasive disease against overall survival in mostly muscle-invasive TCGA-BLCA). There is also no reference embedding to compare an aligned representation with (the shipped data are UNI slide features only). Better uses of CHIMERA's paired patients: a transfer test of the paired shared space, or a few-pair orthogonal map fitted on part of CHIMERA and scored on the rest.

#### What does the raw-target test (notebook 07c) do?

Notebook 07 trains the projection W against BGE sentence embeddings with the training patients' mean removed, so entities must be shifted the same way before they are compared with patient vectors. 07c asks whether W can be trained against the raw BGE vectors instead, so that entities need no shift. It runs the same stage 1 space, folds and patients with two projections (centered targets, raw targets) and a third evaluation (the centered projection compared with unshifted word prompts). Scores: top-5 lift between modalities and between modalities and text, and zero-shot grounding AUC for subtype, grade and stage. Rules fixed before the run: raw targets are acceptable if no group's lift is more than 0.5 below the centered version on random and held-out-site splits and the mean grounding AUC is at most 0.03 below; the shift matters if the unshifted prompts lose at least 0.03 grounding AUC against the centered projection. Limits: one repeat, 3 labels with short phrases (a weak test of entity comparability; real entity names need the graph's node names), and it says nothing about how strong patient-to-entity links are. Tested on synthetic data; not yet run on Phoenix.

#### Are we using the Rosetta Stone approach on CHIMERA now? Might it work better on TCGA-BLCA? How else can CHIMERA be used?

On CHIMERA now: no. The pre-set gate in notebook 11 fails for gene expression to slide (unpaired lift 1.6 to 2.0, FOSCTTM 0.43 to 0.48, CKA 0.64), and CHIMERA has fewer patients (176) than the 330 used there; nothing has been run on CHIMERA. On TCGA-BLCA: it was tested there; it works only where the two geometries are nearly identical (gene expression to methylation, lift 3.0 to 3.5, CKA 0.90; the paired methods reach about 16). The paper's own predictor, CKA, is low for the other pairs (0.14 to 0.66), which suggests the paper's solver and more seeds would help little. Untested: a CKA screen across all 28 pairs and all slide encoders (minutes), and more patients. A few true pairs beat it: an orthogonal map from 20 pairs gives 3.4 times chance for gene to slide against 1.65 for our contrastive alignment. Other uses of CHIMERA's paired patients: a transfer test of the paired shared space (fit on TCGA, score CHIMERA's true pairs); pooled training of gene to slide with CHIMERA's patients added; a few-pair orthogonal map fitted on part of CHIMERA and scored on the rest; a progression benchmark (expected null). Prerequisites: a UNI-based TCGA alignment (CHIMERA ships UNI features at a different tile scale), harmonized RNA (RSEM against DESeq2), the reserved half of CHIMERA untouched, the license and embargo, and the different endpoint. Details are in section 8 of the meeting note.

#### What does the CKA screen (notebook 11b) do?

The paper's own predictor of whether unpaired alignment can work is CKA, the similarity of the geometry of two embedding sets of the same patients (1 is identical). Notebook 11 found the unpaired aligner works only for gene expression to methylation (CKA 0.90) and fails for the pairs with CKA 0.14 to 0.66. 11b computes unbiased linear CKA (64-component PCA features, site-centered, not whitened) for all 28 pairs of the eight modalities and for gene expression against each of the six slide encoders, with a shuffled-pairing null, a subsample range and the paired alignment lift for comparison. Rule fixed in advance: a pair is a candidate for the unpaired aligner if CKA is at least 0.80 and at least 0.30 above its null; a slide encoder is more promising than the KEEP backbone if its CKA with gene expression is at least 0.10 higher; a candidate still has to pass the notebook 11 gate. It is a diagnostic fitted on all patients (no held-out set), and the 0.80 threshold rests on five pairs. Tested on synthetic modalities; not yet run on Phoenix.

#### What does the CHIMERA notebook (notebook 15) do, and how is it run?

CHIMERA's patients are paired (slide, RNA and clinical data on the same patients), so they can be used without the unpaired aligner. Notebook 15 scores three uses on gene-expression-to-slide retrieval (top-5 lift in pools of 76, comparable with TCGA): (1) transfer, fit on all TCGA pairs and score CHIMERA's pairs, with a held-out-TCGA-sites reference, a shuffled-training control and a version without target harmonization; (2) pooled training, 5 folds with TCGA sites held out and a CHIMERA part held out, training on TCGA only, CHIMERA only or both, paired by fold; (3) few pairs, an orthogonal map and our contrastive alignment fitted on k = 5 to 100 CHIMERA pairs and scored on the rest; and, optionally, (4) a cross-validated Cox benchmark for CHIMERA's progression endpoint (clinical alone against clinical plus the aligned embedding). Harmonization is unsupervised: shared genes, the 2,000 highest-variance on TCGA, TCGA centered by site, CHIMERA by cohort mean, each cohort z-scored; the TCGA slide vectors must be UNI (CHIMERA ships UNI, at a different tile scale). With DRY_RUN on (the default) the notebook builds a pseudo second cohort of 176 patients from whole TCGA sites and runs steps 1 to 3, which tests the plumbing and gives the within-TCGA calibration against which CHIMERA numbers should be read; for the real data, fill in load_chimera() and set DRY_RUN to False. Rules fixed in advance: transfer works if the lift is at least 3 and the control is within 0.03 of chance; pooling helps if the top-5 gain is at least 0.03 and positive in at least 4 of 5 folds on the CHIMERA part and on held-out TCGA sites; step 3 reports the smallest k at which the orthogonal map reaches lift 3. Limits: the dry run is optimistic about transfer; about 176 patients make pools small and lifts noisy; the endpoint and population differ from TCGA-BLCA; the license (CC-BY-NC-SA) and the publication embargo restrict what may be published; keep a held-out half of CHIMERA untouched until the final score. Tested on synthetic cohorts in both paths; not yet run on Phoenix, and the CHIMERA files are not on Phoenix yet.

## Notebook 08 in plain language: does a patient's embedding land near the right gene names? (Oct 21)

The question. The knowledge graph's nodes are things like genes, pathways and diseases. Notebook 07 made a space where a slide, a methylation profile or an miRNA profile sits near the same patient's other data and is comparable to BGE text. Notebook 08 asks the question the graph cares about: can a patient's embedding be placed next to the names of the genes that describe that patient?

What is new: the molecular sentence. Notebook 07's text was a short sentence about age, stage and grade, which says little about a patient's biology. Notebook 08 builds a sentence from the patient's own genomics: which of 32 known bladder-cancer genes carry a non-silent mutation, which of 12 are amplified and which of 5 are deleted. Example (patient TCGA-4Z-AA83): "Somatic non-silent mutations: ARID2, FGFR3, KDM6A, KMT2C, TSC1. Copy-number amplification: none. Copy-number deletion: none." 407 patients have one, with 400 distinct sentences. It is used alone or after the clinical sentence as the text target. The gene lists were chosen by me from the TCGA bladder papers (printed when the notebook runs); very long genes that mostly track mutational burden (TTN, MUC16) are left out.

Three tests.

1. Retrieval: is the text link stronger? Yes, about double. Gene to text goes from 2.8x chance (clinical sentence) to 5.3x (molecular) and 6.6x (clinical plus molecular); other modalities to text from 1.8x to 3.4 to 3.6x. The modality-to-modality alignment is unchanged (hub pairs 11.3x to 11.5x). The two-stage space and the text-anchored one are now equal on the text link; two-stage still wins on modality pairs. Caution: the sentence includes copy-number calls that also drive gene expression, so part of the stronger gene-to-text link is real multi-omic signal and partly circular.
2. Gene grounding: is a patient closer to the right gene name? For each gene, every patient's embedding (projected into BGE) is scored by how much closer it is to the words for that gene than to the words for the other genes (for example "TP53" against the other genes' names). The score is then graded by AUC against whether the patient really has the alteration: 0.5 is a coin flip, 1 is perfect. Result: weak but real. Mean AUC over genes: mutations 0.53 to 0.58, amplifications 0.56 to 0.66, deletions 0.55 to 0.71 (slide lowest, gene expression and methylation highest). The best cases are the subtype-defining events: FGFR3 mutation 0.69 through the slide (equal to its ceiling), E2F3 and SOX4 amplification 0.62 to 0.63 (same amplicon), RB1 and ERCC2 about 0.61; through gene expression or methylation the same genes reach 0.76 to 0.84. The patient's own sentence scores 0.97 to 0.98 against these prompts, so the scoring works, and shuffled-pairing controls sit at 0.47 to 0.53. Writing the gene as a bare symbol ("TP53", how a graph node is probably named) works as well as the sentence style (difference under 0.015).
3. The ceiling: how much is in the space at all? A plain logistic regression from the 64-number joint-space vector straight to each gene label (no text involved). It reaches only 0.55 to 0.63 for mutations and 0.56 to 0.78 for copy number, so the information is thin to begin with. Going through text keeps about 60 to 80 percent of the available signal above chance for gene expression, methylation and protein, and about 35 to 45 percent for the slide. A further check showed that the alignment heads do not throw gene-level information away (ceiling from the 64 PCA features before the heads equals the ceiling after: gene amplification 0.745 against 0.759, mutation 0.631 against 0.637), so a bigger joint space would not help.

What it means.

- A patient's slide cannot be read for specific mutations by comparing it with gene names (AUC about 0.54 for mutations); only subtype-level events (FGFR3, RB1, E2F3) come through, and more clearly through gene expression and methylation. The limit is mostly the modalities at about 330 training patients, with the text route costing a further 0.04 to 0.10 AUC.
- That is part of the reason for the two-graph proposal in the meeting: instead of asking the slide's vector to land near gene names, give the patient explicit edges from the genes that were measured in that patient. The molecular sentence is exactly that bridge written as text. The neighborhood test (07b) later showed that patients' neighbors in the shared space carry the main subtype axes.
- Decision recorded in the log: use the two-stage space with the clinical-plus-molecular sentence as the candidate knowledge-graph space.

Not shown. Real knowledge-graph node names (the bare-symbol style is an assumption, so grounding should be rerun when the team shares the node list or the GraphML); genes outside my tracked lists; anything on hypothesis quality. Limits: 5 folds, one repeat, fixed settings, rare alterations are noisy with about 76 test patients per fold, and the gene lists are from the literature, not independent of the cohort's own papers.

Later notebooks affected. None changes. Notebooks 09 and 10 use the same joint space for survival (no gain); the grounding rerun waits for the real node names.

## Q&A (Oct 21): notebook 08 follow-up questions

### How can modalities sit close to each other and also close to the knowledge graph's genes, pathways and diseases? Do the two goals conflict?

How it works. Two stages. Stage 1 builds the shared 64-number space: each modality gets a small head, and the heads are trained so that the same patient's slide, gene expression, methylation, miRNA and protein vectors land close together. Stage 2 then freezes those heads and learns one linear map W from the 64-number space into BGE's 1024-number space, trained so that W applied to a patient's vector lands near the BGE embedding of that patient's text. Because the same W is applied to every modality, vectors that were close in stage 1 stay close after W, and each one is also pulled toward the patient's text.Do they conflict? Not in direction (the same patient's text is the target for all modalities) but in capacity and information:

- The projection costs about 10 to 15 percent of the modality alignment (12.4x to 11.3x for hub pairs); freezing stage 1 is what keeps the cost that small.
- The text is a coarse target (many patients share nearly the same sentence), so the pull toward text is weak (3.5 to 6.6 times chance).
- The map starts from only 64 numbers, so patient vectors fill a small corner of BGE's 1024-dimensional space, and a gene's name vector mostly lies outside it. Closeness to names is therefore limited by design.
- Training never saw the knowledge graph's entities. Closeness to a gene exists only if the patient's sentence mentions that gene (the molecular sentence does; the clinical one barely does), and pathways and diseases were not tested at all (only 32 mutated, 12 amplified and 5 deleted genes).Training on gene-text pairs alone (two_stage_hub) did conflict: it distorted the other modalities (non-hub pairs 4.4x against 6.7x), which is why stage 2 uses all modalities.

### If the molecular sentence helps gene-text, is it still useless for text-anchored alignment unless the other modalities get equally good text?

Partly right, and partly not:

- The text is about the patient, not the modality. The same molecular sentence is paired with every modality of that patient, and it helped the others too: other modality to text went from 1.8x to 3.4 to 3.6x (gene to text from 2.8x to 5.3 to 6.6x). The others sit lower because their vectors hold less of that information (the slide reads mutations at AUC about 0.54).
- It did not rescue text anchoring as a way to align modalities. With the molecular sentence, text-anchored still trails the two-stage space on modality pairs (hub 10.0x against 11.7x, non-hub 6.0x against 7.3x), and direct alignment stays best. The text link of the two is now equal.
- What we gain: (1) the bridge to the knowledge graph: a text link to genes is what lets a patient connect to gene entities, and the molecular sentence is also the explicit-entity bridge of the two-graph proposal written as text; (2) a finding about what limits text: content matters, not length (richer clinical text did not help, genomic content did); (3) the candidate knowledge-graph space (two-stage with clinical plus molecular text); (4) a diagnostic that the modalities themselves hold little mutation information (the ceiling), so no text anchor could do much better.
- Limit: the sentence needs mutation and copy-number calls, so it exists only for patients who were sequenced. It is a training signal, not an input at test time. CHIMERA ships RNA but no mutation or copy-number calls, so this sentence could not be built there.

### "A patient's slide can't be read for specific mutations by comparing it with gene names": an example

Take a patient whose tumor has a PIK3CA mutation. Project their slide into BGE space and score how close it is to the words "PIK3CA" compared with the other genes' names. Do that for all patients. If the slide held the information, the mutated patients would score higher than the others. We measure this with AUC: pick one mutated and one non-mutated patient at random; AUC is how often the mutated one scores higher (50 percent is a coin flip). For the slide the average over mutations is about 0.54, so the mutated patient wins only 54 times in 100, barely better than guessing. A classifier trained directly on the slide vector with the true labels gets the same (about 0.54 to 0.55), so the cause is the slide vector, not the gene names or the text route. The exceptions are events that change how the tumor looks: FGFR3 mutation reaches 0.69 through the slide (FGFR3-mutated bladder tumors tend to be papillary and low grade, which is general knowledge and was not tested here), and through gene expression or methylation FGFR3, RB1 and E2F3 reach 0.76 to 0.84, because those molecular profiles reflect them directly.

## "Patients' neighbors carry the main subtype axes", in simple terms (Oct 21)

The picture. Think of every patient as a dot on a map (the shared space). A patient's slide, methylation, gene expression and so on all sit at that patient's dot. The neighborhood test (notebook 07b) asks: if I look at the 5 closest dots to a patient, do those neighbors resemble the patient in facts that were never used to draw the map (mutations, copy-number events, subtype, immune status)?

A concrete example. Take a patient for whom we only have a slide. Place the slide's vector on the map and find the 5 nearest other patients (using their gene-expression vectors). Look up what is known about those 5: say 3 of them carry an FGFR3 mutation, so the neighbors' FGFR3 average is 0.6. Do this for every patient. If the neighbors carry real information, patients who truly have an FGFR3 mutation should get higher neighbor averages than those who do not. AUC measures this: pick one mutated and one non-mutated patient at random, and AUC is how often the mutated one has the higher neighbor average (0.5 is a coin flip). Results: FGFR3 mutation 0.68 to 0.73 for slide neighbors, 0.74 to 0.78 for methylation, miRNA, protein and gene-expression neighbors.

"Axes". Bladder tumors differ mainly along a few broad lines, and those are what the neighbors recover: (1) the FGFR3 / papillary line; (2) the cell-cycle line (RB1 mutation, E2F3 amplification, CDKN2A deletion); (3) immune and stromal infiltration (the "immune/stromal high" group; this one is partly circular, because it is computed from gene expression and the neighbors were found with gene-expression vectors). It is like neighbors in a city: they tell you the kind of district (downtown, suburb, industrial) but not someone's exact job. Specific driver mutations such as PIK3CA, ARID1A, KMT2D and KDM6A, and stage, stay near chance (AUC 0.49 to 0.62), and the mean over the 23 mutation features is only 0.52 to 0.58.

By modality. Features recovered by the pre-set rule: methylation 10, protein 8, miRNA 7, slide 4 (two of those near the thresholds). So the slide's neighbors carry the axes only thinly. Alignment helps mostly when the slide borrows gene-expression neighbors (FGFR3 0.683 against 0.612 from the slide's own unaligned neighbors).

Why it matters for the graph. A patient with only a slide could be given a few likely entities (FGFR3 mutated, papillary, immune-high) from neighbors, at modest strength. Fine details, and any patient whose mutations were measured, should use the measured values instead.

## Notebook 09 in plain language: fusion and survival (Oct 21)

The question. Does combining a patient's aligned embeddings predict overall survival (409 patients, 179 deaths), and does the alignment help compared with the raw features? C-index in plain words: take two patients where one died first; did the model give the one who died earlier the higher risk? 0.5 is a coin flip, 1 is perfect.

The set-up. A small neural network with a Cox loss (the standard survival loss). Inputs: raw features reduced to 64 numbers per modality, the aligned embeddings, one mean aligned vector per patient, and the clinical-sentence embedding; combined by averaging, concatenation or a learned gate. Five folds, three seeds. The aligned embeddings of the training patients are made out-of-fold, so the survival model never trains on tighter embeddings than it is tested on.

The story in seven steps, including a correction.

1. First grid (Step 5): fusion beats the clinical-sentence network alone (0.609 up to 0.660, 5 of 5 folds for the best rows). It looked like a win.
2. Calibration (Step 6): a plain Cox model on four variables (age, stage, grade, sex) scores 0.657 on the same folds. So 0.660 is no better; the gains were over a weak baseline. This is the key lesson of the notebook.
3. Structured clinical branch (Step 7): with the four variables as the clinical input, adding any embedding branch changed the score by -0.067 to +0.009.
4. Few extra components (Step 8): clinical variables plus the first 10 components of the mean aligned vector scored +0.02 in 4 of 5 folds. It was exploratory (30 comparisons, so a winner may be luck).
5. Confirmation on new splits (Step 9): +0.004, better in 10 of 15 folds, fold spread 0.033. The +0.02 did not reproduce.
6. Learning curves (Steps 10 and 11): with more training patients the extra-component model climbs toward the clinical baseline and ends only +0.004 above it, far inside the noise.
7. The metrics the lead asked for (Step 12): clinical model hazard ratio 2.39 (95% CI 1.75 to 3.27, log-rank p below 0.001); with 10 aligned components 2.51 (1.85 to 3.46); the aligned vector alone C-index 0.594, hazard ratio 1.70 (1.26 to 2.29). The aligned vector carries a real but modest signal on its own and adds nothing once the clinical variables are in.

Other findings. Aligned and raw features tie for survival. For single modalities, alignment loses some prognostic signal (slide -0.049, methylation -0.038), plausibly because the shared space keeps what modalities have in common and drops what is specific to each. One mean aligned vector per patient works as well as separate branches and handles a missing modality for free. The learned gate is the weakest operator. Label-shuffled controls sit at 0.49.

Conclusion. No detectable gain from the aligned embeddings over age, stage, grade and sex. A diffuse gain of about 0.02 cannot be excluded with 409 patients. The embeddings are for retrieval and cohort discovery, not prediction.

Cautions. The three split seeds reuse the same patients, so runs are not independent and the intervals are optimistic; the median split into two risk groups throws information away; hospital is not accounted for (a Cox model with errors clustered by site is the natural next check, not built). Notebook 10 repeats the question with ten fusion operators, CT and slides, with the same answer; its extra metrics (Step 7) are built and not yet run.

## Q&A (Oct 21): neighborhood test, survival network, raw against aligned, and end tasks

### Does the neighborhood test show only a weak link, close to chance?

Mostly yes, with a few real exceptions. Across the 23 mutation features the average AUC is only 0.52 to 0.58, and stage and most drivers (PIK3CA, ARID1A, KMT2D, KDM6A) sit at 0.49 to 0.62. A handful of features are moderate: FGFR3 mutation 0.68 to 0.78, E2F3 amplification 0.58 to 0.74, CDKN2A deletion 0.55 to 0.74, RB1 mutation 0.58 to 0.77, and the immune group 0.69 to 0.93 (partly circular). In AUC terms 0.5 is chance, 0.7 to 0.8 is a moderate signal and 0.9 would be strong, so the right words are "a moderate signal for a handful of subtype-axis features", not "strong". Two references help: gene expression's own neighbors reach only 0.78 for FGFR3, so 0.68 to 0.78 is close to what any modality's neighbors give; and the slide is the weakest (4 features pass the rule, two barely). I softened the wording in the meeting note accordingly.

### Why these inputs to the survival network (raw features, aligned embeddings, one mean aligned vector, clinical sentence)?

They are alternatives compared in separate rows, not all fed in together. The question had two parts: does fusing modalities help, and does our alignment help. Raw features (64 principal components per modality) are what you would do without alignment, the control for the second question. Aligned embeddings per modality are the alignment used the usual way. One mean aligned vector per patient is the idea behind the knowledge-graph space (a single patient vector that tolerates a missing modality). The GatorTron clinical-sentence embedding was the clinical branch of the earlier ICE notebooks, kept for continuity, and carries stage and grade.

### A plain Cox model is the classic linear model? Why is the network not much better?

Yes: the classic Cox proportional-hazards model, a linear model of the log hazard (here with a small ridge penalty). Likely reasons, in the order I would weigh them:

- Not much to gain: the signal sits in four variables (age, stage, grade, sex) that act roughly linearly on risk, so a flexible network has little extra structure to find.
- Too many parameters for the events: a training fold has about 330 patients and about 140 deaths; a common rule of thumb is about 10 events per input variable, which allows roughly 14 inputs, and the 64-number branches exceed that several times over. The four-variable network (0.647) scores slightly below the linear model (0.657), and adding embedding branches lowered it further (-0.067 to +0.009).
- Too little data: partly. The networks with clinical inputs rise by about 0.03 from 25 to 100 percent of the training patients, so more data would narrow the gap; the linear model is flat (it has only a few weights).
- Not tuned: the network used fixed settings (200 full-batch epochs, no per-model tuning).
- And the embeddings themselves add no information beyond the clinical variables (hazard ratio check in Step 12). This list is my reasoning from the learning curves and the controls; I have not isolated each cause.

### What "aligned vs raw: they tie for survival" compares

Raw = the modality's own features reduced to 64 principal components (fitted on the training patients, centered by hospital), no alignment. Aligned = the same modality after the shared-space alignment and projection into BGE space, reduced to its 64 main directions. Results from notebook 09 (C-index, mean over 5 folds; differences are inside the fold spread of 0.02 to 0.04):

| Fused input (clinical sentence plus ...) | Operator: average | Concatenation | Gate |
|---|---|---|---|
| RAW omics | 0.633 | 0.635 | 0.610 |
| ALIGNED omics (separate branches) | 0.638 | 0.635 | 0.621 |
| MEAN ALIGNED vector, omics | 0.632 | 0.652 | 0.622 |
| RAW omics + slide | 0.647 | 0.642 | 0.620 |
| ALIGNED omics + slide | 0.651 | 0.642 | 0.613 |
| MEAN ALIGNED vector, omics + slide | 0.643 | 0.660 | 0.633 |

Aligned minus raw is between -0.007 and +0.018 at every operator (better in 1 to 4 of 5 folds). Single modalities alone (C-index): raw slide 0.597, gene 0.586, methylation 0.576, protein 0.548, miRNA 0.503; aligned slide 0.548, gene 0.562, methylation 0.539, miRNA 0.538, protein 0.537; so alignment loses signal for the slide (-0.049, 0 of 5 folds) and methylation (-0.038), and gains for miRNA (+0.035, 5 of 5). The label-shuffled control gives 0.49. All of these sit below the plain four-variable Cox model (0.657) except the best fused row (0.660).

### Should we compare different end tasks (retrieval, survival, ...)?

Yes, and most of the numbers exist but are scattered. We already measured: cross-modal retrieval (notebooks 04, 07), zero-shot labeling by gene names (08), neighbor feature recovery (07b), supervised probes of the same labels (08, the "ceiling") and survival (09, 10). What is missing is one scorecard: the same few representations (raw PCA features, the stage-1 shared space, the BGE-projected space) against the same few tasks, in one table. That table would show directly where alignment helps (cross-modal retrieval and neighbor-based cohort discovery) and where it does not (survival), which is the project's real claim. A cheap addition is a supervised subtype probe (papillary, immune group, a few key mutations) on raw against aligned features, on the same folds. Proposed order: build the scorecard from existing results first (no compute), then run the probe.
