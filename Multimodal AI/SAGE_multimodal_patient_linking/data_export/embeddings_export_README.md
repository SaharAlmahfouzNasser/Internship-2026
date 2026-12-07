# TCGA-BLCA embeddings (export)

One file per embedding set. Every file has a `patient_id` column (TCGA barcode, 12 characters) and numeric columns `d0`, `d1`, ...; slide files per slide also have `slide_id`. `manifest.csv` lists every file with its modality, encoder, number of rows and patients, dimension and source path.

## Files

                                         file      modality        encoder   level  n_rows  n_patients  dim                                                                                             source
           slide/slide_conch_per_slide.csv.gz         slide          conch   slide     457         386  512            /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_conch.npy
         slide/slide_conch_per_patient.csv.gz         slide          conch patient     386         386  512            /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_conch.npy
  slide/slide_conch_backbone_per_slide.csv.gz         slide conch_backbone   slide     457         386  512   /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_conch_backbone.npy
slide/slide_conch_backbone_per_patient.csv.gz         slide conch_backbone patient     386         386  512   /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_conch_backbone.npy
            slide/slide_keep_per_slide.csv.gz         slide           keep   slide     457         386  768             /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_keep.npy
          slide/slide_keep_per_patient.csv.gz         slide           keep patient     386         386  768             /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_keep.npy
   slide/slide_keep_backbone_per_slide.csv.gz         slide  keep_backbone   slide     457         386 1024    /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_keep_backbone.npy
 slide/slide_keep_backbone_per_patient.csv.gz         slide  keep_backbone patient     386         386 1024    /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_keep_backbone.npy
             slide/slide_uni_per_slide.csv.gz         slide            uni   slide     457         386 1024              /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_uni.npy
           slide/slide_uni_per_patient.csv.gz         slide            uni patient     386         386 1024              /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_uni.npy
           slide/slide_uni2h_per_slide.csv.gz         slide          uni2h   slide     457         386 1536            /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_uni2h.npy
         slide/slide_uni2h_per_patient.csv.gz         slide          uni2h patient     386         386 1536            /path/to/scratch/sage_outputs/wsi/features_none/slide_embeddings_uni2h.npy
                    text/text_base_bge.csv.gz clinical text       base_bge patient     411         411 1024                          /path/to/scratch/sage_outputs/clinical_text/emb_base_bge.npy
              text/text_base_gatortron.csv.gz clinical text base_gatortron patient     411         411 1024                    /path/to/scratch/sage_outputs/clinical_text/emb_base_gatortron.npy
                    text/text_rich_bge.csv.gz clinical text       rich_bge patient     411         411 1024                          /path/to/scratch/sage_outputs/clinical_text/emb_rich_bge.npy
              text/text_rich_gatortron.csv.gz clinical text rich_gatortron patient     411         411 1024                    /path/to/scratch/sage_outputs/clinical_text/emb_rich_gatortron.npy
                          ct/ct_merlin.csv.gz            CT         merlin patient     107         107 2048      /path/to/scratch/ice_import/radiology_embeddings/radiology_merlin_embeddings.npy
                         ct/ct_radclip.csv.gz            CT        radclip patient     107         107  768     /path/to/scratch/ice_import/radiology_embeddings/radiology_radclip_embeddings.npy
                     ct/ct_radimagenet.csv.gz            CT    radimagenet patient     107         107 2048 /path/to/scratch/ice_import/radiology_embeddings/radiology_radimagenet_embeddings.npy

## What these are, and what to keep in mind

- **Slides**: tissue tiles at 20x (256 px; the KEEP tile size is an assumption), at most 20,000 tiles per slide, mean of the tile vectors per slide; the per-patient file averages a patient's slides. No stain normalization. Vector norms differ by encoder (KEEP about 0.7, the others about 8 to 19), so normalize before comparing across encoders. **Slide vectors also carry the tissue source site** (site is predictable from them at 0.48 to 0.84, chance 0.05), so evaluate across sites.
- **Clinical text**: embeddings of a one-sentence summary of about 12 clinical fields (age, sex, race, histology, stage, grade, mutational burden, smoking), made with GatorTron or BGE; richer variants are named by tier. Outcome and follow-up fields are not in the sentences.
- **CT**: whole-scan embeddings for 107 patients only. They carry sex, age and BMI but no detectable tumor information.
- **Not included**: omics (gene expression, methylation, miRNA, protein, copy number and mutations are raw features, not embeddings), the aligned shared-space embeddings (computed inside cross-validation folds, not saved), and CHIMERA (license and embargo not yet confirmed).
- **Source data**: TCGA-BLCA from the cBioPortal publication export and the GDC; pathology reports from TCGA-Reports. Treat this folder as internal until the data-use terms have been checked for the intended audience.
