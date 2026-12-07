# TRIDENT job summary

This file is updated once per run and summarizes what TRIDENT has done in this `job_dir`.

- Per-slide machine-readable state lives in `wsi_states/*.json`.
- Per-run manifests live in `runs/*.json`.

## Run 2026-10-07T16:01:34-0400 (trident 0.3.2) — run_id=e74fb7191a78
- Tool: `run_batch_of_slides`
- Status: **error**
- Finished: `2026-10-07T18:10:30-0400`
- Slides with state: 243
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- segmentation: completed: 242, running: 1

## Run 2026-10-07T18:15:40-0400 (trident 0.3.2) — run_id=497499454d70
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-07T18:36:35-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 242, running: 1

## Run 2026-10-07T18:37:37-0400 (trident 0.3.2) — run_id=32530d48077c
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-07T18:51:44-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 242, running: 1

## Run 2026-10-08T14:00:27-0400 (trident 0.3.2) — run_id=592a60bf1910
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:21:40-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:26:57-0400 (trident 0.3.2) — run_id=dd1cdbe01962
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:27:01-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:27:08-0400 (trident 0.3.2) — run_id=7c3d279f9c2e
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:27:09-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:27:15-0400 (trident 0.3.2) — run_id=a41373dfb75d
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:27:16-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:27:23-0400 (trident 0.3.2) — run_id=66a27974ff60
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:27:24-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:27:30-0400 (trident 0.3.2) — run_id=40ab526312b8
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:27:31-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, skipped (geojson_not_found): 215
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:27:37-0400 (trident 0.3.2) — run_id=d43f3892503c
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:46:29-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:53:20-0400 (trident 0.3.2) — run_id=da5e44a16fb2
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:53:21-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:53:27-0400 (trident 0.3.2) — run_id=7d6e44921941
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:53:27-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:53:34-0400 (trident 0.3.2) — run_id=406b70b25b4b
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:53:34-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:53:40-0400 (trident 0.3.2) — run_id=edf12b49b028
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:53:41-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T15:53:47-0400 (trident 0.3.2) — run_id=b8fea19cb67e
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T15:53:47-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:21:38-0400 (trident 0.3.2) — run_id=33498f90ca10
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:21:45-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:22:22-0400 (trident 0.3.2) — run_id=255d15d0db3f
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:22:24-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:22:30-0400 (trident 0.3.2) — run_id=8ec046d7561f
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:22:31-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:22:38-0400 (trident 0.3.2) — run_id=272a89675530
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:22:39-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:22:46-0400 (trident 0.3.2) — run_id=9df666f909ff
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:22:47-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:22:54-0400 (trident 0.3.2) — run_id=43072023662c
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:22:55-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:01-0400 (trident 0.3.2) — run_id=b1c47d970ee1
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:02-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:08-0400 (trident 0.3.2) — run_id=5b5f42a6e98f
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:08-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:15-0400 (trident 0.3.2) — run_id=c414e7c3ab42
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:15-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:22-0400 (trident 0.3.2) — run_id=ffeade574502
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:22-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:28-0400 (trident 0.3.2) — run_id=87e2846e2e67
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:29-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:35-0400 (trident 0.3.2) — run_id=5f0884e7e9ab
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:23:35-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 213, skipped (geojson_not_found): 2
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:23:42-0400 (trident 0.3.2) — run_id=93b4a2f17615
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:34:32-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:39:11-0400 (trident 0.3.2) — run_id=68777d4ffa5c
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:39:11-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:39:17-0400 (trident 0.3.2) — run_id=db2d9498430d
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:39:18-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:39:24-0400 (trident 0.3.2) — run_id=9d1f27cd6b1f
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:39:24-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:39:30-0400 (trident 0.3.2) — run_id=a221fb86f7b9
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:39:31-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-08T16:39:37-0400 (trident 0.3.2) — run_id=d11deac10e76
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-08T16:39:37-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, skipped (locked): 2, running: 1

## Run 2026-10-09T03:51:05-0400 (trident 0.3.2) — run_id=c1cc2825b1d5
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-09T03:54:01-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": true, "remove_holes": false, "remove_penmarks": true, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "seg", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 212, skipped (geojson_not_found): 2, skipped (locked): 1
- segmentation: completed: 454, completed (locked): 2, running: 1

## Run 2026-10-09T03:54:43-0400 (trident 0.3.2) — run_id=c473293a6e7f
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-09T03:54:51-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 256, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 214, skipped (locked): 1
- segmentation: completed: 454, completed (locked): 2, running: 1

## Run 2026-10-09T03:54:58-0400 (trident 0.3.2) — run_id=07b561f64796
- Tool: `run_batch_of_slides`
- Status: **completed**
- Finished: `2026-10-09T03:55:03-0400`
- Slides with state: 457
- Args: `{"batch_size": 64, "cache_batch_size": 32, "clear_dead_locks": false, "coords_dir": null, "custom_list_of_wsis": null, "custom_mpp_keys": null, "dead_lock_max_age_hours": 24.0, "device": "cuda:0", "dump_patches": false, "dump_patches_format": "png", "dump_patches_jpeg_quality": 90, "dump_patches_max": 0, "feat_batch_size": null, "gpu": 0, "job_dir": "/path/to/scratch/sage_outputs/wsi/trident", "mag": 20.0, "max_workers": null, "min_tissue_proportion": 0.0, "overlap": 0, "patch_encoder": "conch_v15", "patch_encoder_ckpt_path": null, "patch_encoder_img_size": null, "patch_size": 512, "reader_type": null, "remove_artifacts": false, "remove_holes": false, "remove_penmarks": false, "search_nested": false, "seg_batch_size": null, "seg_conf_thresh": 0.5, "segmenter": "hest", "skip_errors": false, "slide_encoder": null, "task": "coords", "wsi_cache": null, "wsi_dir": "/path/to/scratch/TCGA-BLCA/svs", "wsi_ext": null}`
- coords: completed: 242, completed (geojson_not_found): 214, completed (locked): 1
- segmentation: completed: 454, completed (locked): 2, running: 1
