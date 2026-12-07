# CPTAC-LUAD tissue slide images from TCIA (package 1095, the current 431.5 GB / 1,137-slide version, CC BY 4.0)
export GEM_HOME=/path/to/scratch/conda_envs/aspera/share/rubygems GEM_PATH=/path/to/scratch/conda_envs/aspera/share/rubygems PATH=/path/to/scratch/conda_envs/aspera/share/rubygems/bin:/path/to/scratch/conda_envs/aspera/bin:$PATH
URL="https://faspex.cancerimagingarchive.net/aspera/faspex?context=eyJyZXNvdXJjZSI6InBhY2thZ2VzIiwidHlwZSI6ImV4dGVybmFsX2Rvd25sb2FkX3BhY2thZ2UiLCJpZCI6IjEwOTUiLCJwYXNzY29kZSI6ImZkNDdkZGNmMGZiZTQyNWFlYWFhYmFiNzBjMTAxNzkzODcyZjcxODMiLCJwYWNrYWdlX2lkIjoiMTA5NSIsImVtYWlsIjoiaGVscEBjYW5jZXJpbWFnaW5nYXJjaGl2ZS5uZXQifQ=="
ascli faspex5 packages receive --url="$URL" --to-folder=/path/to/scratch/CPTAC-LUAD/slides --progress-bar=no
