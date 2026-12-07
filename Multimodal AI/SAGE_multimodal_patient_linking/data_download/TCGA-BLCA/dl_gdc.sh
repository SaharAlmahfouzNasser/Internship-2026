#!/bin/bash
id=$1; name=$2; dir=$3
mkdir -p "$dir"; out="$dir/$name"
[ -f "$out" ] && exit 0
for i in 1 2 3 4 5 6; do
  curl -sS -L -C - -o "$out.part" "https://api.gdc.cancer.gov/data/$id" && mv "$out.part" "$out" && exit 0
  sleep 10
done
echo "FAILED: $name" >&2
