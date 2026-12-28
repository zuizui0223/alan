#!/usr/bin/env bash
set -euo pipefail
# Working root: extracted alan_UK_BE_seasonal.zip and roster.csv.
# Run archived raw_rebuild.sh's coordinate-recovery prefix through locate.py UK
# before this script, unless verified private coordinate tables already exist.
mkdir -p ctx/raw
cd ctx
while IFS=$'\t' read -r k url; do
 curl -fsSL --retry 3 "$url" -o "raw/$k.csv"
done < source_urls.tsv
for tile in 000E 010W; do
 for year in 2000 2020; do
   curl -fsSL --retry 3 "https://storage.googleapis.com/earthenginepartners-hansen/GLCLU2000-2020/v2/$year/60N_$tile.tif" -o "raw/${tile}_$year.tif"
 done
done
sha256sum -c source_checksums.sha256
python grazing.py BE UK
python fragment.py BE
python fragment.py UK
cd ..
OPENBLAS_NUM_THREADS=1 python full/fit.py
OPENBLAS_NUM_THREADS=1 python full/replay.py
