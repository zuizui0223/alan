#!/bin/bash
set -euo pipefail
for item in "2000 05" "2022 05" "2000 07" "2022 07" "2000 03" "2022 03"; do
  read -r y m <<< "$item"
  f="ndmi30/ndwi.gao_${y}_${m}.npz"
  [ -f "$f" ] && continue
  archive="ndmi30/public_${y}_${m}.zip"
  [ -f "$archive" ] || python ndmi30/public_native.py "$y" "$m" "$archive"
  python ndmi30/offline_extract.py "$archive"
  rm "$archive"
done
