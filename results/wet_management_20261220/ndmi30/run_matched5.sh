#!/bin/bash
set -euo pipefail
# Public archive selection independent of site positions; sequential processing per worker.
for y in 2001 2003 2004 2005 2017 2018 2020 2021; do
 for m in 05 07; do printf '%s %s\n' "$y" "$m"; done
done | xargs -n2 -P3 bash -c '
 set -euo pipefail; y=$0; m=$1
 f="ndmi30/ndwi.gao_${y}_${m}.npz"; [ -f "$f" ] && exit 0
 archive="ndmi30/public_${y}_${m}.zip"
 [ -f "$archive" ] || python ndmi30/public_native.py "$y" "$m" "$archive"
 python ndmi30/offline_extract.py "$archive"; rm "$archive"
'
