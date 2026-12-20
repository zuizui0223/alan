mkdir -p raw
for t in 000E 010W; do for y in 2000 2020 2010 2005 2015; do echo $t $y;done;done | xargs -P 4 -n 2 bash -c 'f=raw/$0_$1.tif; test -s $f || (curl -fsSL --retry 3 https://storage.googleapis.com/earthenginepartners-hansen/GLCLU2000-2020/v2/$1/60N_$0.tif -o $f.tmp && mv $f.tmp $f)'
