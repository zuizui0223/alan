base=https://jeodpp.jrc.ec.europa.eu/ftp/jrc-opendata/LUCAS/LUCAS_harmonised
for y in 2009 2012 2015 2018; do curl -fLsS --retry 2 "$base/1_table/lucas_harmo_uf_$y.zip" -o raw/L$y.zip & done
for f in C3_legends.xls lucas_harmo_record_descriptor.xls LUCAS2018-C1-Instructions.pdf; do curl -fLsS --retry 2 "$base/3_supporting/$f" -o $f & done
wait
