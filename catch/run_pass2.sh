#!/bin/zsh
# Pass 2: re-search from fits extended with the new ATLAS astrometry (serial; CATCH politeness)
cd /Users/mickey/ciscluar/change6
C=(~/.venvs/astro313/bin/python /Users/mickey/solarsystem/ATALS-data/catch.py)
for spec in P2_feb:feb_ext.txt P2_mar:mar_ext.txt; do
  n=${spec%%:*}; f=${spec#*:}
  echo "######## $n ($f)  $(date -u +%FT%T)"
  $C track --name CE6_$n --obs obs/$f --days-before 15 --days-after 15 --k-sigma 4 --max-sigma 100 \
     --out catch/$n --cutouts --only-in-frame --ref-obs obs/apparition_3.txt obs/app4_feb27_mar05.txt
  echo "exit $?"
done
