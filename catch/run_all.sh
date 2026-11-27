#!/bin/zsh
# CE6 ATLAS/CATCH search, one fo fit per apparition (2026 Jan - Nov). Run serially (CATCH politeness).
cd /Users/mickey/ciscluar/change6
C=(~/.venvs/astro313/bin/python /Users/mickey/solarsystem/ATALS-data/catch.py)
for spec in A2_jan:apparition_2.txt A3_feb:apparition_3.txt A4_mar:app4_feb27_mar05.txt A6_apr:apparition_6.txt \
            A7_may:apparition_7.txt A8_jul:apparition_8.txt A9_aug:apparition_9.txt A10_oct:apparition_10.txt A11_nov:apparition_11.txt; do
  n=${spec%%:*}; f=${spec#*:}
  echo "######## $n ($f)  $(date -u +%FT%T)"
  $C track --name CE6_$n --obs obs/$f --days-before 20 --days-after 20 --k-sigma 4 --max-sigma 100 \
     --out catch/$n --cutouts --only-in-frame
  echo "exit $?"
done
