#!/bin/sh
set -eu
g++ -O3 -std=c++17 independent.cpp -o ind
python replay.py >input
./ind <input >output
python compare.py >verification.txt
python extra.py >ext
./ind <ext >stats
python fixed.py >fixed
./ind <fixed >fixedstat
if [ "${1:-}" = search ]; then
  g++ -O3 -std=c++17 opt.cpp -o opt
  python gen.py | ./opt 1000 >policies
  awk '{printf "96 16 ";for(j=350;j<=425;j+=25){if(j>350)printf "96 16 ";printf "%d %d", j,39999+NR; for(i=3;i<=NF;i++)printf " %d",$i;print ""}}' ext | ./opt 1000 >extpol
  awk '{for(j=300;j<=425;j+=25){printf "%d %d %d %d",$1,$2,j,40017+NR;for(i=3;i<=NF;i++)printf " %d",$i;print "";if(j==350){printf "%d %d 360 %d",$1,$2,40017+NR;for(i=3;i<=NF;i++)printf " %d",$i;print ""}}}' fixed >fit
  ./opt 750 <fit >fixedpol
  awk '$1==96&&$3==350' fit | ./opt 12000 >boost
fi
python certify.py
