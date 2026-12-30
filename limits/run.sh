#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 audit.py
python3 robust.py
for file in bound sample refine; do
 g++ -std=c++17 -O3 "$file.cpp" -o "$file"
done
./bound
python3 ../bias/replay.py > population
./sample <population
./refine <population
python3 stats.py
python3 check.py
