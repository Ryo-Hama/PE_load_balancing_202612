#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -c 'import random;r=random.Random(718);[print(*r.sample(range(96),16)) for _ in range(20000)]' > samples
g++ -O3 -std=c++17 independent.cpp -o recheck
./recheck <samples
python3 verify.py
