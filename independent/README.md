# Independent checks for the fixed-mean comparison

Use the repository at revision 06b24b3 or the unchanged matched, bias and limits inputs from that revision. From this directory run
```
sh redo.sh
```
Use CPython 3.11 or later and g++ with C++17 and 128-bit integers, with assertions enabled. The fast replay with the included independent integer records is `python3 verify.py`. No network access needed. The full run rebuilds ind3.csv using exhaustive truth tables and row dominance on a multiplier box, without linking the earlier checker. Independent code shares the mathematical lemmas, witness tables, placement IDs, rounding convention and candidate multipliers with the original work. Original policy search is not rerun. The largest sample comparison is of the minimum and its ID on each of 18 cells, after evaluating 20,000 placements per cell.

ind3.csv has columns id (40/96 for universal, 0 for sample, otherwise placement), j (cell), value (integer in 1e-15 units before interpolation), index (sample minimizer for ID 0). checked.csv subtracts the analytical correction and shows bounds in decimal form. A zero pass flag means unresolved. scaling.csv checks connectivity and the edge construction for seven sizes. The proof for all multiples of 40 is analytic. audit.log contains the test summary.
