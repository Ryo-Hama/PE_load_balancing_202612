# Independent placement check and doubled-budget experiments

Run with CPython 3.11 and NumPy, assertions enabled. Start in this directory.
The commands below overwrite generated records in a working copy.

    python exhaustive.py > all.log
    python alternative.py > alt.log
    python extra.py > more
    python cross.py > repeat
    python verify.py > verify.log
    python run.py > res
    python stress.py > cells
    python results.py

The constants in scan.log are heuristic inputs from scan.py (optional, SciPy). Never treat scan.log as a certificate. The final rational checks do not assume optimal multipliers. The original v10 verifier and proofs supply the projection bound. lower.py generalizes it to a variable probability interval. certify.py is a separate packed polynomial implementation for the selected checks; its degree is at most 22 here, denominator at most 5376 and 480 bits suffice per digit (normalized magnitudes below 1024, scaling at most 2^22 * 5376^22 * 10^10). Only use as imported by run.py and cross.py.

In res, more, repeat (except original lines), cells, columns are N, M, d, base, den, number of cells, high and low weights scaled by 100000, conservative upper ms, lower ms, difference, exact lower bound on S. High probability is M/N times [base/den,(base+cells)/den], low probability balances the mean. The comparison has cap 2d and no pair observing two common inputs, counting self. Arbitrary placements of N/2 high sources known offline. One simultaneous exchange, 100 ms per job. Upper bound uses an even number of blocks with J <= blocks/4. For equal block sizes sort by increasing high count and alternate signs. At N=96 use 16 blocks of five and four of four. Sort within each size separately, alternate with opposite starting signs between sizes. The two alternating sums of nonnegative parity products each lie in [0,max product], so their difference squared cannot exceed the sum of all squared products. No probability ratio knowledge is needed. For the old ratio range [2.5,3], results.py substitutes tighter upper bounds from alt.log when available.

exhaustive.py enumerates 43814 pairs of histograms covering C(96,48) assignments, weights included, for the previous sorted policy. alternative.py uses 19 blocks of five and one singleton. Assign + to the singleton; sort the 19 by increasing high count, assign minus to the first, then alternate minus and plus on the remaining 18. Both evaluate exact homogeneous coefficients on [2.5,3] via odd-count recursion. Degree ten coefficients bounded by 400 * binom(10,k) * 1344^10 fit in a radix of 2^180. Entries of the second-moment polynomial are nonnegative since they average squares over independent bit draws with affine endpoint probabilities. The odd correction is minimized at ratio 2.5. verify.py separately uses direct parity products and integer interpolation to check all 2330 alternative histograms, checks the original counterexample at ratio three and tests nonempty regular competitor families. For the three cyclic graphs in verify.log, send to all nonzero offsets.

The exact bounds for N=96 M=20 ratio [1,11/9] and N=192 M=40 ratio [2.5,3] are independently matched between more and repeat. The N=272 row uses lower.py alone. The 25 rows in cells are a separate sensitivity check, not combined with the main bounds. Negative gaps are inconclusive. No end-to-end latency or measured workloads are claimed.
