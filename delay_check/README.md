# Verification of the 272-dispatcher comparison and end-to-end examples

Run Python 3.11 with assertions enabled, NumPy for batches.py, from this directory:

    python independent.py > independent.log
    python delay.py > delay.log
    python batches.py

The primary 272 result is the final line of more from ../placement_check. To reproduce it use extra.py in that directory. independent.py calls a different implementation of the row converse. It reduces the population ratio to 3/16 and multiplies back by 17. It forms exact binomial masses by signed sender counts, packs homogeneous coefficients, and solves the aggregate type constraint by all supporting slopes. Reversal of all score signs leaves the bound invariant (reverse table signs); only one representative is required. In degree 30 the absolute final packed coefficient is bounded by 1024 * 2^30 * 448^30 * 10^10 < 2^351. Normalized magnitudes follow from probability factors at most one, absolute means at most one and centered signed score at most 14. Intermediate arithmetic uses unbounded integers. Use certify.py as imported; packing width is specific to these parameters.

delay.py verifies the regular competitor, 9 block parity laws, and 54 synthetic time configurations by rational arithmetic, with decimal columns for display. The odd probability uses the AM-GM lower estimate. The first two delay columns use separate bounds across ratios; gap and percentage use the same workload on both sides. Negative gap bounds are inconclusive. Common overhead 5 ms, slot length 1024 bits inclusive of all overhead. Serial and parallel reserve the complete schedules. Free variants relax the competitor communication delay to zero. Multicast is a single serial publication per source. Pruned counts only prior-to-later subscriptions in each block.

batches.py compares the attained block policy with zero-communication prior balancing in nine paired experiments (200,000 epochs per row). The mean is per arriving request; the SE uses the ratio-of-means influence function over independent epochs. Times include service and common overhead. There is no device or packet trace. All durations are scenario inputs. Logs are records, not scripts.
