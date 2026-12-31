# Reversing distance-two reports under two demand levels

Run from hetero beside the directory direction (only interval.csv and point.csv required from there). Python 3.11+, NumPy, assertions enabled.

    python proof.py
    python low.py
    python independent.py
    python extra.py

proof.py produces twolevel.csv. The first three output numbers are upper, lower and guaranteed difference in ms rounded outward to 0.001, followed by seven rational Bernstein coefficients for attainable J and seven lower bounds on the reverse variance coefficients. low.py covers 96/8, where both directions fail. independent.py reproduces the earlier homogeneous bounds including the periodic limit, then checks the two-level coefficients directly from the joint distribution, including independent copies for products of expectations. extra.py checks earlier point estimates and the low-load control. Expected console output is in checks.txt.
 
Each source observes its own bit. The forward map sends to offsets +1,+2, the reverse to +1,-2. The order of incoming table arguments is -1 then -2 or +2. ID bits from most to least significant correspond to 00,01,10,11; a set bit means +1. Complement by subtracting the ID from 15. H/L quarter positions are HLHL for X and HHLL for Y. First quarter of each class uses its base table sequence, second the complement, except that the first L uses the complement and the second L the base. Demand probabilities at z in [0,1] are M(20+z)/(14N), M(8-z)/(14N). Timing and workload parameters are synthetic.

For each coefficient, round variance and doubled covariance terms down on the 1e-10 grid separately. Sweep all N site-dependent transition layers four times, starting at zero for every history. Each pass gives a lower bound via the minimum final minus starting potential evaluated at the SAME history. The best of these four valid bounds is retained. This is not an assertion of convergence. Each cost magnitude before scaling is at most 14 by the independent-copy expansion (each doubled covariance coefficient is bounded by 4), and 4*272*14*1e10 fits in int64. Only presentation values use floating point.
