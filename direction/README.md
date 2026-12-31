# Notification directions, one simultaneous report exchange

Synthetic IID binary demands, two identical empty servers, service 100 ms. N labeled dispatchers with fixed reports and arbitrary local routing tables. Run in this folder beside exact_check. No external input beyond those earlier CSVs. Python 3.11+, NumPy, C++17, assertions enabled.

    g++ -std=c++17 -O3 old.cpp -o old
    ./old > counted.csv
    python schedule.py
    python verify.py
    python audit.py

old.cpp enumerates labeled graphs through N=5 with monotone propagation from feasible subgraphs. A variable is one local table entry. Partial signed sums constrain all scenarios. counted.csv has no header (N, feasible, minimum maximum incoming count, minimum deliveries, minimum K, infeasible passing cover). Also directly tests both N=6 graphs. schedule.py checks 129 optimal ordered slot vectors by factorization and mixed radix. audit.py compares previous graphs, equal and front CSVs and independently checks new numerical claims.

Dense A offsets 1 through m-1, dense B replaces m-1 by m+1 (m=N/2). Sparse A sends to +1,+2; sparse B to +1,-2. These are separate experiments. Each table ID is a four-bit sign vector in input order 00,01,10,11, most significant bit first, one means positive. Inputs at i are i-1 and i-2 (A) or i-1 and i+2 (B). Idle output zero. The fixed sparse A pattern for N divisible by eight is [0,3,6] + [2,2,6,6] repeated (N-8)/8 times + [6], followed by its sign complement. Repeat the middle block only.

point.csv: illustrative pointwise sparse bounds on optimal excess wait, gaps and total responses (ms), relative total saving lower bound (%), then dense gap upper bound. The total includes 5 ms common overhead and two slots of 1024 bits at 100 Mbit/s. Pattern choice can vary per point. interval.csv: endpoints in percent, pattern selected for each interval, downward-rounded gap, 7 Bernstein coefficients for a per-site variance lower bound on sparse B and 7 for total achievable variance on sparse A. Scale 60*100^6. Pattern IDs 0,1,2 as in candidates(). fixed.csv: use pattern 1 only throughout. N=0 denotes the infinite-size limit, not a zero-node system. Output decimals for presentation only.

Bound: variance on a periodic sequence equals the sum of diagonal and twice forward covariance terms (range two or three). A directed arc shifts the last k tables and appends one new table; its weight includes that new variance and the k covariances. Any length-N table assignment gives a closed walk. Lower bound each arc by a constant plus a telescoping potential difference, dropping the squared mean. verify.py uses Bernstein mixing and incoming relaxations. audit.py uses conditional moments, polynomial interpolation at seven integer arguments and outgoing relaxations. Both use exact integers for the certificates. Finite iteration cutoffs may weaken bounds but every accepted bound satisfies every arc inequality. Positive gap does not imply a particular response-time SLA in a deployed system.
