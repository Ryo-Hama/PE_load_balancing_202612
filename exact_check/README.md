# Independent checks for exact two-server balancing

Python 3.11+ with assertions on. Run from exact_check beside response_check (or a copy named response13). Only replay needs NumPy. The archived Python programs are not imported. Synthetic inputs only.

    python graphs.py
    python rounds_check.py
    python replay.py

* graphs.csv: counts of labeled directed simple graphs, enumerated once per permutation orbit. Each nonempty input constrains the truth-table cells of active agents to a balanced split. A global sign convention removes only the server swap. Forget unused cells, memoize subproblems. No degree, pair or color pruning. Last column counts failures passing the two-set cover test (sets include self). K counts pairs of closed input sets sharing at least two indices.
* equal.csv: strongly connected directed circulants on 2m vertices. Offsets 1 through m-1 for A, replace m-1 by m+1 for B. Both have equal indegrees/outdegrees and zero reciprocal links. A checks the two transitive half-orders, B fails the cover test. At six vertices also solve both by direct truth-table constraints.
* front.csv: enumerate every ordered composition of positive slot budgets up to and including the claimed optimum, checking all optimal orders over GF(2) (each bit of an integer represents an independent variable). No dynamic programming or balanced-factor assumption. Exhaust inputs for two schedules per N through 14. One fixed unicast per direction per slot, no within-round relay. Rounds must be nonempty in the CSV.
* audit.csv: compare archived output columns against independent rational calculations. Compute parity via products, second moments via pair terms, not convolution. Shuffle needs the original PCG64 stream, consuming draws explicitly and discarding the spare half-word at old advance boundaries. Decimal tolerance 5.01e-11, actual max 5e-11. Scenario keys are inputs. Not an audit of equipment measurements or arbitrary adaptive schedules.
