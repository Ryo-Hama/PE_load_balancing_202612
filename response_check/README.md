# Communication-inclusive benchmark — fixed synchronized dispatch

Run in this directory with Python 3.11+ and NumPy (no network). Assertions must be enabled.

    python cycles.py
    python rounds.py

cycles.py imports compare.py (regenerates placements, response, differences, window). It also produces cycles and capacity. rounds.py generates rounds and guard. CSV output is overwritten. Numerical inputs are synthetic. Decimal CSV fields are rounded, not interval certificates. All service and communication times are ms except columns ending in us. Input ratios are high/low arrival probabilities. Use the printed fractions/expressions in the code for strict tests.

- placements: 36 workloads, service 100 ms; common100 includes 5 ms of fixed overhead. serial_minus_static100 uses the full directed ring serial schedule at 100 Mbps. The first nine rows regenerate the random placements of delay_check/batches.py by PCG64 skip-ahead. Local routing uses alternating signs after sorting blocks by odd probability. Blocks start at multiples of 8 for 272 and 5 for 40. For 96 use four quarters each with lengths 5,5,5,5,4. The 40/96 cases are placement-aware checks and not fixed-table comparisons. J is checked by both convolution and moments. 
- response: 324 cases. Fixed nonblocking full-duplex parallel ports, 1024 line bits per slot, common service release per policy. No additional processing cost. central_review uses 2N-1 slots, central_embedded uses 2(N-1), central_bitmap uses N slots including one multicast reply that must fit a slot. all_direct uses N-1, two_halves uses ceil(N/2)-1, prefix and all_multiround are binary doubling schedules with 1 bit parity or packed bits respectively, assuming a packet fits. Prefix here is a reference schedule; see rounds for optimized schedules. No combined data/control delivery. Static has zero cost. 
- differences: comparator minus local. Positive means faster local response. Per-extra-input costs (microseconds) are signed crossover points when costs are additive on the critical path; negative thresholds imply no added cost is required. Barrier column applies only to binary prefix.
- window: feasibility under reporting deadlines for 272. The added barrier cost applies to each dependent transition. Static is always available.
- rounds: minimum total integer slots for a given number of positive synchronous rounds to achieve perfect balancing, with predetermined one-port deliveries, no relay within rounds, local outputs and fixed packet times. Construct by two opposite half-prefix scans using the listed radices. Tested against DP and predecessor sets. 
- guard: comparison of that optimized schedule against the seven-report block policy over the continuous 272-source workload range. The exact_ms column is communication time for zero excess; local bounds include excess but omit common terms. Extra barrier time is charged only between rounds. 
- cycles: 2430 feasible local cases. At cycle boundaries all nodes read their buffers. Each cycle can carry floor(period/slot) unaggregated one-port messages per direction, computed at its start. No additional per-round cost. min_exact_cycles allows aggregation between cycles. Static dispatch incurs no cycle wait. margin is min(static, exact) minus local. capacity gives selected slot caps for 272. No optimization of policies tolerating nonzero excess is claimed.

Changing relay, topology, service, release or signaling assumptions can change the conclusions. No cycle setting represents measured hardware performance.
