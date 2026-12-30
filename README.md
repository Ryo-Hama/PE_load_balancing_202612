# Distributed load balancing under incomplete observation

Research materials for the comparison of two strongly connected information graphs with identical per-controller message budgets.

- `matched/` contains the original regular-graph certificates and input edge lists.
- `verification/` contains an independent check and experiments with scheduled demand. Read the notes there for assumptions and limits.

The primary loss is the expected squared difference between two server loads. A certified improvement in this metric is not a percentage reduction in total waiting time. All inputs are synthetic.

Run from each subdirectory with assertions enabled. The scripts overwrite their own result tables. No external data or network access is needed.
