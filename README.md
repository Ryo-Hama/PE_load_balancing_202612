# Who Should Share Information with Whom? Performance Limits of Distributed Load Balancing under Incomplete Observation

Reproduction materials by Ryo Hamamoto for manuscript revision 16 (software version 16.0.0).

Revision 16 retains the [revision 15 numerical snapshot](https://github.com/Ryo-Hama/PE_load_balancing_202612/tree/63d4c1f8ee3ec42221d3398cdf72f8c546c2b427). The program names `review15.py` and `fig15.py` are intentional. The editorial changes do not alter any input, routing policy or result.

## Scope

All demand is synthetic. Each dispatcher sees its own bit, exchanges reports once and sends an active job to one of two equal servers. The response comparisons depend on the stated scheduling assumptions. A negative certified difference is inconclusive.

## Quick checks

Use a disposable checkout with Python 3.11, NumPy, Matplotlib and enabled assertions. No network or external data is required. Several historical scripts overwrite results. Run from the repository root, allowing longer for the exhaustive certificates.

    python review15.py
    (cd hetero && python proof.py && python low.py && python independent.py && python extra.py)

Compare with review15.txt and hetero/checks.txt. Keep direction/point.csv and direction/interval.csv next to the hetero directory under direction/. They are inputs for the additional homogeneous checks. The table for unequal demand uses hetero/twolevel.csv. Its bounds are rounded outwards.

## Manuscript map

- Figure 1 and Appendix A use the offset lists in the paper. Figure 2 shows the offsets +1,+2 or +1,-2 from hetero/README.md. Neither drawing is a measured topology.
- Theorem 2, Table 1 and Appendix E use the four hetero commands above. proof.py gives the two-level certificate, low.py the lighter workload. independent.py and extra.py implement the checks. The 11 ms comparison covers two specified plans.
- Theorems 1, 3 and 4, Tables 2, 3 and 5, Figures 3 and 4 and Appendices B to D use the v10 calculations. Run the following from the root.

      (cd v10/primary && python replicate.py && python certify.py && python summary.py && python extra.py && python large.py)
      (cd v10/check && python lower.py && python four.py && python other.py && python pairs.py)
      (cd v10 && python trace.py && python arbitrary.py && python plots.py)

  Compare both summary.csv files. Figure 3 uses better_ms, equal to block_ms for the plotted rows. Historical plot numbering and legends predate the added direction diagram. For the current Figure 3, run `mkdir -p v15 && python fig15.py` from the root. The output is `v15/f2.pdf`. For the additional exact d=4 check run review15.py, which compares the two implementations as rational numbers before rounding. It uses the pure functions in v10/check/other.py without executing the historical driver.
- Section 6 placement checks and the larger comparison in Section 8 use the following files.

      (cd placement_check && python exhaustive.py > all.log && python alternative.py > alt.log && python extra.py > more && python cross.py > repeat && python verify.py > verify.log)
      (cd placement_check && python run.py > res && python stress.py > cells && python results.py)
      (cd delay_check && python independent.py > independent.log && python delay.py > delay.log)

  more contains additional doubled-budget certificates including N=272. repeat holds independent cross-checks, res the selected sweep and cells the sensitivity cases. See placement_check/README.md for the column schema. The 272 check is in delay_check/independent.py.
- Table 4 and Figure 5 use the slot costs and bounds in delay_check/delay.py. review15.py adds the comparison with a coordinator, the 606 exact ring versus static expectations and independent per-delivery erasures. The first four columns of its timing output are Mbit/s, service ms, reserved slots and lower incremental delay in ms. The last two are the ring upper and coordinator incremental delays in ms. The six rows repeat in Table 4 order. The earlier delay_check/batches.py is an optional Monte Carlo check only.

The matched/ and verification/ folders contain earlier equal-budget examples. They are historical material. Scripts and data only are maintained here.

## Citation and reuse

Use [CITATION.cff](CITATION.cff) for software metadata. Cite the version-specific DOI of the archived release when available, or identify the exact commit used. The citation describes the reproduction package, not the journal article.

> Ryo Hamamoto (2026). Who Should Share Information with Whom? Performance Limits of Distributed Load Balancing under Incomplete Observation — Reproduction code and data. Version 16.0.0. [GitHub](https://github.com/Ryo-Hama/PE_load_balancing_202612).

Copyright © 2026 Ryo Hamamoto. Licensing is by material.

| Material | License |
|---|---|
| Original source code, verification programs, build scripts and plotting scripts | [MIT License](LICENSE) |
| Numerical inputs, generated tables and figures, certificates, logs and saved outputs | [CC BY 4.0](LICENSE-DATA.md) |
| Documentation, including README files and reproduction instructions | [CC BY 4.0](LICENSE-DATA.md) |

The files `placement_check/more`, `res`, `repeat` and `cells` are numerical records. These terms also cover the corresponding original materials from the linked numerical snapshot. Third-party materials retain their own terms. See [LICENSE-DATA.md](LICENSE-DATA.md) for attribution details.
