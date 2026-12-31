# Reproduction of the overlap and delay bounds

Python and data only. Synthetic independent arrivals.

Use Python 3.11 with assertions enabled, NumPy and Matplotlib. Installation of the Liberation Serif font gives the intended plot labels. Stored multipliers are inputs, so a numerical optimizer is unnecessary. Run in a disposable copy because the scripts regenerate result files.

    (cd primary && python replicate.py && python certify.py && python summary.py && python extra.py && python large.py)
    (cd check && python lower.py && python four.py && python other.py && python pairs.py)
    python trace.py
    python arbitrary.py
    python plots.py

The check directory is self-contained. Its expected data are snapshots, not symlinks to primary. Compare primary/summary.csv with check/summary.csv. The independent checks use rational arithmetic for the main certificate. The d=4 sliding window comparison uses the stored display value. The pre-existing d=4 orbit verifier is reused.   The historical scripts contain extra calculations outside the manuscript. In particular a negative gap in check/double.csv does not establish a reversed ranking.

trace.py gives the two cell minima for Appendix B. arbitrary.py checks Proposition 2 with rational inequalities and an additional dynamic program at three ratios. The continuous interval follows from the analytic proof, not from the three samples. Figure 3 uses conservative constants rounded outward. 

