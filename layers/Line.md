# Which real-field fluctuation tracks the first zero of a magnetic line?

At $K=0.221654626$ sample the nearest-neighbour zero-field model on an $L^3$ periodic cube. Let $X_n$ be the sum over a consecutive segment of $n$ spins in an axial line. We estimate the first positive zero $a$ of $E\cos(yX_n)$ directly from the histogram. The complex field is on the segment alone. No slices are decoupled. $n=L$ makes a winding loop, and $n<L$ leaves a gap. The [full-space calculation](../theory/Line.md) predicts that for an embedded interval it is the covariance across a cut that removes the local variance background.

For even $n$ write $V_n=E X_n^2$, $W_n=V_n/2-V_{n/2}$, the covariance of the two halves. Compare with the fluctuation of the whole cube $s=\sqrt{E M^2}/L^2$, $M=\sum_{\rm cube}\sigma$, and with the fourth connected moment of the segment. The last choice uses higher-order information. These observables were computed on the same configurations.

## Results

Relative change of the dimensionless products from $L=16$ to $96$ at each fixed aspect ratio. Entries are percentages with one sampling standard error propagated from independent sizes.

| $n/L$ | $a\sqrt{V_n}$ | $a\sqrt{W_n}$ | $a s$ | $a(-\kappa_4/12)^{1/4}$ |
|---|---:|---:|---:|---:|
| 1 | 20.12 ± 1.24 | 4.30 ± 0.22 | 4.05 ± 0.46 | 0.95 ± 0.25 |
| 1/2 | 27.15 ± 0.75 | 5.86 ± 0.35 | 5.37 ± 1.19 | 2.98 ± 0.19 |
| 1/4 | 30.57 ± 0.36 | 6.40 ± 0.21 | 3.68 ± 1.66 | 4.67 ± 0.11 |

The cross covariance substantially reduces drift compared with the total line variance. There is residual drift, and the full-volume fluctuation is at least as competitive in these comparisons. The fourth-order product is nearly constant on winding lines. For the exact zero set its fourth power equals $\sum_j(a/a_j)^4$, so it also measures the contribution of higher zeros. At $L=n=96$ it is $1.0476\pm0.0026$ before taking that fourth power. The sixth-order ratio $a\sqrt{\kappa_6/(-20\kappa_4)}$ is $0.9308\pm0.0029$. The two combinations must lie on opposite sides of one for exact moments. Values computed from empirical moments have sampling error.

**Same 24 spins, varying host width.** The estimated first angles are $0.23879\pm0.00085$ at $L=24$, $0.27869\pm0.00102$ at $L=48$, and $0.29430\pm0.00128$ at $L=96$ (use [line.csv](line.csv) for unrounded errors). The first and last differ by about 23%. Closing the line and changing the host size change the observable. Fixed-aspect measurements cannot determine the full-space amplitude or verify the joint infinite-volume limit. The coupling is a numerical working value and the comparison is exploratory.

## Calculation

Run `bash line_runs.sh /tmp/ising-lines` from this directory, or `python line.py` to recalculate the table from [line_chains.csv](line_chains.csv). The first command builds [line.cpp](line.cpp) with C++17 and uses up to seven parallel jobs by default. Set `JOBS` to control concurrency. [line.py](line.py) uses NumPy and SciPy. The stored file has one row per independent run and segment length, with absolute spin sums in even bins. The full-volume moments and update counts repeat for different lengths from the same run. The summary includes $2P_n(1/s)-P_n(\sqrt2/s)$ with $P_n(t)=\log E e^{tX_n}$. Blank entries indicate an unavailable half-length measurement.

There are twelve independent runs per side and 374,400 recorded configurations across all sides. Each starts all plus and discards 1,000 Wolff clusters. A fixed number of cluster flips separates observations. The single-cluster inclusion probability is $1-e^{-2K}$. Each full-line sample includes all $3L^2$ oriented-axis positions. For shorter segments use disjoint aligned partitions along the first axis with a rotating origin. An observation costs $O(L^3)$ for the short segments, plus the sizes of the flipped clusters. Storage is $O(L^3)$ per process. The time series of each run is combined before computing uncertainty. A delete-one-run jackknife recomputes the zero and each product together, preserving correlations with the moments and between the two segment lengths. It estimates run-to-run variability and does not bound equilibration bias.

For the empirical first zero we find the first nonpositive sample of the cosine transform on a grid of spacing $\pi/(64n)$ and refine the preceding bracket with Brent's method. On the first grid interval every nonconstant cosine decreases. At every subsequent positive grid node through the bracket the negative slope exceeds half a grid step times $V_n$. Since the absolute second derivative is at most $V_n$, the empirical transform decreases all the way to the bracket. This holds for all full and leave-one-out histograms in floating point. Sampling fluctuations can still move the measured zero. The smallest segment $n=2$ gives an explicit check, $E\cos(yX_2)=\cos^2 y-g(1)\sin^2 y$ with $g(1)$ the finite-box pair. The root is $\arctan(1/\sqrt{g(1)})$. At $L=16$ the pair formula and bracket give $1.040275167$ to the displayed precision. No power-law exponent is fitted to the finite-size data.
