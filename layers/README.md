# Layer and slab experiments

[Periodic winding](Winding/README.md) and [antiperiodic joining](Twist/README.md) measure partition ratios without diagonalizing the full transfer. [Rank bounds](RankNote.md) show how much those measurements constrain a finite matrix approximation. The [signed graph calculation](seam.py) directly sums spin weights for [the double-cover inequality](../theory/Seam.md).

The original finite-width calculations use double precision. The [slow eigenfunction](Phi.md) and [entropy calculation](../theory/Budget.md) additionally use integer enclosures. The input $K=0.221654626$ is held fixed at $h=0$. Run from this directory. The programs use the transfer implementation in the adjacent pressure directory.

```sh
export OPENBLAS_NUM_THREADS=1
python slab.py > slab.txt
python layer.py
python variational.py
python columns.py
python greedy.py
```

| Program | Matrix or vector being studied | Output |
|---|---|---|
| slab.py | Complete propagation spectrum at widths 3 and 4 via symmetry sectors | [slab.txt](slab.txt) |
| layer.py | Singular values of the unit Perron vector split inside the layer | [layer.csv](layer.csv) |
| variational.py | Pressure lost by truncating this known vector in three site orders | [variational.csv](variational.csv) |
| columns.py | Trial vectors $T^q e_s$ for every boundary orbit and $T^q d$ | [columns.csv](columns.csv) |
| greedy.py | Sequential boundary selection using finite transfers, followed by an equal-cap comparison | [greedy.csv](greedy.csv) |

The pressure loss is the logarithm of the Perron eigenvalue divided by the trial Rayleigh quotient, all divided by the number of spins in a layer. It refers to the infinite cylinder of the specified width. In greedy.csv the pinned trial at depth $q$ and the free trial at depth $q-1$ both have virtual dimension at most $2^q$. In columns.csv the two trials instead use equal depth. The bit strings in both files are fixed-width binary labels, with the low bit at the first lattice site. Keep leading zeroes when importing.

The choice in greedy.py uses only two candidate values per spin. Floating point rounding can select different tied branches. The calculation still acts on a complete layer, so memory grows exponentially with the transverse area. The theory describes the representability of the result in two dimensions. See [free slabs](../theory/Free.md) and [boundary selection](../theory/Spatial.md).

## From a spectrum to a positive layer law

[Power5.md](Power5.md) gives the [full spectra through side four](spectrum.csv), a rotated-section calculation and the leading modes plus residual trace on side five. The original `slab.py` output uses the same sector solver now extended to rectangles. [The theory](../theory/Spectrum.md) states which estimates are uniform in size. Throughout the experiments the decimal coupling is held fixed.

Run the two additional calculations below with NumPy 2 and SciPy. The first computes every entry of the transfer on a $3\times3$ sheet and its powers. The second uses the full two-layer probability law for the same cylinder.

```sh
OPENBLAS_NUM_THREADS=2 python quadrature.py
OPENBLAS_NUM_THREADS=2 python crossover.py
```

[Cosine rotations](rotation.csv) retain the Euclidean optimum. See [Positive.md](../theory/Positive.md). [Moment matching](bridge.csv) keeps real middle configurations with [positive weights](bridge_nodes.csv). To select a basic solution of the moment equations we minimize the weighted squared norm of the next twelve eigenfunctions. The spectral basis and selected nodes can vary under rotations in degenerate spaces. The error calculation includes all $512^2$ endpoint pairs.

For example at separation six the seven-mode moment equations give 28 nodes. The largest relative error is $0.5814\%$. Equal weights on exactly those nodes give $5.5743\%$. The ordinary 28-mode spectral truncation gives $3.45\times10^{-8}$ relative error. This construction illustrates [positive quadrature](../theory/Relative.md) with physical middle configurations. The ordinary truncation is much more accurate here. [Periodic sampling and orbit reduction](../theory/PeriodicSample.md) remove the need to input the Perron vector and the transfer eigenfunctions.

## Field dependence of the sharp rank coefficient

[Phi.md](Phi.md) describes the monotone eigenfunction and the separate integer enclosure of its maximum at three widths. [Budget.md](../theory/Budget.md) derives the coefficient for vanishing error and the projection formula for general rates. Run the following in this directory to reproduce [the parity computations](phi.csv) and [the interval inequalities](entropy.txt).

```sh
g++ -O3 -std=c++20 -march=native -fopenmp phi.cpp -o phi
OMP_NUM_THREADS=2 python phi.py
OPENBLAS_NUM_THREADS=1 python entropy.py
```

Run `python erase.py` with the existing crossover.csv to compare [translation and spin-flip orbits](erase.csv). [Orientation.md](../theory/Orientation.md) derives both bounds and treats shared random flips.

## Independent copies of a weakly correlated pair

[Common.md](../theory/Common.md) predicts a limiting error $2\Phi_{\rm N}(\sqrt v/2)-1$ for the best fixed rank in total variation when $v=k[\operatorname{tr}(T/\lambda_1)^{2s}-1]$ tends to a positive constant. [crossover.csv](crossover.csv) evaluates the error of the independent distribution, which attains the limit in the proof. The computation does not optimize over all rank-constrained tables.

| Separation $s$ | Copies $k$ | $v$ | TV from independence | Normal prediction at this $v$ |
|---:|---:|---:|---:|---:|
| 3 | 15 | 1.005108 | 0.393130 | 0.383823 |
| 4 | 37 | 1.002733 | 0.387265 | 0.383406 |
| 6 | 224 | 0.998933 | 0.383383 | 0.382737 |
| 8 | 1,362 | 0.999755 | 0.382989 | 0.382882 |
| 10 | 8,277 | 1.000042 | 0.382950 | 0.382932 |
| 12 | 50,284 | 1.000010 | 0.382930 | 0.382927 |

The varying $k$ compensates for exponential loss of correlation. The calculation retains all eigenmodes. For one layer pair draw from $\pi\otimes\pi$ and take $X=\log[J_s/(\pi\otimes\pi)]$. Compute the expectation of $(1-\exp(\sum_{i=1}^k X_i))_+$ by convolving the distribution of $X$ with itself $k$ times using a Fourier transform.

**Numerical resolution.** Split each log-likelihood atom between adjacent grid nodes of mesh $h$ preserving its mean. Conditional on the unrounded observations, the sum of rounding errors $D$ has mean zero, variance at most $kh^2/4$ and tail probability at most $2e^{-2u^2/(kh^2)}$ at distance $u$. The payoff has a derivative jump of size one at zero, and second derivative bounded in magnitude by one elsewhere. The expected Taylor remainder away from this jump costs at most $kh^2/8$. The extra cost at a crossing is bounded by $|D|$. For $|D|\le a=3h\sqrt{k}$ a crossing leaves the rounded result within $a$ of zero. Use $a$ times the grid mass in this band including rounded-out endpoints. For larger $|D|$ integrate the tail to bound the remaining cost by $2(a+kh^2/(4a))e^{-2a^2/(kh^2)}$. The grid is periodic with period 64. Bound any wrap by the two exponential Markov estimates at arguments $1,-1$ using the rounded one-copy distribution. The column `grid_wrap_bound` sums these terms, excluding floating-point error in the spectrum and FFT. At the last row shown it is $7.58\times10^{-5}$ rounded up, larger than the reported difference from the normal prediction.

