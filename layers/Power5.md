# Transfer spectra on periodic square layers

Fix the nearest-neighbour simple cubic model at zero field and the numerical coupling
$K=0.221654626$. No assumption about the exact critical coupling is used.
For a periodic sheet of $N=q^2$ sites let $b(s)$ count disagreeing in-plane bonds, each bond once. Take
$$
 T_{su}=d_s\, e^{K s\cdot u}\,d_u,\qquad d_s=e^{K(N-b(s))}.
$$
The one-spin kernel has eigenvalues $e^K\pm e^{-K}>0$, so $T$ is positive definite.
Define $S_n=\operatorname{tr}[(T/\lambda_1)^n]$ and $D_\varepsilon(n)$ as the least rank approximating $T^n$ to relative Frobenius error $\varepsilon$.
For a cubic torus $n=q$ we obtain

| q | gap $\log(\lambda_1/\lambda_2)$ | $\log S_q$ | $S_{2q}$ | $D_{0.1},D_{0.01},D_{0.001}$ |
|---|---:|---:|---:|---:|
| 3 | 0.45105968 | 0.26294625 | 1.06700718 | 2, 5, 11 |
| 4 | 0.32566912 | 0.26366309 | 1.07400137 | 2, 3, 12 |
| 5 | 0.25581149 | 0.263927 (estimated) | 1.07755678 (estimated) | 2, 2, 7 (statistical) |

A low rank at thickness $q$ does not give a fast way to construct its singular vectors or determine the infinite-volume critical theory. At $q=4$, the 1% rank falls from 3442 at thickness one to 3 at thickness four. The trace and the Frobenius tail also weight excitations differently. At $q=5$ the first two modes supply about 1.27830 of an estimated 1.30203 in $S_5$, leaving a 1.82% relative deficit despite a sub-1% Frobenius error.

## Full spectra and an independent moment

On the sheet, translations and global spin flip form a commuting group $G$ of order $2N$. For each character $\chi$, keep one representative $s$ per orbit $O_s$ on which the stabilizer lies in the kernel of $\chi$. Summing the two normalized orbit vectors against $T$, using simultaneous invariance, gives the block entry
$$
 \frac{\sqrt{|O_s|\,|O_u|}}{|G|}\sum_{g\in G}\chi(g)T_{s,gu}.
$$
Reflections and, on a square, axis exchange identify equal spectra. The multiplicities in sectors.csv restore all $2^N$ eigenvalues for each of $q=3,4$. For each power, spectrum.py accumulates squared eigenvalues from the smallest upwards, avoiding subtraction of close numbers. In traces.csv, the eigenvalue sums agree to relative error below $2\times 10^{-15}$ with the direct expressions
$$
 \operatorname{tr}T=e^{KN}\sum_s d_s^2,\qquad
 \operatorname{tr}T^2=(d^2)^\top W(2K)^{\otimes N} d^2,\quad W(x)_{ij}=e^{xij},\ i,j=\pm1.
$$
These short lengths count a self-bond and two parallel bonds in the transfer direction respectively.
Cutting the same periodic $5\times5\times3$ torus along a long axis yields a further identity,
$$
 \operatorname{tr}T_{5\times5}^3=\operatorname{tr}T_{3\times5}^5
 =4.891474957300827\times10^{25}\quad\text{(numerical)}.
$$
The right side uses all 32768 eigenvalues of a rectangular transfer matrix in rotated.py.

## Matrix-free calculation at q = 5

Fix $L=18.09492363159444\ e^{75K}\simeq300130634.62555$, $A=T/L$.
The raw kernel $T/e^{75K}$ has entries $e^{-K b(s)} t^{H(s,u)} e^{-K b(u)}$, with $t=e^{-2K}$ and $H$ Hamming distance. In each spin-flip parity sector store only the states with one chosen spin positive. Apply the first 24 single-spin factors by two-entry products with rows $(1,t),(t,1)$. For the last spin add the complemented 24-bit vector times $\pm t$ before applying the left diagonal. This costs $O(N2^{N-1})$ per sector.

Power iteration starts in the even sector with a ferromagnetically weighted vector and a weighted squared magnetization. The odd sector uses magnetization and the real sine and cosine components of spins at wavevectors $(1,0),(0,1),(1,1),(1,-1)$ in units of $2\pi/5$. The leading component of the same parity is removed in excited-state iterations. Orthogonalize the resulting eleven vectors to give columns $Q_i$. Measure $\mu_i=Q_i^\top A Q_i$ and residuals against the full operator without deflation. The numerical values from basis.csv (even) and basis2.csv (odd) are

| multiplicity sampled | parity | $\mu_i$ |
|---:|:---:|---:|
| 1 | + | 1.000000000 |
| 1 | − | 0.774287914 |
| 1 | + | 0.386851875 |
| 4 | − | 0.307460167 |
| 4 | − | 0.208306219 |

Let $P=QQ^\top, R=AQ-Q\operatorname{diag}(\mu)$. The observed $\|R\|_F<2.5\times10^{-8}$. There is an eigenvalue within each individual residual of its Rayleigh quotient. The independent rotated trace gives $\operatorname{tr} A^3=1.80929279936$. Since $1+2(0.7742879)^3>1.8093$, positivity rules out any additional eigenvalue as large as the second. This identifies the top two without sampling. The residuals give a conservative numerical gap uncertainty below $5\times10^{-8}$. All numerical statements assume ordinary double-precision roundoff is negligible at the stated tolerance. No directed rounding was used.

## What the omitted spectrum contributes

For each $j=3,5,10$, compute the projected contribution $c_j=\sum_i Q_i^\top A^j Q_i$ and sample the entire complement. With independent standard normal vectors $z_a$, let
$$
  g_a=(I-P)z_a,\qquad \widehat r_j=\frac1{128}\sum_{a=1}^{128}g_a^\top A^j g_a,\qquad
  r_j=\operatorname{tr} A^j-c_j .
$$
Use consecutive powers to form $\langle Ag,A^2g\rangle,\langle A^2g,A^3g\rangle,\|A^5g\|^2$, likewise for the columns of $Q$. In tail.csv use the even sector only, in tail2.csv the odd sector with the four diagonal modes. Negative sample indices give the individual projected terms. The earlier odd-sector run in tail.csv used only axial modes and is excluded.

| j | $c_j$ | $c_j+\widehat r_j$ | empirical standard error |
|---:|---:|---:|---:|
| 3 | 1.674510395 | 1.809090045 | 0.00239 |
| 5 | 1.299522566 | 1.302033143 | 0.0000669 |
| 10 | 1.077556481 | 1.077556780 | 0.0000000114 |

For fixed $Q$, $\widehat r_j/r_j$ is a convex combination of $\chi^2_{128}/128$ variables by diagonalizing $(I-P)A^j(I-P)$. Jensen's inequality for the exponential bounds its moment generating function by that of a single such variable. The optimized one-sided Chernoff bound at $u$ is $e^{-64(u-1-\log u)}$, on the lower side for $u<1$ or upper side for $u>1$. Use $[0.60,1.55]$ for the ratio at $j=5$ and $[0.70,1.55]$ for $j=10$. A union bound gives a joint failure bound below 0.029 under the ideal fixed-sample Gaussian model. The implementation uses pseudorandom Box–Muller draws. This is a statistical calculation with finite-precision arithmetic.

The resulting interval for $\log S_5$, enlarged for the difference between $L$ and $\lambda_1$, is $[0.263242,0.265212]$.
For a subset of $k$ columns with projector $P_k$, the candidate rank-$k$ matrix $A^5P_k$ has squared error $r_{10}+\sum_{i\ \mathrm{omitted}}Q_i^\top A^{10}Q_i$. Using the joint event above and dividing by $\operatorname{tr}A^{10}$, the relative errors are at most 0.009933 and 0.000984 for the first two and first seven columns ordered by $\mu_i$. For the lower bound the min–max principle on those column spans gives $\lambda_2(A)>0.7742878$ and $\lambda_7(A)>0.3074600$, since $\|Q^\top R\|\le\|R\|_F$. Even the first discarded singular value forces relative errors greater than 0.268 and 0.002646 at ranks one and six. Thus the quoted ranks follow without assuming that the eleven sampled modes exhaust the low spectrum.

## Reproduction

Use NumPy 2, SciPy, and a C++17 compiler with OpenMP. Run in the directory containing the scripts. Each stored parity vector needs 128 MiB, eleven together occupy 1.375 GiB on disk. The odd basis calculation holds up to twelve such arrays in memory. Elapsed-time columns record individual runs and may restart on resuming sampling.

```sh
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 OMP_STACKSIZE=16M
python spectrum.py
python rotated.py
g++ -O3 -march=native -ffast-math -fopenmp -std=c++17 power5.cpp -o power5
./power5 powers > powers.csv
./power5 powers diag > diagonal.csv
./power5 basis > basis.csv
./power5 basis diag > basis2.csv
./power5 tail > tail.csv
./power5 tail diag > tail2.csv
python tail5.py
```
