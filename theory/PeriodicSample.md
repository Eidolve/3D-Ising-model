# Positive quadrature on all pairs of four-by-four layers

At $K=0.221654626,\ h=0$, take the square periodic layer of side four, the symmetric transfer $T$, and $H=T^2$. We seek positive weights $w_z$ such that
$$
 \widehat K(x,y)=\sum_z w_z H(x,z)H(z,y)\simeq T^4(x,y).
$$
The uncompressed sum uses 65,536 weights equal to one. This finite computation uses no Perron vector and no diagonalization of the transfer. A deterministic sum with **370 terms** has maximum relative error **0.00214549** across all $2^{32}$ entries. A second sum with 4,286 terms reduces this to $1.192\times10^{-5}$. The periodic pressure errors from those same weights are given below.

## 1. Which fluctuations matter in direct sampling?

For $T=D W(K)^{\otimes16}D$ the diagonal entries of $H$ are
$$
 H(z,z)=D_z^2\left[W(2K)^{\otimes16}(D_x^2)_x\right]_z,\qquad
 W(K)_{ab}=\exp(Kab),\quad a,b\in\{-1,1\}.
$$
The periodic law at thickness two is $p(z)=H(z,z)/\operatorname{tr}H$. For $m$ independent draws each summand has coefficient $1/[m p(z)]$ before calibration. We compare this with uniform draws using the corresponding importance weights. At the same number of terms we also pair each of $m/2$ draws with its global spin reversal, draw one point in each equiprobable interval of the cumulative distribution sorted by absolute layer magnetization, or combine the two. For the combined method use $m/2$ strata before appending the spin reversals. All these estimators are unbiased before calibration. Pairing cancels the spin-odd part of every sampled integrand exactly.

[periodic_sample.py](../layers/periodic_sample.py) evaluates the true reference kernel by summing over all 65,536 intermediate layers, on a restricted set of 128 endpoints paired in all ways. These include aligned layers, stripes, checkerboards, isolated defects, random configurations and their reversals. The following are medians over 12 runs of the largest relative error on those pairs, after matching the all-plus pair by one common multiplier. The [900 trials](../layers/periodic_sample.csv) also report errors before calibration, RMS errors and worst pairs. Repeated nodes are charged to the budget.

| Terms | Uniform | Periodic | Paired | Stratified | Both |
|---:|---:|---:|---:|---:|---:|
| 64 | 1.99448 | 0.24206 | 0.09947 | 0.15882 | 0.06945 |
| 256 | 0.64282 | 0.15645 | 0.05767 | 0.07925 | 0.02432 |
| 1,024 | 0.53428 | 0.09175 | 0.03072 | 0.02562 | 0.01229 |
| 4,096 | 0.28013 | 0.04429 | 0.01588 | 0.01276 | 0.00658 |
| 16,384 | 0.26925 | 0.01536 | 0.00654 | 0.00454 | 0.00183 |

At 4,096 terms every combined run stayed below one percent on the probed pairs. For a thickness control the same samples and proposal were used for $T^6$ and $T^8$, replacing the two factors by $T^3$ or $T^4$. With 1,024 terms the combined median fell from $0.01229$ to $0.001539$ and $0.000501$. This numerical control extends beyond the range $s\le q$ used in [Relative.md](Relative.md). The sample script took 10.54 seconds and peak resident memory 296,304 KiB on one run.

## 2. Deterministic positive sums and exhaustive evaluation

The square torus has 16 translations, eight planar symmetries and simultaneous spin reversal. Their action gives 433 configuration orbits. Let $r_i$ represent orbit $O_i$, of size $n_i$. Set
$$
 B_z=\frac{T(:,z)T(z,:)}{H(z,z)},\qquad
 C_i=\frac1{n_i}\sum_{z\in O_i} B_z,\qquad
 p_i=\frac{n_i H(r_i,r_i)}{\operatorname{tr}H}.
$$
Then $\sum_i p_i C_i=H/\operatorname{tr}H$. The matrix of Frobenius inner products is
$$
 G_{ij}=\langle C_i,C_j\rangle_F
 =\frac{\sum_{z\in O_j}H(r_i,z)^2}{n_j H(r_i,r_i)H(r_j,r_j)} .
$$
The orbit means are linearly independent because conjugation by the invertible $T$ maps distinct diagonal indicators to linearly independent matrices. A Cholesky factor thus gives coordinates for these 433 vectors. At each round select an unused vector maximizing its inner product with the residual divided by its norm. Fit nonnegative least squares on the accumulated support. Normalize the resulting coefficients $c_i$ to sum to one, use $w_z=c_i/p_i$ for $z\in O_i$, then divide all weights by $\widehat K(+,+)/T^4(+,+)$. This greedy choice is a finite variant of [Quadrature.md](Quadrature.md). The theorem there uses a different selection rule.

The [exported weights](../layers/periodic_weights.csv) give each nonzero orbit's representative, cardinality, fitted mass and final multiplier $w_z$ for **each** member. A hexadecimal bit one denotes a minus spin, with bit $4i+j$ at row $i$, column $j$. The representative is the least integer in the orbit. To reconstruct the positive factors use the columns $\sqrt{w_z}H(:,z)$.

Both kernels are invariant under the simultaneous group action on their endpoints. Any first endpoint can be sent to its representative while keeping the second in the full set. Thus evaluating 433 rows against all 65,536 columns covers the entire table. [periodic_orbits.py](../layers/periodic_orbits.py) uses the tensor product of the single-site bond matrices for these row contractions. [Results](../layers/periodic_orbits.csv) count one term per configuration in a retained orbit.

| Active orbits | Terms | Maximum error before calibration | Maximum error after | Pressure error before | Pressure error after |
|---:|---:|---:|---:|---:|---:|
| 4 | 282 | 0.0398320 | 0.0140835 | $+3.417\,10^{-4}$ | $-5.011\,10^{-5}$ |
| 8 | 370 | 0.0021661 | 0.0021455 | $+4.920\,10^{-6}$ | $-8.153\,10^{-6}$ |
| 15 | 634 | 0.0007047 | 0.0006750 | $-7.395\,10^{-6}$ | $-8.554\,10^{-7}$ |
| 30 | 1,642 | 0.0001935 | 0.0001643 | $-2.286\,10^{-6}$ | $-1.470\,10^{-7}$ |
| 56 | 4,286 | 0.00002427 | 0.00001192 | $-3.478\,10^{-7}$ | $-4.546\,10^{-9}$ |

The reference periodic pressure $\log(\operatorname{tr}T^4)/64$ is $0.787933476847412$. The signed pressure errors are $\log(\operatorname{tr}\widehat K/\operatorname{tr}T^4)/64$. Traces are summed over the representatives with multiplicities $n_i$. Cyclicity gives the independent summation order $\operatorname{tr}\widehat K=\sum_z w_z T^4(z,z)$. At 370 terms calibration decreased the largest relative error slightly and increased the absolute pressure error. Matching one entry shifts the whole log trace by the same additive correction, whose sign need not help the trace.

The deterministic run including orbit formation, kernel construction, weight selection and all five exhaustive evaluations took 8.28 seconds, peak resident memory 1,851,556 KiB. Both scripts used NumPy 2.3.5 with two OpenBLAS threads. The orbit script also used SciPy 1.17.0. These are double-precision comparisons to direct contraction at a specified coupling. The deterministic fit uses all the orbit rows of $H$, so its preprocessing differs from the direct sampling calculation. Neither the term count nor the pressure error measures a speedup in obtaining the infinite-volume pressure.
