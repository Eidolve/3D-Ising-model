# Two closed walks resolve the weak-coupling crossover

In [Seam.md](Seam.md) the twist and the doubled period have ratios $A=Z_{\rm A}(s)/Z_{\rm P}(s)$ and $B=Z_{\rm P}(2s)/Z_{\rm P}(s)^2$. At fixed finite section with $n$ sites define
$$
 R_s=\frac{2\log(B/A)}{(1-A)^2}.
$$
For every connected section with fixed positive bond strengths $R_s\to1$. For $n$ uncoupled identical columns $R_s\to1/n$. This discontinuous limit raises a concrete question. How weak may the transverse coupling be while a long cylinder still detects that its columns communicate?

## The limiting law

Fix the common axial coupling $0<K<\infty$ and take a connected loopless section with symmetric weighted adjacency $H$, $H_{ij}\ge0$. Give the transverse edges couplings $u H_{ij}/s$ with $u\ge0$ fixed. Let $H_2$ be the matrix on unordered pairs of distinct vertices. A move of one vertex from $i$ to a vacant $j$ has weight $H_{ij}$, and the diagonal is zero. Write $a(u)=\operatorname{tr}\exp(uH)$ and $b(u)=\operatorname{tr}\exp(uH_2)$. Then
$$
 \boxed{\displaystyle
 R_s\ \longrightarrow\ R(u)=
 \frac{a(u)^2+a(2u)-2b(u)}{2a(u)^2}
 =\Pr(\text{two independent closed walks meet at the same time}).} \tag{1}
$$
The walk law is the normalized positive path expansion of the trace of $\exp(uH)$ on $[0,u]$. Each ordered collection of jump times has Lebesgue weight times the product of its edge weights, the path must return to its initial vertex and all initial vertices are summed. On a regular graph of constant weighted degree this is the continuous-time random walk with jump rates $H_{ij}$, uniform initial vertex, conditioned to return. On a nonregular graph use the stated trace law. The **axial** coupling cancels from the limit. There is no assumption of criticality.

## Splitting the two lowest groups of levels

At zero transverse coupling normalize the transfer by its largest eigenvalue. In the basis of spin products indexed by subsets $D$, the eigenvalue is $t^{|D|}$ with $t=\tanh K$. Write this operator as $T_0$. At transverse parameter $v$ the same normalization gives $T(v)=e^{vV/2}T_0e^{vV/2}$, with $V$ multiplication by $\sum_{i<j}H_{ij}\sigma_i\sigma_j$. In the spin-product basis it toggles the two endpoints of an edge. Restricted between subsets with exactly $k$ elements it moves a particle to a vacant site. Call the restriction $H_k$, so $H_0=0$, $H_1=H$.

Within the $k$th group the first derivative of $T$ is $t^k H_k$. For fixed section the groups are separated at $v=0$. Orthogonally eliminating the off-block terms to first order gives eigenvalues $t^k(1+v\mu+O(v^2))$ for $\mu$ the eigenvalues of $H_k$, counting multiplicities. Explicitly for a symmetric first derivative $D$ and distinct blocks $i,j$, use the skew generator with block $-D_{ij}/(t^i-t^j)$ in the conjugation $e^{-vS}T(v)e^{vS}$ and apply the operator norm eigenvalue bound to the remainder. The new vacuum eigenvalue is $1+O(v^2)$, so normalization by it has no effect on the first derivative.

Use $v=u/s$ in both lengths $s$ and $2s$. For the normalized odd trace $o_s$ and the even trace excluding the vacuum $e_s$,
$$
 t^{-s}o_s\to a(u),\qquad t^{-2s}o_{2s}\to a(2u),\qquad
 t^{-2s} e_s\to b(u),\qquad t^{-2s}e_{2s}\to0 .
$$
The error for the scaled traces is $O_{H,K,u}(1/s)$, uniform for $u$ in compact sets. Substitution into $B/A=(1+e_{2s}+o_{2s})/[(1+e_s)^2-o_s^2]$ proves the first equality in (1). One must keep the **entire** two-particle group. Dropping it changes the crossover even though each such eigenvalue enters only at second order in the long-distance signal.

## Why the answer counts collisions

On ordered vertex pairs use the free two-walk generator $H\otimes I+I\otimes H$. Its ordinary trace at time $u$ is $a(u)^2$. Inserting a swap into the trace, so that each walk ends at the other's starting point, gives $a(2u)$. On deleting the diagonal states, the sum of these two traces is $2b(u)$, by taking twice the symmetric subspace trace. Deletion retains exactly the paths on which the walkers never meet. Consequently the numerator in (1) counts the meeting paths from both traces. Exchanging the two tails at their first meeting preserves weight and bijects the ordinary and swapped meeting paths, including paths starting together. Simultaneous jumps have zero measure. Division by twice the ordinary trace proves (1).

The initial coincidence alone gives $R(u)\ge1/n$ by Cauchy–Schwarz. At $u=0$ equality holds. For $u>0$ a jump to a neighbour and back while the second path stays there gives strict improvement if $n>1$. Expanding both traces at the origin yields
$$
 R(u)=\frac1n+\frac{2u^2}{n^2}\sum_{i<j}H_{ij}^2+O_H(u^3).
$$
For connected $H$, $a(2u)/a(u)^2\to1$ by Perron simplicity. The largest eigenvalue of $H_2$ is strictly below $2\lambda_{\max}(H)$, since the strictly positive two-walk Perron vector cannot be supported off the diagonal. Hence $R(u)\to1$ as $u\to\infty$. This connects the two orders of limits.

For the square torus with unit transverse edge weights there is a further reduction. Let $X,Y$ be independent rate-one-per-edge walks starting at the origin and conditioned to return at time $u$. Averaging the initial relative displacement gives exactly
$$
 q^2 R(u)=\mathbb E\,|\{X_t-Y_t:0\le t\le u\}|.
$$
For each fixed $u$, the right hand side converges to the corresponding two bridges in $\mathbb Z^2$ as $q\to\infty$. Couple by projection from the lattice. The return conditions agree eventually on each finite-jump path. Their probabilities are bounded below by the no-jump probability, and the range is bounded by one plus the sum of the two Poisson jump counts. This is an **iterated limit** after the fixed-section calculation. The perturbation proof is not uniform at the isotropic three-dimensional critical point.

## Direct calculations

For a $3\times3$ transverse torus, [loops.py](../layers/Twist/loops.py) compares three constructions. They use the spectra of the $9$ and $36$ dimensional walk matrices, direct independent pairs of returning random walks, and the two spin-reversal sectors of the $512$ dimensional Ising transfer. For the walk simulation each row uses 40,000 independent pairs with uniform initial offset integrated exactly. In the finite spin calculation extract the leading odd power from both numerator and denominator before evaluating the ratio. This avoids subtracting two log partition sums that agree to far more than machine precision.

| $u$ | Walk trace | Walk sampling | Spin transfer $s=4096$, $K=0.18$ | Same, $K=0.6$ |
|---:|---:|---:|---:|---:|
| 0.25 | 0.142439 | 0.14239(31) | 0.142446 | 0.142451 |
| 0.5 | 0.237924 | 0.23857(65) | 0.238002 | 0.238056 |
| 1 | 0.505802 | 0.50604(96) | 0.506253 | 0.506569 |
| 2 | 0.819592 | 0.82102(71) | 0.820370 | 0.820915 |
| 4 | 0.970007 | 0.97029(30) | 0.970514 | 0.970866 |

[All lengths](../layers/Twist/loops.csv) include 64, 256, 1024 and 4096. For $u=1,K=0.18$ the discrepancy at $s=4096$ is $0.000451$. The exact limit uses fixed $K$ and changing transverse coupling. In [the separate fixed-coupling calculation](../layers/Twist/long.csv), reducing the transverse coupling from $K$ to $K/10$ at $K=0.221654626$ changes $R_{16}$ from 1.00146 to 0.18250. Both ultimately approach one. Setting that coupling to zero instead gives $1/9$ in the limit.

Run `OPENBLAS_NUM_THREADS=1 python long.py` and `OPENBLAS_NUM_THREADS=1 python loops.py` in [the Twist directory](../layers/Twist/README.md) with NumPy and SciPy. The spectral calculations are double precision. The displayed simulation uncertainties are one standard error.
