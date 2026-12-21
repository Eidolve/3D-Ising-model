# From local coefficients to the infinite-volume equation of state

We use natural logarithms. In dimensionless variables the cubic ferromagnet has
$$
 Z=\sum_\sigma\exp(K\sum_{ij\in E}\sigma_i\sigma_j+h\sum_i\sigma_i),\qquad
 p=\lim_{|\Lambda|\to\infty}|\Lambda|^{-1}\log Z.
$$
Both sums in the energy count each interaction once. We take $K\ge0$, $h\ge0$ by symmetry. Magnetization $m=\partial_h p$ at zero denotes the right limit. The physical free energy per site is $-k_BT p$. At $K=0$ use $p=\log(2\cosh h)$ directly.

## 1. Why finite data are exact moments of the bulk system

On a periodic box put $z=e^{-2h}$, $v=e^{4K}$ and $w=zv^{-3}$. If $S$ is the set of reversed spins, the reduced partition polynomial is
$$
 e^{-(3K+h)|\Lambda|}Z=P(w,v)=\sum_{S\subset\Lambda}w^{|S|}v^{e(S)}
$$
with $e(S)$ the number of internal edges. The Lee–Yang circle theorem puts every root in the $z$ coordinate on the unit circle. Give the angles $\theta$ equal mass including multiplicity. Write $c_j$ for the average of $\cos(j\theta)$. Since the coefficients are real, inside the circle
$$
 |\Lambda|^{-1}\log P=-\sum_{j\ge1}c_j z^j/j.
$$
The coefficient $-c_j v^{3j}$ is therefore the coefficient of $w^j$ in the mean occupation probability, by logarithmic differentiation. In the tables the row $(j,l,C_{jl})$ contributes $C_{jl}v^{l-3j}$ to $c_j$.

Here are two methods to compute the polynomials.

* In the main calculation we prescribe each site marginal and obtain a smaller support after a Legendre transform. See [the density transform](../series/README.md) for the gluing proof, integer recovery and comparison with historical tables.
* For an independent calculation let $R_i$ be the ratio of the weights of occupying and emptying a site. After deleting it, multiply the activities of its neighbours by $v$, one at a time. At a child site use the graph with the parent deleted and all earlier multiplications performed. If the current root already received $b$ multiplications this gives
$$
 R_i=w v^b\prod_j\frac{1+v R_j}{1+R_j}.
$$
With $W=-R_i(-w)$ and $U=W/(1-W)$, the negative of the occupation at $-w$, this becomes $W=w v^b\prod_j(1+(1-v)U_j)$. The factor $w$ reduces the required degree by one in every child. Only depth $j-1$ matters at order $j$. Thus every fixed coefficient stabilizes exactly on sufficiently large periodic cubes. The implementation shares repeated lists of child states at each depth. Integer arithmetic through order 15 fits in signed 128 bits. As a coefficientwise absolute majorant, set the norm of $v^b$ to 1, replace $1-v$ by 2, and evaluate at $w=1/100$. If each child majorant is at most $1/10$, then $W\le .01(1+.2)^6<.03$, so $U<.1$. This also bounds the partial products and convolutions by a constant less than 10 at the evaluation point. Each intermediate coefficient of order $j$ is consequently bounded by $10\cdot 100^j$.

Push the angle law forward by $t=\sin^2(\theta/2)$. All powers of $t$ are trigonometric polynomials. Stabilization and polynomial density on $[0,1]$ imply weak convergence to a unique probability $\mu_K$. Its moments are
$$
 M_k=4^{-k}\left[\binom{2k}k+2\sum_{j=1}^k(-1)^j\binom{2k}{k-j}c_j\right].
$$
Pairing roots and using $|1-ze^{i\theta}|^2=4z(t+\sinh^2 h)$ yields, with $x=\sinh^2 h$ and $h>0$,
$$
 p=3K+\log 2+\tfrac12\int\log(t+x)d\mu_K,
 \qquad m=\sqrt{x(1+x)}\int\frac{d\mu_K}{t+x}.
 \tag{1}
$$
Continuity of the bounded kernels at positive field justifies taking the limit and differentiating there. The pressure at zero is its continuous extension because finite pressures are 1-Lipschitz. The magnetization at zero can differ from the zero-field average on periodic finite boxes.

## 2. A uniform approximation including zero field

Let $G$ be the $n$-node Gauss rule for $\mu_K$ and $B$ the Lobatto rule with endpoints 0,1 and $n-1$ interior nodes from the orthogonal polynomial for $t(1-t)\mu_K$. Both rules are positive and exact through degree $2n-1$. Use $p_G,m_G,p_B,m_B$ for (1) evaluated with the corresponding rules. In the degenerate finite-support case an exact rule can replace a terminated recurrence. The data runs all have strictly positive norms, separated interior nodes and positive weights.

Hermite interpolation with double nodes at the Gauss nodes has remainder sign given by the derivative of order $2n$. The Lobatto interpolation has double interior nodes and simple endpoints, reversing this sign by the factor $t(t-1)$. The log derivative of this even order is negative, and the reciprocal derivative positive. Hence
$$
 p_B\le p\le p_G,\qquad m_G\le m\le m_B \quad (h>0).
$$

**Field-dependent error.** With $T_n$ the Chebyshev polynomial of the first kind, use the polynomial
$$
 Q(t)=\frac{1-[T_n(1-2t)/T_n(1+2x)]^2}{t+x}.
$$
The numerator vanishes at $-x$, so $\deg Q\le2n-1$. Since $T_n(1+2x)=\cosh(2nh)$, on $[0,1]$ we have
$$
 \frac{\tanh^2(2nh)}{t+x}\le Q(t)\le\frac1{t+x}.
$$
Exact integration of $Q$ and positivity give
$$
 \boxed{\quad 0\le m-m_G\le m\,\operatorname{sech}^2(2nh),\qquad
 0\le p_G-p\le\frac1{n(e^{4nh}+1)}.\quad}
 \tag{2}
$$
For the second estimate integrate from $h$ to infinity, where both pressures have the same $3K+h$ asymptote, and use $m\le1$. It holds at $h=0$ by continuity. The Gauss magnetization at zero is zero for interior nodes. No equality with the spontaneous magnetization is assumed.

This gives a constructive sequence using $2n-1$ exact coefficients. The pressure converges even at zero field, at worst as $1/(2n)$. A stronger bound right at zero follows from GHS concavity of $m$ and Jensen's inequality. The probability density $2n\operatorname{sech}^2(2nu)$ on the positive half-line has mean $\log(2)/(2n)$. Thus
$$
 0\le p_G(K,0)-p(K,0)\le \frac{m(K,\log(2)/(2n))}{2n}.
$$

In particular $h_n=\log(n)/n$ gives $m_G(K,h_n)/m(K,h_n)=1+O(n^{-4})$. Both converge to the spontaneous magnetization. Also
$$
 \lim_{n\to\infty}\frac{\log m_G(K_c,1/n)}{-\log n}=\frac1\delta
$$
whenever $1/\delta$ exists in the logarithmic sense. At $h=1/n$ the ratio is bounded between $\tanh^2(2)$ and 1. Conversely, existence of the displayed limit gives the same exponent for the true magnetization by squeezing between $1/n$ and $1/(n+1)$, using monotonicity. This reduction leaves the asymptotic evaluation of the sequence open. The finite tables do not establish an exponent. The number of nodes here counts exact moments consumed and does not describe the time needed to obtain them.

## 3. Moving information from positive field toward zero

A further differential inequality improves the lower pressure bound when $p_B$ is weak. In a periodic volume let $m$ denote the common spin mean and $r$ the correlation coefficient on a neighbouring pair. Deleting the edge leaves positive association by FKG, and restoring the edge multiplies the odds ratio by $e^{4K}$. Expressing the four joint probabilities by $m,r$ shows
$$
 1+\frac{4r}{(1-m^2)(1-r)^2}\ge e^{4K},
 \quad r\ge\frac{D-1}{D+1},\qquad
 D=\sqrt{1+(e^{4K}-1)(1-m^2)}.
$$
Conditional on one intermediate spin the remaining spins are still positively associated. Conditional means are affine functions of that binary spin. Total covariance therefore gives $\mathrm{Corr}(i,k)\ge\mathrm{Corr}(i,j)\mathrm{Corr}(j,k)$. Iterate along a shortest path. Summing displacements in a fixed box, then increasing that box after taking the thermodynamic limit, gives
$$
 m'(h)\ge F_K(m)=(1-m^2)D^3.
$$
Indeed the one-dimensional geometric sum at $(D-1)/(D+1)$ is $D$. More precisely, integrate the finite displacement sum between two positive fields, pass to the volume limit by bounded convergence for the fixed sum using (1), then increase the displacement box by monotone convergence. This gives the integrated inequality and hence the differential form at positive field.

For any $u>h\ge0$ let $b=\min(1,m_B(u))$. Since $F_K$ decreases on $[0,1]$ and $m$ increases, integrating backwards yields
$$
 m(h)\le b-(u-h)F_K(b),\qquad
 p(h)\ge p_B(u)-(u-h)b+\tfrac12(u-h)^2 F_K(b).
$$
The field $u$ is a numerical proposal only. Every admissible proposal gives a valid inequality. We additionally take $p\ge 3K+h$ by retaining the all-plus configuration, and $p\ge\log2+3\log\cosh K$ from the empty even subgraph at zero field and monotonicity.

## 4. Independent geometric bounds

**Lower bound.** Start with one-dimensional chains along the first axis. Their exact pressure is
$$
 p_1=K+\log\left(\cosh h+\sqrt{\sinh^2h+e^{-4K}}\right).
$$
Add all bonds along the second direction, then all along the third. Within each stage, move from one layer to the next, inserting bonds between the current and the new layer in row-major order. Each insertion increases log partition function by $\log(\cosh K+\sinh K\langle\sigma_i\sigma_j\rangle_{\rm before})$. Dropping earlier edges lowers this gain by Griffiths' inequalities for $h\ge0$.

Retain nine fully joined old layers and one new layer, with all transverse edges and just those last joining edges before the chosen site in that layer. Use a segment of 14 sites for the second direction and a $4\times4$ rectangle for the third, centering the chosen site at the integer half-widths. Take free boundaries for these patches. The retained graphs sit inside the earlier-bond graph for a fraction approaching one of all insertions in growing free boxes. The other gains are nonnegative. This proves the lower bound given by $p_1$ plus the two finite gains. This argument does not rely on numerical convergence in the number of layers.

**Upper bounds.** A periodic $4\times4$ cylinder has pressure at least the bulk pressure. Doubling one periodic length decreases pressure by $\operatorname{Tr}(T^{2j})\le(\operatorname{Tr} T^j)^2$ for a positive semidefinite transfer. Double both transverse lengths repeatedly, then take the infinite-length and width limits. The difference caused by opening transverse seams vanishes with inverse width.

For a second upper bound take a transverse lattice of periods $(3,3)$ and $(-3,3)$. It has 18 sites, representable as six columns and three rows with a shift of three at the top. Its shortest transverse winding path has length six. For any periodic longitudinal length at least three the usual $6m\times6m$ square torus times that length is a finite cover of the tilted quotient. The binary ferromagnet is log-supermodular, so Ruozzi's cover theorem gives $Z_{\rm cover}\le Z_{\rm base}^{\deg(\rm cover)}$. Letting all lengths increase gives the upper bound from the tilted cylinder.

For either cross-section of area $A$, factor out $e^{(3K+h)A}$ from the transfer. Use weight $e^{-2K}$ for every disagreement and $e^{-2h}$ for every down spin. The resulting nonsymmetric placement of the full layer weight is diagonally similar to the symmetric placement. Its positive operator $M$ satisfies $\lambda_{\max}\le\max_i(My)_i/y_i$ for every strictly positive $y$ by the Perron theorem. Power iterations supply one such vector. No gap estimate or small-eigenvalue truncation is needed. Multiplication across the $A$ spins is a tensor product of two-by-two matrices.

## 5. Arithmetic and scope of the data

The integer polynomials are exact. The real-valued evaluations use outward bounds, subject to the stated arithmetic assumptions. This is a numerical implementation of mathematical inequalities without a formal machine proof.

* In pressure.py inputs are decimal strings. The monic orthogonal recurrence and polynomial signs use mpmath interval arithmetic. Floating-point Jacobi eigenvalues merely propose locations. Disjoint sign-changing intervals in $(0,1)$ isolate all roots by degree. Integrating the Lagrange basis encloses weights. Decimal endpoints are rounded outwards, with an extra unit at the twelfth decimal.
* The finite transfers use nonnegative binary64 operations. The input exponentials are compared with interval evaluations to a relative tolerance $10^{-15}$. The final positive vector in the upper bound is treated exactly as represented. Its history does not affect validity. In the lower gain computation all layers enter the bound. Assuming IEEE arithmetic with round-to-nearest and ordinary handling of normal numbers, a product contributing to a transfer output uses at most 36 in-layer edge factors, 18 site factors, 18 transverse bond factors, their power products and at most 18 successive additions. All sums are positive. Relative errors under addition are bounded by the larger input relative error followed by rounding. Even with 18 previous layers, the expanded contributions to either gain sum involve fewer than 5,000 relative error factors at $10^{-15}$ each, including the binary reduction. With $K,h\le1$ the positive weights and the magnitude restrictions in the code keep the operations in normal range for these runs. In particular the input to any transfer lies between $10^{-240}$ and $10^{240}$, the butterflies have at most 18 stages, and the smallest product of layer factors exceeds $e^{-108}$. A ratio of two such sums is covered by the $10^{-10}$ one-sided corrections. Logarithms and final interval combinations use mpmath intervals. The independent spectral illustrations in layer.py and slab.py are ordinary floating-point computations.
* The decimal $0.221654626$ is a fixed input near the Monte Carlo estimate of the critical coupling. All rows are bounds at their recorded parameters. They do not propagate any uncertainty in the physical location of the critical point.

## References

* T. D. Lee and C. N. Yang, [Statistical theory of equations of state and phase transitions II](https://doi.org/10.1103/PhysRev.87.410), circle theorem.
* J. Liu, A. Sinclair and P. Srivastava, [The Ising partition function: zeros and deterministic approximation](https://arxiv.org/abs/1704.06493), a related finite-graph coefficient method.
* N. Ruozzi, [The Bethe partition function of log-supermodular graphical models](https://proceedings.neurips.cc/paper_files/paper/2012/file/03afdbd66e7929b125f8597834fa83a4-Paper.pdf), graph-cover inequality.
* A. M. Ferrenberg, J. Xu and D. P. Landau, [Pushing the limits of Monte Carlo simulations for the 3d Ising model](https://arxiv.org/abs/1806.03558), source of the near-critical decimal.
