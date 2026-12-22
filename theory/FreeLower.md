# A lower bound on the loss of a free slab at criticality

This conditional argument uses the zero-field lattice estimates below. It concerns the simple cubic model at $K_c$. The trial is the specific free slab, so the conclusion does not lower-bound the optimal error of arbitrary two-dimensional tensor networks.

Let $T$ be the symmetric transfer matrix on a free square section of side $L$, $\lambda$ its Perron value, $v$ its positive unit eigenvector, and $d$ the half in-plane Boltzmann weight. Use $q\ge1$ and the free slab trial $x=T^q d$ as in [Free.md](Free.md). Then
$$
 \liminf_{L\to\infty}\frac{-2}{L^2}\log
 \frac{v^\mathsf{T}x}{\|x\|_2}\ \ge\ \frac{c}{q^2}.
 \tag{1}
$$
The two distributions to distinguish are $P(s)=v(s)^2$ and $Q(s)=x(s)^2/\|x\|_2^2$. They are central-layer marginals of an infinite cylinder and a free slab of thickness $2q+1$, respectively. Their Hellinger affinity is the overlap in (1).

## Lattice inputs

For $r\ge1$ write $A_r=r^{-3}\sum_{|x|_\infty\le r}G(x)$ for the zero-field infinite-volume two-point function $G$. Assume the following estimates with constants independent of the relevant sizes.

1. $G(x)\asymp A_{1\vee |x|_\infty}$ and $c(v/u)^{p_-}\le A_u/A_v\le C(v/u)^{p_+}$ for $1\le u\le v$, with $0<p_-\le p_+<2$. The mean $\pi_r$ of the central spin in a cube of radius $r$ with plus shell is at most $C\sqrt{A_r}$.
2. In a free slab $S$ of thickness $2q+1$, the sum of zero-field pair correlations from one central site over the *central plane* satisfies
$$
 \sup_{i\text{ central}}\sum_{j\text{ central}}G_S(i,j)\le C q^2 A_q.
 \tag{2}
$$

[FreeGap.md](FreeGap.md) proves (2) directly from the bulk conditions in item 1 when $p_->1$. This avoids an additional assumption on free slabs in that regime.

For sources of candidate estimates see Huang [1, pair estimates and Theorem 14.8] and Goel [2, Lemma 3.24]. In particular (2) follows from [2, (3.10) and (3.12)] and the bulk pair bound. For each fixed $q$, take $t>0$ sufficiently small there to include $q\le\lfloor t^{-\nu+\alpha_0}\rfloor$. Couplings $K_c$ are allowed since the lemma permits every coupling in $[0,K_c+t]$ with uniform constants. Up to distance $C_0q$ use the bulk upper bound by ferromagnetic monotonicity, summing $Cj A_j$ over lateral radii $j$. Beyond that distance sum $Cj A_q e^{-cj/q}$. Both sums are at most $C' q^2 A_q$. These preprints enter as explicit hypotheses here. The axial comparison $g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$ and (5) in the companion proof give $A_r\asymp g(r)$ by summing shells.

## A statistic on separated squares

Put $r=Dq$ with $D$ a fixed integer to be chosen large. Choose $m$ disjoint central squares $B_i$ of side $r$ spaced more than $4Er$ apart, at least $2Er$ from every lateral boundary. The fixed integer $E$ will be large. As $L\to\infty$, we can take $m\ge c_E L^2/r^2$. Set
$$
 X_i=\frac{\sum_{u\in B_i}\sigma_u}{r^2\sqrt{A_r}},\qquad W=\sum_i X_i^2 .
$$

**Under the cylinder law.** In the infinite lattice $\mathbb E X_i^2\ge c_0$ by the bulk pair lower bound. The Lebowitz inequality gives $\mathbb E X_i^4\le3(\mathbb E X_i^2)^2$. Thus the probability that $X_i^2\ge c_0/2$ is at least $1/12$, and $\mathbb E e^{-X_i^2}\le1-c_1$ for a fixed $c_1>0$.

Condition the cylinder on the spins at any previous squares. Its law on $B_i$ and the unconditioned infinite-lattice law there are both stochastically between the laws with plus and minus shell in a cube of radius $Er$ about the square. This follows by conditioning on the shell, which lies in the cylinder and excludes every previous square. The expected difference of $X_i$ in the extremal monotone coupling is at most
$$
 \frac{2\pi_{(E-1)r}}{\sqrt{A_r}}\le C(E-1)^{-p_-/2}.
$$
Indeed a cube of radius $(E-1)r$ fits around each site, and imposing a closer plus shell only raises its mean. Comparing each of the two laws to the plus-shell law in a monotone coupling bounds the difference of expectations of the Lipschitz observable $e^{-X_i^2}$ by twice this displayed bound. Fix $E$ large enough to make this at most $c_1/2$. Iterating the conditional estimate gives
$$
 \mathbb E_P e^{-W}\le(1-c_1/2)^m .
 \tag{3}
$$
No independence of squares under $P$ was used.

**Under the free slab.** The covariance matrix $M$ of the $X_i$ has nonnegative entries and row sums at most
$$
 \frac{C r^2 q^2 A_q}{r^4 A_r}\le C' D^{p_+-2}=:\varepsilon_D
$$
by (2) and disjointness. For arbitrary real $a_i$, expansion of the exponential and positivity of all zero-field spin moments give
$$
 \mathbb E_Q \exp\bigl(\sum_i a_i X_i\bigr)
 \le \mathbb E_Q \exp\bigl(\sum_i |a_i| X_i\bigr)
 \le \exp(\varepsilon_D\|a\|_2^2/2).
$$
The second bound integrates GHS twice on the nonnegative field ray, using the covariance at zero and the row-sum bound. Integrate this inequality against $a_i=\sqrt2\,Z_i$ with independent standard normal $Z_i$ to obtain
$$
 \mathbb E_Q e^{W}\le (1-2\varepsilon_D)^{-m/2}.
 \tag{4}
$$
Fix $D$ so large that $(1-c_1/2)(1-2\varepsilon_D)^{-1/2}<1$.

**Overlap.** Cauchy–Schwarz gives
$$
 \left(\sum_s\sqrt{P(s)Q(s)}\right)^2
 \le \mathbb E_P e^{-W}\,\mathbb E_Q e^W\le e^{-c_2m}.
$$
Together with the number of squares, this proves (1).

## From overlap to pressure

Write $b_k$ for the free increment per transverse site at infinite width, and $\delta_k=p-b_k\ge0$. These deficits decrease by log-convexity. If the [companion upper bound](SlabBounds.md) $\delta_k\le Ck^{-3}$ holds, the finite-width overlap identity in [Free.md](Free.md) gives
$$
 \sum_{k=2q+1}^{\infty}\delta_k
 =\lim_{L\to\infty}\frac{-2}{L^2}\log\frac{v^\mathsf{T}x}{\|x\|_2}.
$$
To justify the exchange, the finite-width estimate (4) there bounds the entire tail starting at $2m+1$ by $2K_c\sqrt{G(2m)G(2m+2)}$ per unit area uniformly in width, and this tends to zero. Thus the tail in the display is bounded below by $c/q^2$. Subtract its tail beyond $2Bq+1$ for a sufficiently large fixed integer $B$, using the companion upper bound. At least $c/(2q^2)$ remains in at most $2Bq$ decreasing terms. Consequently $\delta_{2q+1}\ge c'/q^3$, and monotonicity handles even indices. Under the stated lattice estimates and the companion upper bound this yields $\delta_k\asymp k^{-3}$.

## Sources

1. T. C. Huang, [Construction of the three-dimensional Ising conformal field theory](https://hexagonmath.org/pdf/2612.02399v2), second manuscript.
2. D. Goel, [3D Ising Critical Exponents Match Across the Phase Transition, as Widom and Kadanoff Predicted](https://hexagonmath.org/pdf/2612.04100v1), Lemma 3.24 and equation (3.12).
