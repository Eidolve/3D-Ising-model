# The pressure cost of representing a two-dimensional Ising layer by a chain

*Research derivation, 21 December 2026. These proofs are proposed here for scrutiny. No claim of priority or independent verification is made.*

## Result

Let $T$ be the symmetric transfer matrix of the nearest-neighbour simple cubic ferromagnet on an $L$ by $L$ periodic cross-section, $L\ge3$. Write $N=L^2$. The dimensionless coupling and field are $K,h$, with $h$ finite. For a row $s$ put

$$
 d(s)=\exp\left(\tfrac K2\sum_{i\sim j}s_i s_j +\tfrac h2\sum_i s_i\right),\qquad
 T_{st}=d(s)e^{K s\cdot t}d(t).
$$

The first sum counts each undirected edge in the square layer once. Let $v>0$ be its Euclidean unit Perron vector, with eigenvalue $\lambda$. For a nonzero trial vector $x$, define

$$
 p_{\rm cyl}=N^{-1}\log\lambda,\qquad
 p_x=N^{-1}\log\frac{x^*Tx}{x^*x}.
$$

A matrix product state (MPS) here has one two-dimensional physical leg per site, arbitrary ordering, arbitrary site-dependent tensors and maximum internal dimension $D$. Complex entries are allowed. For an open or periodic MPS the rank across any subset of sites is at most $D^b$ if $b$ chain edges separate the subset from its complement. Expand all of those indices to see this directly.

**Lower bound.** Fix $0<K\le K_c$ and $h\in\mathbb R$. There are constants $c,C>0$ depending only on the parameters such that every such MPS satisfies

$$
 \boxed{\displaystyle p_{\rm cyl}-p_x\ \ge\ \frac{c}{1+\log D}
 \quad\text{if }L\ge C(1+\log D).}
 \tag{1}
$$

Consequently, for fixed $D$, even the supremum over all orderings and trial tensors has $\limsup_{L\to\infty}p_x\le p(K,h)-c/(1+\log D)$. Achieving bulk variational error at most $\varepsilon$ in that order of limits requires $D\ge \exp(c/\varepsilon-1)$.

The only large-distance input for the lower bound is decay to zero of the plus-boundary magnetization at zero field on increasing cubes. In particular (1) uses no asserted 2026 scaling result, no numerical critical exponent, and no rate for this decay. The constants from the proof can be very small. The theorem does not bound the cost of general scalar algorithms, extrapolations, an asymmetric transfer with a changed variational norm, or a two-dimensional network for the trial state.

The [hierarchical upper bound](Hierarchical.md) has the same order, including at criticality. The two arguments use classical results. A [two-dimensional variational state](Free.md) improves the rigorous upper bound to $O((1+\log D)^{-2})$ at zero external field.

## 1. A simpler norm obstruction at every positive coupling

For a partition $A|B$ of the sites, write $r$ for the number of disjoint nearest-neighbour pairs crossing it in some matching. For any fixed $K>0$, the largest singular value of $v$ flattened across the partition satisfies

$$
 \|v_{A|B}\|_{\rm op}^2\le q^r,\qquad
 q=\tfrac12(1+\sqrt{1-4b^2}),\qquad
 b=\frac{e^{2K}-1}{2(e^{2K}\cosh(10K+2|h|)+1)}.
 \tag{2}
$$

In particular any error $\varepsilon<1$ in Euclidean norm requires rank at least $(1-\varepsilon^2)q^{-r}$. The same proof applies for positive integers $k$ to $T^k/\|T^k\|_F$ for any partition of its two rows, counting disjoint crossing bonds within either row.

Indeed $v^2$ is the row marginal of an infinite cylinder. The entrywise square of the normalized $T^k$ is the two-row marginal on the periodic cylinder of length $2k$ (parallel vertical bonds when $k=1$). These facts follow by multiplying the transfers and using symmetry. Fix the previously examined pairs arbitrarily. On the next pair, let $p_{ab}$ be its conditional probabilities. With its direct edge deleted the two spins are positively associated by FKG, even with the other pins. Restoring the edge gives $p_{++}p_{--}\ge e^{4K}p_{+-}p_{-+}$.

Condition momentarily on every other spin. The pair weights are $e^{Kab+fa+gb}$ with $|f|,|g|\le5K+|h|$. Hence
$$
 \sqrt{p_{+-}p_{-+}}=\big[2(e^{2K}\cosh(f+g)+\cosh(f-g))\big]^{-1}
$$
under that full conditioning. The denominator is maximized at same-sign endpoints of the field intervals by convexity. Removing the extra conditioning preserves the resulting lower bound by Cauchy–Schwarz. The two-by-two matrix $(\sqrt{p_{ab}})$ therefore has determinant at least $b$, and squared Frobenius norm one, so its squared operator norm is at most $q<1$.

A block matrix has operator norm at most the operator norm of the matrix of the individual block norms, by the triangle inequality on each block row. Apply this recursively to the matching pairs of a square-root probability tensor. Each block after removing its probability prefactor is the square root of a conditional law. The final normalized residual has operator norm at most one. This proves (2). The error assertion follows by projecting onto the approximating column space.

This argument controls fidelity. A small overlap alone could still allow an accurate pressure per site. To prove (1) we bound the Rayleigh quotient itself.

## 2. A separated matching bounds one application of the transfer

**Lemma.** At the parameters of the theorem, there exist a finite distance $R_*$ and $a>0$ such that if $r$ crossing pairs have pairwise distance at least $R_*$ on the periodic layer, and $x$ has rank $M$ across this partition, then
$$
 \frac{\|Tx\|_2^2}{\lambda^2\|x\|_2^2}\le M e^{-a r}.
 \tag{3}
$$
Here distance between pairs is the least periodic maximum-norm distance between their endpoints. Assume $L\ge 4R_*$.

We prove the following weighted inequality for each fixed row $t$:
$$
 \left|\sum_s T_{ts}x_s\right|^2
 \le M e^{-a r}
 \left(\sum_s T_{ts}v_s\right)
 \left(\sum_s T_{ts}|x_s|^2/v_s\right).
 \tag{4}
$$
Summing (4) over $t$ gives (3) by symmetry and $Tv=\lambda v$.

Fix all spins of $s$ outside the selected pairs, writing $z_i=(s_{i,1},s_{i,2})$ for the remaining variables, one on each side of the partition. Restriction does not increase $M$. Let $A(z)=T_{ts}$ on this slice, and $W(z)=T_{ts}/v_s$. The first is a product over pairs up to a positive scalar. Writing $v_s=d(s)H(s)$ gives
$$
 H(s)=\lambda^{-1}\sum_u e^{K s\cdot u}d(u)v_u,\qquad
 W(z)=d(t)e^{K t\cdot s}/H(s).
$$

### 2.1. Splitting the exterior influence

For any prescribed $\eta>0$, the separation can be chosen so that
$$
 e^{-\eta r}\le H(s)/\widetilde H(s)\le e^{\eta r},
 \qquad \widetilde H(s)=H(s^0)\prod_{i=1}^r H_i(z_i),
 \qquad H_i(z_i)=H(s^0\text{ with pair }i\text{ set to } z_i)/H(s^0).
 \tag{5}
$$
Here $s^0$ is any reference assignment on the slice. Each $H_i$ is log-supermodular in its two spins and $\max H_i/\min H_i\le e^{4K}$.

For a proof, replace $v$ by a normalized $T^n d$ and pass to the Perron limit. The corresponding $H$ up to a common multiple is a finite half-cylinder partition function. Its first interior layer sees the fields $K s_j$ in addition to the uniform field. In particular the ratio bound follows by changing two fields by at most $2K$ each. The mixed second derivative of the log partition function in two fields is a nonnegative covariance by FKG, which gives log-supermodularity.

Change the selected pairs from their reference values in order. The log increment for a pair is the integral of one-spin means along a field path of total length at most $4K$. Compare the mean at each step with the mean when the earlier pairs still have reference values. The two systems coincide in a box of radius $R$ around the spin inside the half-cylinder, provided $R_* > 2R+2$. Conditional on the outer shell, both means are bounded between the values for plus and minus shell. The fixed spins of row $s$ enter as common fields, including where their values change along the shared integration path.

By Theorem 1.1 of Ding, Song and Sun the difference of those two means is at most its zero-background-field value. At zero background, the plus mean with a wired shell is a two-spin correlation with the shell wired to one auxiliary spin. Completing the half-box to a full box and adding the missing bonds and shell wiring increases that correlation by Griffiths' inequality. The box lifts without wrapping. Thus the difference is at most $2m_R^+(K,0)$, where $m_R^+$ denotes the central spin mean on the ordinary cube of radius $R$ with plus shell. This argument works on cylinders long enough for that box. For $K\le K_c$, $m_R^+(K,0)\to0$ by the vanishing of spontaneous magnetization, including the critical result of Aizenman, Duminil-Copin and Sidoravicius. Choose $8K m_R^+\le\eta$. Summing the log increments proves (5), uniformly in the other pins. No division by a small conditional event probability is needed.

### 2.2. A positive decomposition of a reciprocal weight

Replace $H$ in $W$ by $\widetilde H$, obtaining $\widetilde W$. This is a constant times a product of positive pair weights $W_i=e^{K t_i\cdot z_i}/H_i(z_i)$. Each has minimum-to-maximum ratio at least $\rho=e^{-8K}$. Write
$$
 W_i(z_i)=c_i+\sum_{b\in\{\pm1\}^2}(W_i(b)-c_i)\mathbf1_{z_i=b},\qquad c_i=\min W_i .
$$
Expanding gives $\widetilde W=\sum_l W_l^{\rm br}$ with nonnegative branch weights. Within a branch each pair is either free or pinned to one value. Each weight is a product across the partition, hence $\sqrt{W_l^{\rm br}}\,x$ has rank at most $M$. For a fixed $z$, choosing a branch with probability $W_l^{\rm br}(z)/\widetilde W(z)$ frees each pair independently with probability at least $\rho$.

Set $u=A/\widetilde W=d(s)\widetilde H(s)$, a product over the pairs on this slice. Each free pair factor has the form
$$
 u_i(a,b)=e^{Kab/2+fa+gb}H_i(a,b),
 \qquad |f|,|g|\le 2K+|h|/2.
$$
Each endpoint has three other horizontal half-bonds and a half-field in $d(s)$. The vertical factor has canceled. The amplitude odds ratio is at least $e^{2K}$ by log-supermodularity of $H_i$. Also $\max u_i/\min u_i\le B=e^{13K+2|h|}$. After Frobenius normalization its determinant is at least $b_0=(e^{2K}-1)/(4 B^2)$, so its squared operator norm is at most $q_0=1-b_0^2<1$.

If branch $l$ has $n_l$ free pairs, the squared operator norm of $\sqrt{W_l^{\rm br}}\,u$ is at most $q_0^{n_l}$ times its squared Frobenius norm by tensor products. The rank bound and Cauchy–Schwarz in the sum over branches give
$$
 \begin{aligned}
 |\sum_z A x|^2
 &\le M\left(\sum_l q_0^{n_l}\sum_z W_l^{\rm br}u^2\right)
              \left(\sum_z\widetilde W|x|^2\right)\\
 &\le M(1-\rho(1-q_0))^r
       \left(\sum_z A^2/\widetilde W\right)
       \left(\sum_z\widetilde W|x|^2\right).
 \end{aligned}
$$
The first line uses $|\langle U,X\rangle|\le\sqrt M\|U\|_{\rm op}\|X\|_F$ for a rank-$M$ matrix $X$. The second uses the independent branch probabilities at each fixed $z$.

Converting both positive factors back to $W$ costs at most $e^{2\eta r}$ by (5). The numerator always used the exact $A$, which allows signed or complex tensors. Take $\eta=-\tfrac14\log(1-\rho(1-q_0))$ and $a=2\eta>0$. Sum the slice inequalities by Cauchy–Schwarz over the exterior assignments. This gives (4).

## 3. From arbitrary orderings to pressure density

Put the ordered sites into consecutive groups of at most $w^2$ sites, using $g=\lceil N/w^2\rceil$ groups. Suppose $L\ge 2w$. A set of $m\le w^2$ sites in the square torus has at least $2\sqrt m$ edges to its complement. If it contains neither a full row nor a full column, count at least two edges per occupied row and column and use the product bound for their counts. If it contains a full row, all columns are occupied and at most $m/L\le L/4$ columns are full. Count two vertical edges in each remaining column. The full-column case follows by symmetry.

Summing over groups and halving shows at least $N/w$ intergroup edges. Assign groups independently to either side of a cut. Some assignment cuts at least $N/(2w)$ lattice edges. Each selected edge excludes at most a constant $C_*$ others within separation $R_*$, counting itself, since there are at most four incident bonds per site in a square lattice. Greedy selection therefore gives $r\ge N/(2C_* w)$. The number of chain edges cut is at most $g\le 2N/w^2$. Hence $\log M\le (2N/w^2)\log D$.

Since $T$ is positive definite for $K>0$, Cauchy–Schwarz and (3) imply
$$
 p_{\rm cyl}-p_x\ge\frac{ar-\log M}{2N}
 \ge \frac{a}{4C_*w}-\frac{\log D}{w^2}.
$$
Choose $w=\lceil 1+(8C_*/a)\log D\rceil$ and take $L\ge\max(4R_*,2w)$. This proves (1). The cylinder pressure tends to the bulk pressure by the surface-to-volume estimate. No interchange of the variational optimization and a limit is needed.

A square network with physical nearest-neighbour edges has a number of virtual bonds across the constructed cut proportional to the physical boundary. The rank cap $D^g$ used above no longer follows. This identifies a specific reason to keep a two-dimensional variational state.


## 4. Thermodynamic variational optimum

For open chains, the optimized pressure $P_D(L)$ at fixed $D$ has a limit, even with arbitrary site order. Write $P_D^*=\lim_{L\to\infty}P_D(L)$. Equations (1) and the [hierarchical construction](Hierarchical.md) therefore give
$$
 \frac{c}{1+\log D}\le p(K,h)-P_D^*\le\frac{C'}{1+\log D}
 \qquad (0<K\le K_c).
$$

To prove existence, start from a trial on an $l\times l$ torus. Split its vector into pieces $x_b$ by assignments on the outermost ring of sites, including both ends of every periodic wrap edge. The pieces are orthogonal and their number $M$ is at most $2^{4l}$. By applying Cauchy–Schwarz to the sum of $T^{1/2}x_b$, we obtain $x^*Tx\le M\sum_b x_b^* T x_b$. Thus one nonzero piece retains at least $1/M$ of the Rayleigh quotient. Conditioning physical sites does not increase bond dimension. Tile a larger $L\times L$ torus with these pinned pieces, fixing any leftover strips to plus. The product is an open MPS of the same maximum bond dimension by chain concatenation. Every deleted wrap edge and every new intertile edge has both endpoints fixed, so the induced transfer change for those edges is a scalar even for signed trial states. Their count is $O(L^2/l)$, and leftover sites cost $O(lL)$ in log weight. Taking the supremum on the small torus gives
$$
 \liminf_{L\to\infty}P_D(L)\ge P_D(l)-C/l .
$$
Send $l$ to infinity along a maximizing subsequence. For a closing virtual bond, the lower and upper bounds still hold for the liminf and limsup of the loss respectively. This proof of the limit uses the open-chain convention.

### A tree does not by itself remove the obstruction

The lower bound also holds for tree tensor networks of fixed maximum degree $b$ with one physical spin per leaf and every virtual dimension at most $D$. Root the tree and accumulate groups from the leaves. Whenever at least $s$ unassigned leaves have accumulated at a nonroot vertex, cut the edge to its parent and set aside that component. Each child contributes fewer than $s$ leaves, so a completed component has at most $bs$. The root remainder satisfies the same upper bound. Take $s=\lfloor w^2/b\rfloor$ for sufficiently large $w$. There are at most $N/s$ cuts, the components have at most $w^2$ physical spins each, and assigning either label to each component makes the cut rank at most $D^{N/s}$. Apply Section 3, replacing its chain rank cost by $O_b(N\log D/w^2)$. Bounded-degree trees thus obey the same lower order, and a path with a physical leaf attached at each vertex realizes the MPS upper order for degree at least three.

## Computation and references

At $K=0.221654626$, $h=0$, the $4\times4$ normalized Perron vector across two rows versus two rows has largest squared singular value about $0.79216535$. A direct floating-point SVD gives minimum ranks $42,105,172$ at relative errors $10^{-2},10^{-3},10^{-4}$. At the last tolerance the separate propagation problem for $T^4$ needs rank 29 across the two end layers ([Periodic.md](extensions/Periodic.md)). The flattenings, matrix sizes and targets differ. The numerical values illustrate the distinction. They are not used to infer an asymptotic law. The exponent $-\log q$ in (2) here is only about $0.00115$, so this bound is far from sharp at small sizes.

* J. Ding, J. Song and R. Sun, [A new correlation inequality for Ising models with external fields](https://arxiv.org/abs/2107.09243), Theorem 1.1, for arbitrary common fields.
* M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random currents and continuity of Ising model’s spontaneous magnetization](https://arxiv.org/abs/1311.1937), for critical continuity.
* F. Verstraete, M. M. Wolf, D. Pérez-García and J. I. Cirac, [Criticality, the area law, and the computational power of projected entangled pair states](https://arxiv.org/abs/quant-ph/0601075), for the context of coherent classical Gibbs states and spatial tensor networks.
