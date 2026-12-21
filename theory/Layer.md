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

**Lower bound.** Fix $0<K<\infty$ and $h\in\mathbb R$. There are constants $c,C>0$ depending only on the parameters such that every such MPS satisfies

$$
 \boxed{\displaystyle p_{\rm cyl}-p_x\ \ge\ \frac{c}{1+\log D}
 \quad\text{if }L\ge C(1+\log D).}
 \tag{1}
$$

Consequently, for fixed $D$, even the supremum over all orderings and trial tensors has $\limsup_{L\to\infty}p_x\le p(K,h)-c/(1+\log D)$. Achieving bulk variational error at most $\varepsilon$ in that order of limits requires $D\ge \exp(c/\varepsilon-1)$.

The [product-state calculation](Product.md) proves (1) at all positive couplings. For a partition with $r$ disjoint crossing bonds, it gives
$$
 \log\lambda-\log\frac{x^*Tx}{x^*x}
 \ge a r-\log \operatorname{rank}(x_{A|B}).
$$
Here $a>0$ is independent of the layer size and the cut. First compare the product optimum to the unrestricted eigenvalue by an entropy variational formula. Random permutation matchings select a maximizing distribution retaining each direct ferromagnetic bond. Conditional mutual information gives a cost for each matched edge. Finally select a cut with many physical edges but few virtual edges. The quantitative constants can be very small.

The upper bounds use [a multiscale choice of separators](Hierarchical.md) for $K\le K_c$ and [aligned separators](OrderedChain.md) for $K>K_c$. The proof of the critical case uses the classical infrared bound. It needs no strict improvement of the exponent. At the same maximum virtual dimension the [two-dimensional free slab](Free.md) has loss at most $O((1+\log D)^{-2})$ at criticality. At other fixed parameters the two-dimensional loss is at most a negative power of $D$ by [free](Free.md), [aligned](Ordered.md) or [nonzero-field](Field.md) constructions. None of these comparisons bounds the cost of general scalar algorithms, extrapolation, or a transfer with a changed variational norm.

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

This argument controls fidelity. A small overlap alone could still allow an accurate pressure per site. The [entropy argument](Product.md) bounds the Rayleigh quotient directly.

## 2. Thermodynamic variational optimum

For open chains, the optimized pressure $P_D(L)$ at fixed $D$ has a limit, even with arbitrary site order. Write $P_D^*=\lim_{L\to\infty}P_D(L)$. The lower and upper bounds above give
$$
 \frac{c}{1+\log D}\le p(K,h)-P_D^*\le\frac{C'}{1+\log D}
 \qquad (0<K<\infty,\ h\in\mathbb R).
$$

To prove existence, start from a trial on an $l\times l$ torus. Split its vector into pieces $x_b$ by assignments on the outermost ring of sites, including both ends of every periodic wrap edge. The pieces are orthogonal and their number $M$ is at most $2^{4l}$. By applying Cauchy–Schwarz to the sum of $T^{1/2}x_b$, we obtain $x^*Tx\le M\sum_b x_b^* T x_b$. Thus one nonzero piece retains at least $1/M$ of the Rayleigh quotient. Conditioning physical sites does not increase bond dimension. Tile a larger $L\times L$ torus with these pinned pieces, fixing any leftover strips to plus. The product is an open MPS of the same maximum bond dimension by chain concatenation. Every deleted wrap edge and every new intertile edge has both endpoints fixed, so the induced transfer change for those edges is a scalar even for signed trial states. Their count is $O(L^2/l)$, and leftover sites cost $O(lL)$ in log weight. Taking the supremum on the small torus gives
$$
 \liminf_{L\to\infty}P_D(L)\ge P_D(l)-C/l .
$$
Send $l$ to infinity along a maximizing subsequence. For a closing virtual bond, the lower and upper bounds still hold for the liminf and limsup of the loss respectively. This proof of the limit uses the open-chain convention.

### A tree does not by itself remove the obstruction

The lower bound also holds for tree tensor networks of fixed maximum degree $b$ with one physical spin per leaf and every virtual dimension at most $D$. Root the tree and accumulate groups from the leaves. Whenever at least $s$ unassigned leaves have accumulated at a nonroot vertex, cut the edge to its parent and set aside that component. Each child contributes fewer than $s$ leaves, so a completed component has at most $bs$. The root remainder satisfies the same upper bound. Take $s=\lfloor w^2/b\rfloor$ for sufficiently large $w$. There are at most $N/s$ cuts, the components have at most $w^2$ physical spins each, and assigning either label to each component makes the cut rank at most $D^{N/s}$. Apply [Section 5 of the product-state proof](Product.md#5-arbitrary-orderings-of-a-chain), replacing its chain rank cost by $O_b(N\log D/w^2)$. Bounded-degree trees thus obey the same lower order, and a path with a physical leaf attached at each vertex realizes the MPS upper order for degree at least three.

## Computation and references

At $K=0.221654626$, $h=0$, the $4\times4$ normalized Perron vector across two rows versus two rows has largest squared singular value about $0.79216535$. A direct floating-point SVD gives minimum ranks $42,105,172$ at relative errors $10^{-2},10^{-3},10^{-4}$. At the last tolerance the separate propagation problem for $T^4$ needs rank 29 across the two end layers ([Periodic.md](extensions/Periodic.md)). The flattenings, matrix sizes and targets differ. The numerical values illustrate the distinction. They are not used to infer an asymptotic law. The exponent $-\log q$ in (2) here is only about $0.00115$, so this bound is far from sharp at small sizes.

* F. Verstraete, M. M. Wolf, D. Pérez-García and J. I. Cirac, [Criticality, the area law, and the computational power of projected entangled pair states](https://arxiv.org/abs/quant-ph/0601075), for the context of coherent classical Gibbs states and spatial tensor networks.
