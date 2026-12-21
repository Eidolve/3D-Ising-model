# A hierarchical trial state for the cubic Ising transfer matrix

**Claim and scope.** Consider the nearest-neighbour ferromagnet on the simple cubic lattice at fixed dimensionless coupling $0<K\le K_c$ and fixed finite field $h$. For the standard symmetric transfer between $L\times L$ periodic layers, let $p_{\rm cyl}(L)=L^{-2}\log\lambda_L$, where $\lambda_L$ is the Perron eigenvalue. Let $P_D(L)$ be the supremum of
$$
 p_x=L^{-2}\log\frac{x^*T_Lx}{x^*x}
$$
over nonzero matrix product states (MPS) of maximum bond dimension $D$, with one physical spin per site, arbitrary ordering and arbitrary site-dependent tensors. Open chains suffice for the construction. We prove the upper bound
$$
 \boxed{\displaystyle
 \limsup_{L\to\infty} [p_{\rm cyl}(L)-P_D(L)]\le\frac{C}{1+\log D}.}
$$
All constants may depend on $K,h$. The proof includes the critical coupling. It uses the classical pointwise infrared estimate and the comparison of covariances with and without fields. It does not require a strictly positive anomalous exponent, summability of critical correlations along a line, or a quantitative estimate on the plus-boundary magnetization. The construction establishes representability. It does not give a fast algorithm for finding the tensors.

**Idea.** A cut through a flat wall of width $w$ at depth $t$ costs up to $Cw/t$ in the logarithm of the nuclear norm. Summing this estimate to depth $w$ gives $O(w\log w)$. We instead fix a sparse set of spins, dividing deeper layers into progressively smaller squares. The key is to choose their values from deep to shallow. A contraction propagated a distance comparable to $t$ turns each $O(1/t)$ loss of log norm into an $O(1/t^2)$ loss of log Rayleigh quotient. The remaining cost of a spatial cut then sums to $O(w)$.

## 1. Transfer and two elementary estimates

Use a square of side $w$ with free lateral edges and bounded fields $h_i$ that are constant in the transfer direction. This includes the side fields introduced later by fixing neighbouring spins. Write
$$
 d(s)=\exp\left(\frac K2\sum_{\langle i,j\rangle}s_i s_j+
                 \frac12\sum_i h_i s_i\right),\qquad
 T_{st}=d(s)e^{K s\cdot t}d(t),\qquad A=T/\lambda
$$
where $\lambda$ is the Perron eigenvalue of this block transfer. All in-plane edges are counted once. The symmetric matrix $T$ is positive definite as a diagonal congruence of the tensor product of two-by-two positive definite matrices. Put
$$
 \mathcal E(u)=-\log\frac{u^*Au}{u^*u}
$$
for nonzero $u$. This is loss in log Rayleigh quotient for the whole block, before division by $w^2$.

### Choosing one assignment

Suppose $u=\sum_a u_a$ is a finite sum with $\sum_a\|u_a\|_2\le e^B\|u\|_2$. For any integer $k\ge1$ there exists an $a$ with $u_a\ne0$ and
$$
 \mathcal E(A^k u_a)\le \mathcal E(u)+B/k. \tag{1}
$$
Indeed the triangle inequality gives some $a$ with
$$
 \frac{\|A^k u_a\|_2}{\|u_a\|_2}
 \ge e^{-B}\frac{\|A^k u\|_2}{\|u\|_2}.
$$
For any $b\ne0$, the sequence $b^*A^i b$ is a positive log-convex sequence by the spectral theorem. Its consecutive ratios are nondecreasing, so
$$
 \frac{b^*Ab}{b^*b}
 \le \left(\frac{\|A^k b\|_2}{\|b\|_2}\right)^{1/k}
 \le \frac{(A^k b)^* A(A^k b)}{\|A^k b\|_2^2}.
$$
Apply these two inequalities to $u$ and $u_a$, respectively. This proves (1).

When a branch is an assignment of many spins, the choice can be made one spin at a time. Retain the child with the larger $\|A^k u_a\|/\|u_a\|$ at each split. Each decision loses at most that split's contribution to $B$ in the log ratio by the triangle inequality. The estimates below hold uniformly over the earlier pins. The scalar normalization of $T$ cancels from the comparison. Each individual decision uses four positive doubled-slab contractions and may still be expensive.

### The cost of splitting a slab by pins

Use depths $0,\ldots,H$, with depth zero at the physical layer. At a measurement layer $m$, let $u$ be the amplitude obtained by summing over layers deeper than $m$, with final vector $d$ at $H$ and any preassigned spins strictly deeper than $m$. This equals $T^{H-m}d$ with diagonal projections onto the preassigned values inserted at their layers. The in-plane weights at $m$ are half strength. In the interior and at $H$ they are full strength. Common positive multiplicative constants are immaterial.

For any further set $F$ of unassigned sites at depths $t\ge m$, split this amplitude as a sum $u=\sum_a u_a$ over the assignments of $F$, with pins at depth $m$ acting by restriction. Then
$$
 \sum_a \|u_a\|_2\le
 \exp\left(C\sum_{(i,t)\in F}\frac{1}{1+t-m}\right)\|u\|_2. \tag{2}
$$

To prove (2), split one spin at a time, $u=u_++u_-$. At depth $m$ the children are orthogonal. For $t>m$, the array
$$
 J_{ab}=\langle u_a,u_b\rangle/\|u\|_2^2
$$
is the joint law of the spin and its reflected copy in a slab doubled across layer $m$. The common layer has the full original in-plane weights. All earlier pins are reflected on the other half. Delete the pinned sites and include their induced fields on the remaining sites. Writing $p=J_{++}+J_{+-}$, reflection gives equal marginals and
$$
 \gamma=4(J_{++}-p^2)=4(J_{--}-(1-p)^2)
$$
for the spin covariance. By positive association, Ding–Song–Sun Corollary 1.3, then the zero-field Griffiths inequality on completing the lattice, and finally the standard three-dimensional infrared bound [1,2],
$$
 0\le\gamma\le \langle\sigma_0\sigma_{2(t-m)e_3}\rangle_{K,0}
 \le C/(t-m).
$$
Bounded degree and bounded fields put $p$ in a fixed compact subset of $(0,1)$, uniformly in the pins. Thus
$$
 \frac{\|u_+\|_2+\|u_-\|_2}{\|u\|_2}
 =\sqrt{p^2+\gamma/4}+\sqrt{(1-p)^2+\gamma/4}\le 1+C\gamma.
$$
Multiplying the bounds down the assignment tree gives (2).

## 2. Choosing nested separators from deep to shallow

Take $w=4^J$, $J\ge1$, and $H=4w$. Set
$$
 r_j=4^j,\qquad m_j=r_j/2 \quad(1\le j\le J),\qquad m_0=0.
$$
For $j=1,\ldots,J$, call the integer depths $r_j\le t<4r_j$ band $j$. Include the bottom layer $t=H$ in band $J$. At each layer in band $j$ divide the square into $2^j\times 2^j$ aligned dyadic tiles of side $s_j=w/2^j$. Select one endpoint of each horizontal lattice edge joining distinct tiles, using the same choice throughout the band. Here horizontal means any edge within a layer. Let $F_j$ be the union of the selected sites. Their eventual pinning removes all direct interactions between free spins in different tiles at those depths. Since each layer has $2w(2^j-1)$ intertile edges,
$$
 |F_j|\le Cw 2^j r_j.
$$

Initially the measurement plane is $m_J=w/2$ and the amplitude is $u=T^{H-m_J}d$. Its loss satisfies $\mathcal E(u)\le Cw$. To see this, for the positive unit Perron vector $v$, the entries of $d/\|d\|_2$ are all at least $e^{-Cw^2}$, so $\|A^k d\|_2/\|d\|_2\ge |\langle v,d/\|d\|_2\rangle|\ge e^{-Cw^2}$ with $k=H-m_J$. Apply the second log-convexity inequality of Section 1.

Proceed for $j=J,J-1,\ldots,1$. At stage $j$ the amplitude $u$ is measured at $m_j$. All earlier pins have depths at least $4r_j$. Split $u$ by the assignments of $F_j$. Since $t-m_j\ge r_j/2$ on $F_j$, equation (2) gives $B_j\le Cw2^j$ in (1). Set $k_j=m_j-m_{j-1}\ge 3r_j/8$. By (1), select a single assignment with
$$
 \mathcal E(T^{k_j}u_a)\le\mathcal E(u)+Cw 2^j/r_j.
$$
Retain these pins and move the measurement plane to $m_{j-1}$. The new amplitude is exactly $T^{k_j}u_a$ because no pins have yet been imposed between the two measurement planes. At the next step we are free to split that amplitude again, including sites already summed over. Both estimates were uniform in all previously retained assignments.

After the last stage, the amplitude $y$ on the physical top has
$$
 \mathcal E(y)\le Cw\left(1+\sum_{j=1}^J\frac{2^j}{4^j}\right)\le C_1w. \tag{3}
$$
One assignment has been chosen globally for the whole vector. These pins will be the same for every spatial cut.

## 3. All prefix cuts of the resulting state

Order the physical sites recursively by the four quadrants of each square, continuing down to side one. Every dyadic tile is a contiguous interval. For a prefix $S$, label each site throughout the slab by membership of its horizontal coordinate in $S$ or its complement. Vertical bonds always join like labels.

At a depth in band $j$, all horizontal edges between tiles already have a pinned endpoint. At most one tile of side $s_j$ contains both labels. Inside it the total number of edges across the labels is less than $4s_j$. Indeed, the two middle lines of a square of side $s$ account for at most $2s$ edges, and at most one of the four child squares can still contain both labels. Sum over successive halves. At $0\le t<4$ the same argument uses the whole side $w$.

Choose one endpoint of every remaining mixed edge with both ends free, and split $y$ into branches by the values at those sites. After this conditioning every free connected component carries a single label, so each branch is a rank-one matrix across $S|S^c$, including any indicator factors for pins on the top layer. There are no paths around a separator via a change of depth, since all free edges now join like labels. By (2) with $m=0$ the sum of the Euclidean norms of these branches is bounded by
$$
 \|y\|_2\exp\left(Cw+C\sum_{j=1}^J
 s_j\sum_{t=r_j}^{4r_j}\frac1{1+t}\right)
 \le e^{C_2w}\|y\|_2. \tag{4}
$$
The inner sum is uniformly bounded. For a rank-one matrix its nuclear norm equals its Frobenius norm, so (4) bounds the nuclear norm of the normalized $y$ at every prefix. The auxiliary splits in this paragraph only prove the norm bound. They do not change $y$.

## 4. Truncation and pressure

At any prefix, the sum of squared singular values of normalized $y$ beyond the first $D$ is at most $e^{2C_2w}/D$ by (4). Successive singular value truncations give an open MPS with squared error at most $w^2e^{2C_2w}/D$ [3]. The matrix at each step is a left contraction of the original prefix matrix by the adjoint of an isometry, so its best rank-$D$ residual cannot increase. The discarded components are orthogonal by nesting of the retained left spaces.

Choose $D\ge e^{C_3w}$ so the Euclidean error after normalizing the MPS is at most $e^{-C_1w}/4$. For the contraction $A$ the change of Rayleigh quotient on two unit vectors is at most twice their Euclidean distance. Thus by (3) the trial quotient is at least $\lambda e^{-C_1w}/2$. This proves the block log loss $O(w)$.

Finally, tile the periodic top layer by square interiors of side $w$, separated by one pinned plus row and column per period $w+1$. Pin the leftover strips too. This costs a fraction $O(1/w+w/L)$ of the sites. The principal submatrix of $T_L$ on states satisfying these pins is a scalar times a tensor product of block transfers with bounded induced side fields. Its pressure loss relative to the original cylinder is at most $C(1/w+w/L)$. Indeed on a cylinder with periodic length, assigning all designated spins plus loses at most $\log 2+12K+2|h|$ in log partition function per designated spin by bounding the energy change and counting preimages. Send the length to infinity.

Use the block trial vectors in that subspace. Their tensor product with the pinned site vectors is an MPS with the same maximum bond dimension by concatenation. The remaining pressure loss is at most $C/w$ from the block Rayleigh estimate. For large $D$, choose the largest $w=4^J$ with $C_3w\le\log D$. Then $w$ is comparable to $\log D$. Send $L$ to infinity. A change of constant handles bounded $D$, for example by using the all-plus state.

## References

1. J. Ding, J. Song and R. Sun, [A new correlation inequality for Ising models with external fields](https://arxiv.org/abs/2107.09243), Corollary 1.3.
2. H. Duminil-Copin and R. Panis, [New lower bounds for the (near) critical Ising and $\varphi^4$ models’ two-point functions](https://arxiv.org/abs/2404.05700), equation (1.6), for the classical pointwise infrared estimate from reflection positivity and lattice monotonicity.
3. I. V. Oseledets, [Tensor-train decomposition](https://doi.org/10.1137/090752286), SIAM J. Sci. Comput. 33 (2011), for successive SVD truncation.
