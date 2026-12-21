# Free slabs in a nonzero uniform field

For all finite $K\ge0$ and $h\ne0$ the free-slab finite difference has an elementary exponential error bound. Its exponent is explicit and independent of temperature. We use only the Lee–Yang circle theorem and locality of low-order coefficients.

Let $Z_{q,L}$ be the partition function on a free $L\times L\times q$ box with weights $\exp(K\sum_{i\sim j}\sigma_i\sigma_j+h\sum_i\sigma_i)$. Put $N=L^2$, $z=e^{-2|h|}$, and
$$
 b_{q,L}=N^{-1}\log(Z_{q+1,L}/Z_{q,L}),\qquad
 p_{\rm cyl}(L)=\lim_{q\to\infty}\frac{\log Z_{q,L}}{qN}.
$$
The transfer convention assigns half the in-plane interactions and half the site fields to each neighbouring step. In particular $Z_{q,L}=d^\mathsf{T}T^{q-1}d$, with $d(s)=\exp[(K\sum_{i\sim j}s_i s_j+h\sum_i s_i)/2]$, $T_{st}=d(s)e^{K s\cdot t}d(t)$. This transfer is positive semidefinite. Log-convexity gives $b_{q,L}\le p_{\rm cyl}(L)$.

**Bound.** For every integer $q\ge1$,
$$
 0\le p_{\rm cyl}(L)-b_{q,L}
 \le (2q+2)\sum_{k=q}^{\infty}\frac{z^k}{k}
 \le \frac{2(q+1)}q\frac{z^q}{1-z}.
 \tag{1}
$$
The same inequalities hold for the bulk pressure $p(K,h)$ and $b_q=\lim_{L\to\infty}b_{q,L}$, by the surface-to-volume comparison. The field enters (1) through $z$, so this particular bound deteriorates as $h$ tends to zero.

## The coefficients lost at the two ends

Take $h>0$ by spin reversal. With $E_q$ the number of bonds, factor
$$
 Z_{q,L}=e^{K E_q+h q N} P_q(z),\qquad
 P_q(z)=\sum_{U\subseteq V_q}z^{|U|}e^{-2K|\partial U|},
$$
where $V_q$ denotes the sites and $\partial U$ the edges between $U$ and its complement in the finite graph. In particular $E_q=q\,2L(L-1)+(q-1)N$ is affine in $q$.

The roots of $P_q$ lie on the unit circle by Lee–Yang [1]. Since $P_q(0)=1$, define $a_{q,k}=N^{-1}[z^k]\log P_q(z)$ using the branch at zero. Expanding the logarithm for each root gives
$$
 |a_{q,k}|\le q/k. \tag{2}
$$

For each fixed $k$, $a_{q,k}$ is affine in $q$ for $q\ge k+1$. To verify this, replace $z^{|U|}$ by $\prod_{i\in U}z_i$. The coefficient of a degree-$k$ monomial in the logarithm depends only on its support and the number of edges from each support vertex to the exterior. Indeed set all other variables to zero. The reduced polynomial then factors over the connected components of the support, since the exterior spins are fixed plus. Any monomial involving more than one component has zero coefficient in the logarithm. A connected support has at most $k$ sites, and therefore spans some $s\le k$ consecutive layers.

Fix its positions in the transverse square and its depth coordinates up to translation, including the monomial powers. As soon as $q>s$, exactly one placement touches the first layer, one touches the last, and the remaining $q-s-1$ touch neither. Each placement type has a constant coefficient independent of $q$. This includes supports on the lateral faces because their transverse positions were fixed. Summation proves the affinity. The coefficient argument is formal, so it also accounts for repetitions of a site in products contributing to the logarithm.

Write $a_{\infty,k}=\lim_{q\to\infty} a_{q,k}/q$ for the slope. By (2) its magnitude is at most $1/k$ and
$$
 a_{q+1,k}-a_{q,k}=a_{\infty,k}\qquad (k<q). \tag{3}
$$
Dominated convergence applies to the power series of the pressure per site because $z<1$. Its linear ground-state part has exactly the same slope as in the finite difference. Equations (2) and (3) leave only $k\ge q$ in the error, with absolute coefficients at most $(1+q+q+1)/k$. This gives (1). The proof also works for a fixed periodic transverse graph, replacing the in-plane edge count accordingly.

## A two-dimensional representation

For $x_n=T^n d$, the pressure from its Rayleigh quotient is $b_{2n+1,L}$. The $n+1$ spins per column define a projected entangled pair state with virtual dimension $2^{n+1}$, using one two-valued bond per depth per transverse edge. The external field changes only the local weights. Thus with $n=\lfloor\log_2 D\rfloor-1$, equation (1) gives
$$
 p(K,h)-b_{2n+1}=O_h(D^{-4|h|/\log 2}).
$$
The bound holds at fixed nonzero field even for $K>K_c$. It controls the representation error. Evaluating the network separately requires a two-dimensional contraction.

## Reference

1. T. D. Lee and C. N. Yang, [Statistical Theory of Equations of State and Phase Transitions. II. Lattice Gas and Ising Model](https://doi.org/10.1103/PhysRev.87.410), Physical Review 87, 410 (1952).
