# Free slabs, reflected covariances and a two-dimensional trial state

## Result

At zero external field, fix $0<K\le K_c$ in the nearest-neighbour ferromagnetic Ising model on the simple cubic lattice. Write $G_K(r)=\langle\sigma_0\sigma_{r e_3}\rangle_{K,0}$ for the infinite-lattice free two-point function along the transfer direction. Let $Z_{q,L}$ denote the partition function on an $L\times L\times q$ box with all surfaces free. Define the reduced pressure per site $p(K,0)$ in the bulk, and set
$$
 f_q=\lim_{L\to\infty}L^{-2}\log Z_{q,L},\qquad b_q=f_{q+1}-f_q .
$$
The normalization of $f_q$ is per unit area. The usual surface-to-volume comparison gives existence for each fixed thickness. Then $b_q$ increases to $p(K,0)$ and for any integers $m\ge1$, $q\ge2m+1$,
$$
 \boxed{\displaystyle
 0\le p(K,0)-b_q\le
 \frac{2K\sqrt{G_K(2m)G_K(2m+2)}}{q-2m}.}
 \tag{1}
$$
In particular, at criticality the classical pointwise bound $G_K(r)\le C/r$ yields $p(K,0)-b_q\le C'/q^2$ by taking $m=\lfloor q/4\rfloor$ for $q\ge4$. The ordinary slab pressure $f_q/q$ contains a surface term of order at most $1/q$. The finite difference cancels the leading surface contribution.

The trial state giving $b_{2n+1}$ is the **free slab** of depth $n$ above a physical layer. It has an explicit two-dimensional tensor representation with bond dimension at most $2^{n+1}$, so its per-site variational error is $O((\log D)^{-2})$ for available bond dimension $D$. There is no boundary assignment to optimize. Contraction of the resulting two-dimensional network can still be expensive.

[Mixed caps](SlabBounds.md) give a computable upper endpoint as well. Under additional critical lattice estimates the rate for the free trial sharpens to cubic decay.

## 1. A finite cylinder and its surface term

Work first with a free square cross-section $S$ of side $L$, $N=L^2$. With the sum over in-plane edges counted once, put
$$
 d(s)=e^{(K/2)\sum_{\langle i,j\rangle\subset S}s_i s_j},
 \qquad T_{st}=d(s)e^{K s\cdot t}d(t).
$$
This matrix is symmetric positive definite by the tensor product of the two-state bond matrices and the positive diagonal factors. Let $v$ be its positive unit Perron vector and $\lambda$ its top eigenvalue. Suppress $L$ in $Z_q=d^\mathsf{T}T^{q-1}d$.

The spectral representation of $Z_q$ as a sum of nonnegative multiples of powers of positive eigenvalues gives log-convexity. Thus
$$
 \delta_q=\log\lambda-\log(Z_{q+1}/Z_q)
$$
is nonnegative and nonincreasing. Since $\lambda^{1-q} Z_q\to(v^\mathsf{T}d)^2$, for $x_m=T^m d$ we have the exact identities
$$
 \begin{aligned}
 \sum_{q=2m+1}^\infty\delta_q
 &=\log Z_{2m+1}-2m\log\lambda-2\log(v^\mathsf{T}d)\\
 &=-2\log\frac{v^\mathsf{T}x_m}{\|x_m\|_2}=:2g_m.
 \end{aligned}
 \tag{2}
$$
The coefficient $2\log(v^\mathsf{T}d)-\log\lambda$ is the thickness-independent surface term in $\log Z_q-q\log\lambda$ at fixed $L$. Formula (2) expresses the residual exactly as a fidelity loss.

## 2. Bounding the fidelity by a reflected pair

Fix $m\ge1$ and a finite depth $H\ge m+1$. Number the layers in a half-slab $0,\ldots,H$, with $0$ the central layer. Use the same half in-plane weight $d$ at the center as in the transfer matrix and full in-plane weights at every other layer. Let $F_a$ be the amplitude on layer 0 obtained by summing over all deeper spins with the vertical bonds joining layers $m$ and $m+1$ weakened to $aK$, $0\le a\le1$. Equivalently,
$$
 F_a=T^m T_a T^{H-m-1} d,
 \qquad (T_a)_{st}=d(s)e^{aK s\cdot t}d(t).
$$
Then $F_1=T^H d$ and $F_0$ is a positive scalar multiple of $x_m$, since $T_0=dd^\mathsf{T}$. The inner product $W(a,b)=F_a^\mathsf{T}F_b$ is the partition function of two such half-slabs glued along layer 0. Their two half weights make the correct full central interactions.

By symmetry of $W$ and the fundamental theorem of calculus,
$$
 -\log\frac{F_1^\mathsf{T}F_0}{\|F_1\|_2\|F_0\|_2}
 =\int_0^1\left[\partial_1\log W(a,a)-\partial_1\log W(a,0)\right]da.
 \tag{3}
$$
The first derivative is partial with the other argument held fixed, even when evaluated on the diagonal. Its expression is $K$ times the sum of the $N$ varying upper bond expectations.

For one such upper bond $(i,j)$ at depths $m,m+1$, condition the symmetric system $(a,a)$ on all central spins $\tau$. Let $M_i(\tau),M_j(\tau)$ be the conditional means in the upper half. Given $\tau$, the upper system is a ferromagnet with boundary fields from those spins. Ding–Song–Sun Corollary 1.3 [1] gives
$$
 \langle\sigma_i\sigma_j\rangle_{a,a}
 \le \langle\sigma_i\sigma_j\rangle_{\rm upper,free}
       +\mathbb E_{a,a}[M_i(\tau)M_j(\tau)] ,
$$
where the free upper graph consists of layers $1,\ldots,H$ with the same weakened upper bonds and zero fields. It is a subgraph of the zero-field system $(a,0)$. Griffiths' inequality bounds its pair by $\langle\sigma_i\sigma_j\rangle_{a,0}$.

Write $i^*,j^*$ for the reflected sites. Given $\tau$, the two halves in $(a,a)$ are independent with identical laws under reflection. Hence
$$
 \mathbb E_{a,a} M_i(\tau)^2=\langle\sigma_i\sigma_{i^*}\rangle_{a,a}
 \le G_K(2m),\qquad
 \mathbb E_{a,a} M_j(\tau)^2\le G_K(2m+2),
$$
where the last inequalities restore the missing and weakened bonds in the ordinary lattice. Cauchy–Schwarz now bounds the bond expectation difference by $\sqrt{G_K(2m)G_K(2m+2)}$. Sum over the $N$ bonds and integrate in (3). For fixed $L,m$, let $H\to\infty$ so that $F_1/\|F_1\|_2\to v$ while $F_0/\|F_0\|_2=x_m/\|x_m\|_2$. We obtain
$$
 \boxed{\displaystyle g_m\le K N\sqrt{G_K(2m)G_K(2m+2)}.}
 \tag{4}
$$

## 3. From the surface term to pressure and tensor dimension

Since $\delta_q$ is nonincreasing, $(q-2m)\delta_q\le2g_m$ for $q\ge2m+1$. This proves the finite-width version of (1) with $N^{-1}\log\lambda$ and $N^{-1}\log(Z_{q+1}/Z_q)$ in place of the two bulk quantities. Send $L\to\infty$ at fixed $q,m$. The infinite-cylinder pressure tends to the bulk pressure by the ordinary surface-to-volume bound, which proves (1). The classical estimate invoked after (1) is given in [2, equation (1.6)]. In the subcritical regime exponential decay gives exponential convergence in $q$.

For $n\ge1$ the state $x_n$ has Rayleigh quotient $Z_{2n+2}/Z_{2n+1}$. To represent $x_n$ as a projected entangled pair state (PEPS), use one tensor per horizontal position. A column has $n+1$ spins, including the physical spin. The interaction between adjacent columns is a product of $n+1$ two-state matrices, one with coupling $K/2$ on the top and the other $n$ with coupling $K$. Factoring each two-state matrix through a two-valued index and grouping the indices gives virtual dimension at most $2^{n+1}$. The vertical interactions are local to each tensor. Sum over the deeper column spins. This is exactly $x_n$.

The same trial applies on a periodic layer by taking the virtual bonds across its two seams to have dimension one. The $2L$ restored horizontal bonds change each transfer entry by a factor between $e^{-2KL}$ and $e^{2KL}$. Since $x_n$ has positive entries, its pressure changes by at most $2K/L$. The same comparison applies to the Perron pressure. These seam costs vanish in the limit. Taking $n=\lfloor\log_2 D\rfloor-1$ for sufficiently large $D$ yields the stated two-dimensional bound.

## References

1. J. Ding, J. Song and R. Sun, [A new correlation inequality for Ising models with external fields](https://arxiv.org/abs/2107.09243), Corollary 1.3.
2. H. Duminil-Copin and R. Panis, [New lower bounds for the (near) critical Ising and $\varphi^4$ models’ two-point functions](https://arxiv.org/abs/2404.05700), equation (1.6).
