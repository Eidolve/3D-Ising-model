# A pressure bound for a two-dimensional boundary state

This note compares two variational families for the **same** transfer matrix and the **same** error in pressure per lattice site. Let $0<K\le K_c$ and $h$ be finite. Constants below may depend on these parameters. No scaling assumption from a recent preprint is needed.

An MPS joins the spins of one layer along a single chain. A projected entangled pair state (PEPS) here has one site tensor per spin with a virtual edge along each nearest-neighbour bond of the square layer. The tensors can be site dependent. Write $P_D^{\rm square}(L)$ for the supremum of $L^{-2}\log(x^*Tx/x^*x)$ over such nonzero states with every virtual dimension at most $D$, for the symmetric periodic transfer in [Layer.md](Layer.md).

Our proposed bound is
$$
 0\le \limsup_{L\to\infty}
 [p_{\rm cyl}(L)-P_D^{\rm square}(L)]
 \le \frac{C}{(1+\log D)^2}.
 \tag{1}
$$

Together with the lower bound in [Layer.md](Layer.md), this separates the two representations as $D$ grows. The comparison concerns representability at fixed maximum virtual dimension. It does not compare arithmetic work. A PEPS can have more parameters per site and can be much harder to contract.

## 1. From a reflected spin pair to a boundary assignment

First work on a finite **free** square layer of $N$ spins with transfer $T$, including bounded side fields if desired. Put $A=T/\lambda$, where $\lambda$ is the top eigenvalue, and let $v$ be the positive unit eigenvector. For $n\ge1$ define
$$
 G(2n)=\langle \sigma_0\sigma_{2ne_3}\rangle_{\mathbb Z^3,K,0}.
$$

Decompose $v=A^n v=\sum_s v_s A^n e_s$ into the boundary assignments at depth $n$. Equation (2) of [Hierarchical.md](Hierarchical.md) applied to this whole plane gives
$$
 \sum_s v_s\|A^n e_s\|_2\le \exp(CN G(2n)).
 \tag{2}
$$
In detail, apply the finite-slab argument to $A^n z_m$ with $z_m=A^m d/\|A^m d\|_2$ and take $m\to\infty$. Each spin and its reflection are separated by $2n$. The covariance bound in the proof there is $G(2n)$ before the infrared estimate is used. There are exactly $N$ splits on each branch. The Perron limit is taken in finite dimension. The square has free lateral edges throughout this argument.

For a boundary drawn from the equilibrium row law $\pi_s=v_s^2$, the normalized column $y_s=A^n e_s/\|A^n e_s\|_2$ has overlap
$$
 c_s=\langle y_s,v\rangle=v_s/\|A^n e_s\|_2.
$$
Thus (2) is $\mathbb E_\pi c_s^{-1}\le\exp(CN G(2n))$. Another $n$ transfers yield $x_s=T^{2n}e_s$. The spectral log-convexity estimate in [Hierarchical.md](Hierarchical.md) gives
$$
 \frac{x_s^* A x_s}{x_s^* x_s}
 \ge \|A^n y_s\|_2^{1/n}\ge c_s^{1/n}.
$$

Consequently the expected loss per site is at most $C G(2n)/n$ by Jensen's inequality. More precisely, for $u\ge0$,
$$
 \Pr_{s\sim\pi}\left[
 \frac1N\log\frac{\lambda\,x_s^*x_s}{x_s^*Tx_s}
 > \frac{C G(2n)}n+\frac{u}{nN}\right]\le e^{-u}.
 \tag{3}
$$
This follows from Markov's inequality for $1/c_s$. In particular there is at least one assignment with loss at most $C G(2n)/n$. It can be specified without $v$: maximize $(T^{4n+1})_{ss}/(T^{4n})_{ss}$ over the finite set of assignments. Searching the entire set is costly, and (3) gives no efficient sampler for $\pi$.

## 2. Counting virtual dimensions

For any $q\ge1$, $T^q e_s$ is a sum over $q-1$ intermediate layers and has a fixed bottom row. The vertical interactions at each position are local to its column. The bottom in-plane weight is a scalar. The remaining horizontal edges comprise $q-1$ full-strength interactions and one half-strength interaction per neighbouring pair of columns. For either strength $a$, one can split
$$
 e^{a\sigma_i\sigma_j}=\sum_{b=\pm1}\mathbf{1}_{\sigma_i=b}e^{ab\sigma_j}.
$$
Thus a single virtual edge records $q$ bits, at most $2^q$ states. All local entries in this construction are nonnegative. This gives a square PEPS for $x_s$ with $D\le2^{2n}$.

Now tile a large periodic layer by free squares of side $w$ with pinned plus seams as in the end of [Hierarchical.md](Hierarchical.md). Use an assignment separately on each block and a product vector on the seams. The extra edges have dimension one. The cost of the seams is at most $C(1/w+w/L)$. First send $L$ to infinity, then $w$ to infinity for fixed $n$. This avoids applying a free-lattice infrared estimate directly on a torus. Therefore
$$
 \limsup_{L\to\infty} [p_{\rm cyl}(L)-P_{2^{2n}}^{\rm square}(L)]\le C G(2n)/n.
$$
The classical pointwise estimate $G(2n)\le C/n$ proves (1) after taking $n=\lfloor(\log_2 D)/2\rfloor$ and adjusting constants at small $D$. For $K<K_c$, exponential decay of $G$ gives an upper bound $C D^{-b}/(1+\log D)$ for some $b>0$. If one has a stronger bound $G(2n)\le Cn^{-1-\eta_*}$, the power of $1+\log D$ in (1) increases to $2+\eta_*$. This last implication is conditional.

## 3. Choosing the boundary without the stationary law

Take $u=T^{n+n^2}d$ on a finite free square of $N$ sites. Its Rayleigh loss in logarithmic units is at most $CN/n^2$ by the Perron overlap and log-convexity argument in [Hierarchical.md](Hierarchical.md). Split $u$ at depth $n$ by its boundary spins. The sum of the log norm costs is at most $CN G(2n)$. Retain the better child after each binary split, using the ratio $\|T^n u_a\|/\|u_a\|$. Applying the selection inequality with $k=n$ gives a final trial proportional to $T^{2n}e_s$, with loss per site at most $C/n^2+C G(2n)/n$. The $N$ decisions require no Perron vector or exact value of $K_c$. At $h=0$ [a free lower boundary](Free.md) gives an explicit alternative without any of these decisions.

## 4. A finite experiment that distinguishes two questions

[columns.py](../layers/columns.py) exhausts pinned boundary assignments up to square symmetries, translations and global spin reversal. It also evaluates the unpinned trial $T^q d$ using the usual half-layer vector $d$. The code uses periodic $L=3,4$ at $K=0.221654626,h=0$. This is a small-width comparison of trial families. It is not a measurement of the asymptotic rate (1).

For the $4\times4$ torus there are 433 orbits. The losses below are relative to the pressure of the same infinite cylinder, in natural-log units per site.

| Depth $q$ | Best single assignment | Aligned assignment | Free boundary |
|---:|---:|---:|---:|
| 2 | 0.00057215 | 0.0077517 | 0.000027521 |
| 4 | 0.0000031101 | 0.0025634 | 0.00000022380 |
| 8 | $2.045\times10^{-10}$ | $2.138\times10^{-4}$ | $1.479\times10^{-11}$ |

A checkerboard assignment attains the numerical optimum at those three depths. Retaining a free boundary works better in this experiment. The free vector includes one extra horizontal layer, so its direct bond count can be twice that of a pinned column at equal depth. Boundary choice changes the finite problem even when the bulk Gibbs law is unchanged. Nothing in (3) establishes optimality of a particular boundary pattern. Floating-point outputs for the two widths are in [columns.csv](../layers/columns.csv).

[greedy.py](../layers/greedy.py) applies the sequential choice to the same small periodic examples. Compare [greedy.csv](../layers/greedy.csv) at the same upper bound on virtual dimension. For instance, at $L=4$ and $D=16$, a depth-four greedy pinned trial loses $7.80\times10^{-6}$, the best depth-four pinned trial loses $3.11\times10^{-6}$, and the depth-three free trial loses $2.48\times10^{-6}$. The free state also improves the same-cap loss at the other seven sampled pairs of width and dimension. This finite observation suggests keeping the extra summed boundary spin. It does not establish ordering for other widths or couplings.

## Background

* J. Ding, J. Song and R. Sun, [A new correlation inequality for Ising models with external fields](https://arxiv.org/abs/2107.09243), Corollary 1.3.
* H. Duminil-Copin and R. Panis, [New lower bounds for the (near) critical Ising and $\varphi^4$ models’ two-point functions](https://arxiv.org/abs/2404.05700), equation (1.6).
* H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://arxiv.org/abs/1502.03050), exponential decay below critical coupling.
