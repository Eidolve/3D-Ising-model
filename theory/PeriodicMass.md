# The exponential rate of the fully periodic box pressure

On the nearest-neighbour hypercubic Ising ferromagnet let $p_q^{\rm per}$ be the log partition sum per spin on the fully periodic cube of side $q\ge3$, and $p$ its infinite-volume limit. Write
$$
 k_h(j)=\langle\sigma_0;\sigma_{je_1}\rangle,\qquad
 \mu_h=\lim_{j\to\infty}-j^{-1}\log k_h(j).
$$
These correlations are connected. Both results below concern the **actual finite cube**, with no prior transverse-area limit.

* For fixed $K,h>0$ in any dimension $d\ge2$, using classical ferromagnetic Ising results and [Ott's ratio weak mixing, Corollary 1.2](https://arxiv.org/pdf/1905.12928#page=5),
  $$
  \boxed{\quad p_q^{\rm per}>p,\qquad
  \lim_{q\to\infty}-\frac1q\log(p_q^{\rm per}-p)=\mu_h.\quad} \tag{1}
  $$
* In dimension three at $K_c$, fix $t>0$, put $h=t/s_L$ in [Goel's magnetic normalization](https://hexagonmath.org/pdf/2612.03270v2#page=3), and denote the continuum gap by $\mathfrak m(t)$. Under the magnetic scaling and conditional odds inputs stated in [FilmMass.md](FilmMass.md), along any sequence $L\to\infty$, $q/L\to\infty$,
  $$
  \boxed{\quad -\frac Lq\log\!\left[q^3(p_q^{\rm per}-p)\right]\longrightarrow\mathfrak m(t).\quad} \tag{2}
  $$
  This uses recent preprints as hypotheses. The prefactor $q^3$ may be replaced by $L^3$, since $\log(q/L)=o(q/L)$.

The main difficulty for an upper bound is that counting the transverse eigenvalues costs $2^{q^{d-1}}$. A small second eigenvalue alone gives no useful trace bound at this aspect ratio. We bound the whole trace through a ratio of four endpoint weights and obtain the reverse inequality from a single low excitation.

## 1. Doubling one length

Let the transverse side lengths be any tuple in $\{q,2q\}^{d-1}$, with transverse volume $V$. Use the symmetric transfer $T$ across these periodic layers, with half the in-layer energy and half the uniform field on either side. Its eigenvalues satisfy $\lambda=\lambda_1>\lambda_2\ge\cdots>0$, since each single-bond transfer is positive definite at $K>0$ and the other factors are positive diagonal matrices. Write $S_q=\operatorname{tr}(T/\lambda)^q$. For this fixed transverse section the difference of the periodic pressures of lengths $q$ and $2q$ is
$$
 \frac{\log S_q-\tfrac12\log S_{2q}}{qV}.
$$
Since $1<S_{2q}\le S_q$, this quantity lies between $\log S_q/(2qV)$ and $\log S_q/(qV)$. Doubling the $d$ directions one at a time shows strict positivity of $p_q^{\rm per}-p_{2q}^{\rm per}$. Repeated doubling gives $p_q^{\rm per}>p$.

In the fixed-field argument take $L=1$, $a=0$ (singleton observations), and $m_*=\mu_h$. In the joint limit let $a=\lfloor\lambda_0 L\rfloor$ for a fixed small $\lambda_0>0$ as in [Goel, (6.3)](https://hexagonmath.org/pdf/2612.03270v2#page=14), and $m_*=\mathfrak m(t)$. Set $n=q/L$. We prove, uniformly in the above transverse rectangles, for each $\eta>0$ smaller than $m_*$ and all large $n$ (and all large $L$ in the joint limit),
$$
 c_\eta e^{-(m_*+\eta)n}\le \log S_q\le C_\eta e^{-(m_*-\eta)n}. \tag{3}
$$
It suffices to prove the lower bound for the all-$q$ transverse tuple. The one-direction formula then gives the lower bound for $q^d(p_q^{\rm per}-p)$ from the very first doubling. Summing the upper bounds over all subsequent doublings costs at most a constant factor, since the new $n$ doubles and the volume factor increases. This proves (1) and (2). One can dispense with the infinite-volume pressure entirely. With the **same field** at both sizes and $0<c<m_*$,
$$
 \frac{p_q^{\rm per}-p_{2q}^{\rm per}}{p_q^{\rm per}-p}
 =1-O_c(e^{-cn}).
$$
Indeed the tail at $2q$ divided by the lower estimate at $q$ is $O_\eta(e^{-(m_*-3\eta)n})$. Thus the pressure difference of two finite cubes has the same logarithmic rate as the original error.

## 2. From local observations to arbitrary endpoint weights

Use a cut cylinder with layers $0,\ldots,q$ and the given transverse periods. Up to positive row and column factors, the joint mass of the two endpoint configurations is $T^q(\sigma,\tau)$. We claim that for any $0<\alpha<m_*$,
$$
 \mathcal D_q:=
 \max_{\sigma,\sigma',\tau,\tau'}
 \left|\log\frac{T^q(\sigma,\tau)T^q(\sigma',\tau')}
 {T^q(\sigma,\tau')T^q(\sigma',\tau)}\right|
 \le C_\alpha e^{-\alpha n}. \tag{4}
$$
The proof permits arbitrary previously fixed spins on the two endpoint planes. No interior spins are pinned before the estimates below.

### Local bounds and the periodic geometry

In the fixed-field case each single-spin value has conditional probability bounded below by a positive constant depending on $K,h,d$, even given other spins. In the joint case the following replacement is essential. A patch of radius $a$ against any set at distance at least $10(a+1)$ has bounded density ratio, in the presence of arbitrary additional pins off the two sets. Indeed surround the patch by a cube of radius $4(a+1)$, clipped to the cylinder at either endpoint. For large $n$ this region does not wrap in any transverse coordinate. Condition on its outer neighbours. Inside we have a finite free subgraph with additional fields and pins. Compare the laws of the patch under different exterior assignments by allowing the adjacent layer of outer neighbours to vary in a free region, with arbitrary existing pins retained. [Huang, Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) bounds their ratios by a constant, since the relative clearance is fixed. Averaging over exterior assignments gives the desired bound. The same reasoning works for diameter $O(rL)$ and clearance $c rL$ at any fixed $r,c>0$ when $n$ is sufficiently large. It also applies during a reveal with earlier pins retained.

Fix an increasing observable $F$ of the right endpoint supported on one such patch, either its normalized all-plus indicator or the negative of its normalized all-minus indicator. The normalization is the probability in the cut cylinder with any previously fixed endpoint spins, so that $|EF|=1$. Only unpinned sites in the patch are tested. Write
$$
 u_j=\sup_{V} [E(F\mid V+)-E(F\mid V-)],
$$
where $V$ ranges over subsets of the unpinned spins of a radius-$a$ cube centred at height $j$, clipped to the cylinder. For fixed field take $F$ supported on one unpinned site. The preceding bounds imply $u_j\le C$ for $q-j\ge 12(a+1)$.

Fix $\alpha<\nu<m_*$. The interior two-shell argument of [FilmMass.md, Section 1](FilmMass.md) and its fixed-field replacement in Section 4 apply verbatim inside any unwrapped homogeneous neighbourhood. Thus there are $b,J$ fixed, $J>4b+20$, such that
$$
 u_j\le e^{-\nu b}\max_{|k-j|\le bL} u_k
 \qquad(\min(j,q-j)\ge JL). \tag{5}
$$
For clarity, the required approximation to the joint law of two inside patches in the joint limit can also be seen directly. Their union at separation $O(rL)$ fits in a cube of radius $L'=\lceil C rL\rceil$. The field is $t'/s_{L'}$ where $t'=t s_{L'}/s_L$ stays in a compact subinterval of $(0,\infty)$ for fixed $r$ by the zero-field estimates. [Goel, (1.2)](https://hexagonmath.org/pdf/2612.03270v2#page=3) applied at scale $L'$ gives a relative error tending to zero as $J\to\infty$ for every joint assignment after conditioning on the boundary at distance $\lfloor JL/2\rfloor$. Fix $r$ first, then $J$, then take $n$ large. This step allows the constants in the approximation to depend on $r$. It preserves the required $O(e^{-m_* r})$ local pin bound for this choice of $r$, even when the tested assignments are rare. In fixed field, positive-field uniqueness gives the needed convergence for fixed finite patches. The local separating shells do not wrap, and their smallest width is fixed before the aspect parameter $n$ grows.

### Closing the boundary estimate

Let $U=\max_{j<JL}u_j$. As in [FilmMass.md, (5)](FilmMass.md), a path of steps of size at most $bL$ must pay at least the distance to the end region divided by $bL$ in contraction steps. Thus
$$
 u_j\le e^{-\nu(j/L-J)} U + C e^{-\nu((q-j)/L-J)}
 \qquad(JL\le j\le q-JL).
$$
The first step out of this interval on the right leaves a distance at least $(J-b)L$ from the right endpoint, where the bounded-density estimate applies.

Fix small $\epsilon>0$ with $\nu(1-\epsilon)>\alpha$ and $j_0=\lfloor\epsilon q\rfloor$. Reveal that plane in $O(n^{d-1})$ patches of radius at most $a$. For any $V$ entering $U$, the normalized indicators of $V\pm$ have bounded conditional means throughout the reveal by the local bounds above. The expected absolute increment of the conditional mean of $F$ on each patch is at most $u_{j_0}$ by the FKG range argument of [Screening.md, Section 1](Screening.md). The plane separates, so the martingale covariance identity gives
$$
 U\le C n^{d-1} u_{j_0}.
$$
Substitution in the previous display permits absorption of $C n^{d-1}e^{-\nu(j_0/L-J)}$ for large $n$. This gives
$$
 U\le C_{\epsilon,J} n^{d-1}e^{-\nu(1-\epsilon)n}.
$$
The finite plane avoids any need for a lateral tail bound, even with arbitrary signed pins at the endpoints.

### Reassembling the endpoint configurations

Take a left patch $A$ and a right patch $B$, conditioning on any fixed assignments to the rest of the two planes. For each of the two extreme signs on $B$, its conditional probability given either extreme sign on $A$ divided by its unconditional probability in this pinned law differs from one by at most $U$. The absolute extreme log cross ratio is thus at most $8U$ for $U<1/2$. For arbitrary signs, the FKG lattice condition implies that the log ratio between the two extreme laws of $A$ obtained by pinning $B$ all plus or all minus increases in $A$. For any intermediate assignment on $B$ its log ratio against the minus law is increasing and its increase is bounded by that of the extreme ratio. Hence arbitrary absolute log cross ratios are at most twice the extreme range. This argument concerns conditional probabilities with the other pins already imposed.

Partition each face into $O(n^{d-1})$ patches. Change $\sigma$ to $\sigma'$ and $\tau$ to $\tau'$ patch by patch. The full log cross ratio is a double telescoping sum of the patch log cross ratios just bounded. The resulting polynomial in $n$ is absorbed by $\nu(1-\epsilon)-\alpha>0$, proving (4).

### Bounding the whole trace

Let $v$ be the positive Perron vector. Define the stochastic matrix
$$
 P(i,j)=\frac{T^q(i,j)v_j}{\lambda^q v_i}.
$$
Its log cross ratios are unchanged. In the ratio of two rows, the maximum divided by the minimum is at most $e^{\mathcal D_q}$, and the ratio brackets one by normalization. Thus $P(i,j)\le e^{\mathcal D_q}\pi_j$ after averaging over the other row with the stationary distribution $\pi$. Summing the diagonal yields $S_q\le e^{\mathcal D_q}$, which gives the upper bound of (3) without a dimension factor.

## 3. A low excitation in the periodic cylinder

Take the infinite-length cylinder with transfer $T$ for any of the transverse tuples in Section 1. Put $\rho_q=\lambda_2/\lambda$. For centred observables on the past and future half cylinders separated by $j$ layers the covariance is at most $\rho_q^j$ times the product of their $L^2$ norms. Indeed the layer process in the stationary Gibbs state is the reversible Markov chain of the one-step Perron transform, and conditioning on the two bounding layers is an $L^2$ contraction.

At fixed field and fixed $j$, the connected axial pair on the cylinder converges to $k_h(j)$ as $q\to\infty$ by local uniqueness. Consequently $\liminf_q \rho_q\ge k_h(j)^{1/j}$, since the spin variances are at most one. Let $j\to\infty$. This gives $\rho_q^q\ge e^{-(\mu_h+\eta)q}$ for all large $q$.

In the joint limit choose a centred, bounded Lipschitz function of finitely many compact positive-time smears with nonzero spectral projection in $[\mathfrak m(t),\mathfrak m(t)+\eta/4]$, as in [FilmMass.md, Section 3](FilmMass.md). At fixed $B>1$ take its reflected and forward translates separated by $j=\lfloor BL\rfloor$. The support fits in a cube of radius $C_B L$. By the same scale substitution $L'=\lceil C_B L\rceil$ as in Section 2 and Goel (1.2), conditioning on the shell of radius $\lfloor q/4\rfloor$, which does not wrap, gives a relative error tending uniformly to zero for the joint spin probabilities compared with the bulk. The two bounded observables therefore have cylinder covariance converging to their continuum covariance, at least $c e^{-(\mathfrak m(t)+\eta/4)B}$, with $c>0$ independent of $B$. By the transfer estimate this gives
$$
 C\rho_q^{\lfloor BL\rfloor}\ge \tfrac12 c e^{-(\mathfrak m(t)+\eta/4)B}
$$
for all sufficiently large $L,n$ at that fixed $B$. The norm bound $C$ is independent of $B$. Choose $B$ sufficiently large before taking the limits. It follows that $\rho_q^q\ge e^{-(\mathfrak m(t)+\eta)n}$. Finally $S_q\ge1+\rho_q^q$ gives the lower bound of (3) in both regimes. This also proves $-L\log\rho_q\to m_*$, since the matching trace upper bound controls $\rho_q^q$.

The finite-cube conclusions do not give a limit for bounded $q/L$, or a prefactor for the massive tail. At $h=0$ a spontaneous magnetization or loss of the mass gap can invalidate the fixed-field argument.
