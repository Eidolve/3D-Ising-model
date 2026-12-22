# From the real two-point function to the first imaginary-field singularity

Consider the simple cubic nearest-neighbour Ising ferromagnet, $K_0\le K\le K_c$ with $K_0>0$. Use the dimensionless field $h$ multiplying $\sum\sigma_x$. All spatial data below are taken at **zero field**, at the **same coupling** as the target unless marked $c$.

$$
 G(x)=\langle\sigma_0\sigma_x\rangle,\quad g(r)=G(re_1),\quad
 \xi^{-1}=\lim_{r\to\infty}-r^{-1}\log g(r),\quad
 L=\lceil\xi\rceil,\quad U(r)=r^3g(r),\quad s(r)=r^3\sqrt{g(r)} .
$$

Write $L=\infty$ at criticality. For a free cube of side $n$, let $p_n$ be log partition function per spin, $\chi_n=p_n''(0)$, $\alpha_n$ the first positive $a$ with $Z_n(ia)=0$, and $\ell=\min(n,L)$. For $n=\infty$ take $K<K_c$, use the limiting pressure and its Taylor radius $\alpha$, and drop the subscript. Fugacity angles in $e^{-2h}$ are twice the field angles used here.

## Results and dependencies

Sections 1 and 2 give estimates without a critical scaling hypothesis. In particular, with constants independent of $K$ and distance, for some $\epsilon>0$,

$$
 c R/r\le g(r)/g(R)\le C(R/r)^{2-\epsilon}\quad (1\le r\le R\le L),
 \qquad \chi\asymp U(L),\qquad \xi_2\asymp L .
 \tag{1}
$$

Without an arm estimate the [square-root comparison](RootFlow.md) now gives $\alpha\ge1/\sum_x\sqrt{G(x)}\ge c(\chi L^3)^{-1/2}$ and the upper half of (3). Section 2 retains the logarithmic estimate for increments about arbitrary real background fields.

For the sharp two-sided conclusions use the single additional estimate

$$
 \pi_c(r)^2\le A g_c(r)\quad(r\ge1), \tag{A}
$$

where $\pi$ is the mean spin at the centre given a plus shell at max-norm radius $r$. Section 3 specifies the external status of (A). Sections 3–6 give, uniformly over free sizes including the disordered thermodynamic limit,

$$
 \boxed{\quad \chi_n\asymp U(\ell),\qquad
 \alpha_n\asymp s(\ell)^{-1}\asymp(\chi_n\ell^3)^{-1/2}.\quad} \tag{2}
$$

For every integer $j\ge1$ with the **same** constants $c,C$,

$$
 (c\chi_n\ell^3)^{j-1}\ \le\
 \frac{(-1)^{j-1}p_n^{(2j)}(0)}{(2j-1)!\,\chi_n}
 \ \le\ (C\chi_n\ell^3)^{j-1}. \tag{3}
$$

The number of positive imaginary zeros up to $A_0/s(\ell)$ is comparable to $(n/\ell)^3$ for a fixed sufficiently large $A_0$. Section 6 also gives a real-field equation of state up to constant factors. Constants may depend on $K_0$, and where used, on (A). No power-law asymptotic, scaling limit, thermal exponent or assumption on the density at the edge enters (2)–(3).

## 1. Infinitesimal sources and the entire separating surface

Let $Q_R=[-R,R]^3\cap\mathbb Z^3$, $S=\partial Q_R$, and $P_R=\sum_{j=1}^R j g(j)$. We claim

$$
 g(2R)P_R\le C R^2g(R)^2 . \tag{4}
$$

We use the variational separator of [Li, Mei and Xia, Section 3.3](https://arxiv.org/pdf/2612.27027#page=8), proved in the notation of this repository in [SlabBounds, (4)](SlabBounds.md). The choice of sources and the iteration below are useful because they keep the *subcritical* mass. Work first in a finite free exhaustion. Put a field $t>0$ at each of $0,2Re_1$, denoting their sum as a field by $w$. The interaction of the sources is exactly
$\log(1+\tanh^2(t)G_{\rm box}(0,2Re_1))$.
At $z\in S$, $m_z(w)\le 2t g(R)$ by covariance comparison, Griffiths monotonicity and the axial bounds
$g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$.
The separator supplies $b\ge0$ supported on $S$, $H=\sum b_z$, with

$$
 \log(1+\tanh^2(t)G_{\rm box}(0,2Re_1))\le 2t g(R)H,
 \qquad m_z(b)\le4t g(R)\quad (b_z>0).
$$

Hold $R,K$ fixed. Take the box sufficiently large that for $d=\|z-y\|_1\le R$ the zero-field pair on $S$ is at least $g(d)/2$. On active sites the covariance at $u b$, $0\le u\le1$, is at least $g(d)/2-16t^2g(R)^2\ge g(d)/4$ for small $t$, by the second Griffiths inequality and monotonicity of means. All other covariances are nonnegative. Integrating and multiplying by $b_z$ gives

$$
 4t g(R)H\ge \sum_z b_z m_z(b)
 \ge \tfrac14\sum_{d\le R} b_z b_y g(d).
$$

For each $1\le j\le R$ partition the six faces into at most $C(R/j)^2$ patches of 1-norm diameter at most $j$, assigning shared edges once. Cauchy–Schwarz within this partition gives
$\sum_{d\le j}b_z b_y\ge c(j/R)^2H^2$.
Weight this bound by $g(j)-g(j+1)$ for $j<R$ and by $g(R)$ for $j=R$. The resulting coefficient of $H^2/R^2$ is at least $c\sum_{j=1}^R(2j-1)g(j)$. The diagonal costs at most its available weight $g(0)$. Thus $H\le C t R^2 g(R)/P_R$. Divide the interaction inequality by $t^2$, send $t$ to zero, then exhaust. This proves (4).

Set $Y_R=4C R^2g(R)/P_R$ with the constant of (4). Since $P_{2R}\ge P_R$,

$$
 Y_{2R}\le Y_R^2,\qquad
 Y_R\ge\lim_{k\to\infty}Y_{2^kR}^{\,1/2^k}=e^{-R/\xi}.
 \tag{5}
$$

Here $g(1)\le P_r\le r(r+1)/2$. The axial mass exists by supermultiplicativity, and vanishes at criticality by divergence of susceptibility and the axial upper comparison. Thus $P_R\asymp R^2g(R)$ for $R\le L$. The ceiling is harmless since $\xi$ is bounded below on the chosen coupling interval. The outer half of this planar sum contributes at least $cR^2g(R)$, hence $P_{\lfloor R/2\rfloor}\le(1-c')P_R$. Iterating gives the upper power in (1).

Let $\chi(R)=\sum_{Q_R}G$. The axial comparisons give $c R^3g(R)\le \chi(R)\le 1+C R P_R$, hence $\chi(R)\asymp U(R)$ up to $L$. Apply the [sliding-scale infrared bound of Aizenman and Duminil-Copin, Theorem 5.6](https://arxiv.org/pdf/1912.07973#page=28),
$\chi(R)/R^2\le (C/K)\chi(r)/r^2$, to get the lower power. Reflection positivity makes $g$ log convex, so $g(L+k)\le g(L)e^{-k/\xi}$. Summing the exterior shells proves the claim for $\chi$. Weighting by squared distance in the same sum and restricting the lower bound to a fixed annulus inside the 1-norm ball of radius $L$ gives $\xi_2^2=\sum_x |x|_2^2G(x)/(6\chi)\asymp L^2$. Bounded distances use $K\ge K_0$.

**Pointwise consequence.** The critical plane-sum comparison has a close predecessor in [Huang, Theorem 3.2](https://hexagonmath.org/pdf/2612.02399v2#page=21). Equation (5) makes the mass dependence explicit. In particular
$$
 g(r)\ge c r^{-3/2}\quad(1\le r\le L),\qquad \chi\ge c L^{3/2}.
$$
Indeed [Duminil-Copin and Panis, (1.11) and Theorem 1.3](https://arxiv.org/pdf/2404.05700#page=5) bound $\xi$ by a constant times their sharp length and give $1\le C g(r)[\chi(4r)+r(1+P_{4r})]$ up to that length for sufficiently large $r$. Use (1) and the planar sum above for $r\le c_0 L$ with $c_0$ small. This gives $1\le C r^3 g(r)^2$. Extend through the remaining constant factor by (1), with bounded scales covered by finite energy. In particular the truncated bubble is at least of order $\log(2+r)$ up to $L$.

## 2. A local variance condition for complex nonvanishing

Take a finite free subgraph with bonds between zero and $K$, arbitrary real fields and arbitrary fixed spins. Tile space by cubes of side $b$. For each cube $B$ take the 27 cubes $V$ at grid max-distance at most one, and the 98 cubes $S$ at grid distance two. Intersect with the graph as needed. Let $d_b$ bound the $\ell^1$ distance between any two real marginal laws on $B$ in $V$ with the spins on $S$ assigned in two ways. Require this also after any further common pins in $V$. We use the full sum of absolute values, twice total variation for real probabilities.

For imaginary field increments $iy_x$, a sufficient condition for nonvanishing, also with any further pins, is

$$
 d_b\le 1/1024,\qquad
 \sup_V\sum_{x,z\in V}|y_x y_z|G(x-z)\le\delta^2,\qquad \delta=1/4096.
 \tag{6}
$$

In particular $\|y\|_\infty\le\delta/\sqrt{27 b^3\chi}$ suffices for the second condition when $K<K_c$.

**Proof.** Interpolate with $ity$, $0\le t\le1$. In $V$ with fixed exterior, the real variance of $T=\sum y_x\sigma_x$ is at most $\delta^2$ by [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2), FKG and Griffiths. The phase $W=\exp(it(T-ET))$ satisfies $E|W-1|\le\delta$. The local normalizer has modulus at least $1-\delta$ after removing its deterministic phase. Each conditional complex marginal on $B$ is within $\eta=d_b+2\delta/(1-\delta)$ in $\ell^1$ of one fixed real marginal with a reference ring assignment.

Until the first zero of any pinned system, let $M(t)$ be the largest $\ell^1$ norm of a normalized marginal of a single cube over all cubes and all pinnings on this finite graph. It is continuous and $M(0)=1$. By the chain rule the ring marginal has norm at most $M(t)^{98}$, since revealing a whole cube just adds pins. The complex Markov property expresses the cube marginal as an average of the local kernels. Subtract the reference law, using that the ring has total mass one. Then

$$
 M(t)\le1+\eta M(t)^{98}.
$$

Since $\eta(1.01)^{98}<0.01$, $M$ cannot reach $1.01$. At a first zero choose a vanishing system with fewest free spins. There is at least one free spin and fixing it gives nonvanishing numerators by minimality. Its normalized marginal would diverge, impossible since the enclosing cube bounds its norm. This proves (6).

The same argument controls boundary influence inside the strip. If two pinnings agree within grid distance $k>2$ of the tested cube, let $D(k)$ bound their marginal difference in $\ell^1$, taking the supremum over further common pins. Subtract the common reference law and telescope the two chain products on the ring. Each changed factor costs at most $D(k-2)$. Thus
$D(k)\le 98\eta(1.01)^{97}D(k-2)$ with multiplier below $0.4$ and initial bound $2.02$.

**Without (A).** Flip exterior spins one at a time. The change of a one-site plus probability at $x$ on flipping $z$ is at most $G(x-z)$ by [Ding, Song and Sun, Theorem 1.1](https://arxiv.org/pdf/2107.09243) applied to an infinite field at $z$. A monotone coupling and a union bound on $B$ give

$$
 d_b\le 196 b^6 e^{-b/\xi}.
$$

Here $g(r)\le e^{-r/\xi}$ by supermultiplicativity. Taking $b=\lceil100 L\log(2L)\rceil$ suffices. This proves the stated logarithmic bound for every finite graph and, by Section 5, the bulk pressure.

## 3. Removing the logarithm with one real critical input

Equation (1) at $K_c$ supplies both powers in [Odds, (1)](Odds.md). Hence (A) is the only additional hypothesis needed there. Its conclusion gives a constant $C_0$ such that any two side-$b$ cubes with clearance at least $b/3$ along a coordinate have, for all assignments of positive probability,

$$
 C_0^{-1}\le\frac{\Pr(F,H)}{\Pr(F)\Pr(H)}\le C_0 . \tag{7}
$$

This applies also to subsets, conditional on any common pins, at all smaller couplings and with arbitrary real fields. To summarize the inputs to that proof, a nonnegative compensating field on a shell bounds the interaction of aligned fields. Simultaneous tests on separated scales make that interaction small at large distance ratios. Griffiths applied to the two hyperbolic cosines bounds the interaction of opposite fields. The two-spin construction below then gives arbitrary assignments, and a fixed number of subdivisions suffices at fixed aspect ratio. The smallness at large distance ratios is important in that passage.

**External status.** [Li, Mei and Xia, Proposition 3.7](https://arxiv.org/pdf/2612.27027#page=11) obtains (A) from $\sum_{Q_r}G_c(x)^2\le C r^3g_c(r)^2$. By Section 1 this last bound is equivalent to the estimate stated in [Chang, Liu, Ma and Xu, Theorem 2.11, (2.23)](https://hexagonmath.org/pdf/2612.02172v1#page=9). [Huang, Sections 3 and 14](https://hexagonmath.org/pdf/2612.02399v2) gives closely related prediction, arm and ratio results. We keep (A) explicit to isolate reliance on these recent manuscripts. The rest of the proof can equally start with (7) at criticality. The companion [plane calculation](Bubble.md) proposes a lattice argument for the bubble bound up to the mass scale. It reuses finite prediction and current ideas from Huang. Its erasure and plane-projection steps are separate from the fixed-coupling [edge singularity argument](EdgeResponse.md), which has no dependence on (A) or the bubble estimate.

**Recovering the actual mass in the prefactor.** First work in the full zero-field state at $K<K_c$. For a cube assignment event $F$ on the left of a coordinate plane, put $f=1_F/\Pr(F)-1$. Place its closest face at coordinate zero. Let $c_f(d)$ be the expectation of $f$ times its reflection across the plane at $d/2$. Site and bond reflection positivity give

$$
 c_f(d)\ge0,\qquad c_f(d)^2\le c_f(d-1)c_f(d+1)\quad(d\ge2).
$$

For the second inequality reflect across the plane at $(d-1)/2$ and apply Cauchy–Schwarz to $f$ and its translation one step away from the plane. At fixed $K,F$ the spin-flip estimate of Section 2 gives $c_f(d)\le C_{K,F}e^{-d/\xi}$, by comparing assignments and dividing by the fixed event probability. Thus log convexity implies $c_f(d+k)\le c_f(d)e^{-k/\xi}$ for $d\ge1$, including zeros by the same inequality. By (7) the starting value at $d_0=\lceil b/2\rceil$ is bounded uniformly. Reflection Cauchy–Schwarz for different left and right events now gives

$$
 \left|\frac{\Pr(F,H)}{\Pr(F)\Pr(H)}-1\right|
 \le C_0 \exp(-(d-d_0)/\xi)
 \quad(d\ge d_0). \tag{8}
$$

The reflected self-pairs in this comparison are at the same face distance $d$, regardless of lateral offset.

**Returning to arbitrary fields.** Here is the needed transfer of small errors. For two sets attach a ghost spin to each, with coupling $T>0$ to every spin in its set. The two-spin marginal has weights proportional to $\exp(Jst+us+vt)$, $J\ge0$. Cancel $u,v$ by fields on the ghosts. Their covariance is then $\tanh J$. By Ding–Song–Sun it is bounded by the covariance with all fields removed. Griffiths permits restoring the full lattice with homogeneous coupling $K$. At zero field there are no induced linear terms. Send $T$ to infinity at fixed finite sets. This compares the log cross ratio of the four constant-sign assignments, equal to $4J$ in the limit. By the FKG lattice condition, the variation over the second set of the log ratio of an assignment to the bottom assignment on the first set is bounded by the extreme log cross ratio. Indeed this function and its difference from the top ratio in reverse order are increasing. Subtraction gives at worst a factor two for arbitrary assignments. Sum the cross-ratio inequalities over the two auxiliary assignments to recover joint-to-product bounds. All common pins can be included as limits of background fields.

For the ring in Section 2, $d\ge b+1$ for every pair consisting of the central cube and a ring cube, in a suitable coordinate. By (8) and this transfer, each additional revealed ring cube changes the central law by a relative $O(e^{-b/(2\xi)})$ once $b/\xi$ is large. Reveal all 98, keeping earlier assignments. The resulting estimate for any two rows is $d_b\le C e^{-b/(2\xi)}$. The interior with its ring can be taken as a separate finite graph. Thus $b=\lceil C_1 L\rceil$ suffices in (6). In particular the strip has half-width at least $c/\sqrt{\chi L^3}$ even with spatially varying real fields and couplings bounded by $K$.

## 4. The converse needs just a fourth cumulant

We first record how free boundaries affect the real two-point function. The following argument for $\chi_n$ in fact needs **no (A)**. In a large free system let $S$ be the shell of a cube about $x$ of radius $R\le L$, with $y$ in its inner half. For $W=\sigma_x+\sigma_y$ the loss of $E W^2$ on deleting $S$ is at most

$$
 \sup_{\lambda\ge0,\,\lambda\ne0}
 \frac{(E W\sum_{z\in S}\lambda_z\sigma_z)^2}
 {E(\sum_{z\in S}\lambda_z\sigma_z)^2} .
 \tag{9}
$$

Here is the short positive prediction argument of [Huang, Theorem 3.1](https://hexagonmath.org/pdf/2612.02399v2#page=19). Minimize $E V^2$ for $V=W-\sum_{S}\lambda_z\sigma_z$, $\lambda\ge0$. The unique optimizer varies continuously as the incident bonds vary in their compact box, by uniform positive definiteness. Put $a_i=E V\sigma_i$. Then $a_i\le0$ on $S$, with equality at positive coefficients. The bond derivative of the minimum is $\operatorname{Cov}(V^2,\sigma_i\sigma_j)\le2a_i a_j$. Indeed the difference is the second derivative of the spin covariance along the signed field of $V$ at zero, nonpositive by Ding–Song–Sun. Maximize this minimum minus $\delta$ times the sum of incident bond strengths over their allowed intervals. Each positive incident bond must have derivative at least $\delta>0$. Thus every site with positive predictor coefficient is isolated, impossible since $a_i=-\lambda_i$ there. With all coefficients zero, $a_i\ge0$ by Griffiths so $a_i=0$ on $S$, ruling out every positive incident bond. Send $\delta$ to zero and optimize along each ray to get (9).

Exhaust at fixed shell. The numerator is at most $C g(R)^2(\sum\lambda_z)^2$ by (1). The denominator is at least $c g(R)(\sum\lambda_z)^2$ by partition into a bounded number of patches of 1-norm diameter at most $R$. Since the self terms are constant, deleting the shell costs at most $C g(R)$ in the pair. By Griffiths this also bounds the loss in any free box containing the shell and its interior.

Inside a cube of side $\ell$ choose two subcubes $B,D$ of side $b=\lfloor\ell/M\rfloor$ with a gap of $b$ sites along one axis, transversely aligned near the centre. For each $x\in B$ take $R=\lfloor\ell/4\rfloor$. All cross distances in 1-norm are at most $5b$. By (1), $C g(R)\le g(5b)/2$ for a sufficiently large fixed $M$. Hence

$$
 G_{\rm free}(x,y)\ge g(5b)/2\ge g(\ell)/2\qquad(x\in B,\ y\in D).
 \tag{10}
$$

Pack $\lfloor n/\ell\rfloor^3$ disjoint such cubes of side $\ell$ in the side-$n$ box. Summing the cross pairs proves $\chi_n\ge cU(\ell)$, and the opposite bound follows by restriction of bulk pairs. Bounded $\ell$ uses $\chi_n\ge1$. This proves the first part of (2) independently of (A).

**Excluding Gaussian block fluctuations.** Now use (7). Write $X=\sum_B\sigma_x/s(\ell)$ and $Y=\sum_D\sigma_y/s(\ell)$ in the full free box. Equation (10) gives $\operatorname{Cov}(X,Y)\ge c_0>0$. Summing (7) against positive exponential weights gives, for every real $t$,

$$
 I(t)=\log E e^{t(X+Y)}-\log E e^{tX}-\log E e^{tY}\le \log C_0.
$$

For a nonnegative linear combination $Z$ of zero-field spins, Lee–Yang applied to its moment generating function gives
$$
 0\le t^2 E Z^2/2-\log E e^{t Z}\le t^4[-\kappa_4(Z)]/24 .
$$
Indeed use the paired product of Section 5 and $u-u^2/2\le\log(1+u)\le u$. Vanishing coefficients follow by approximation with positive ones and Hurwitz. Consequently

$$
 \log C_0\ge I(t)\ge c_0t^2-t^4[-\kappa_4(X+Y)]/24.
$$

Choosing $t^2=2(1+\log C_0)/c_0$ gives $-\kappa_4(X+Y)\ge c_1>0$. The upper bound on the probability ratio has ruled out the quadratic growth that a correlated Gaussian pair would require. Each individual fourth joint cumulant of spins is nonpositive by the Lebowitz inequality, including repeated indices. We may therefore retain the within-block terms of each disjoint pair in the fourth cumulant of total spin. This proves

$$
 -p_n^{(4)}(0)\ge
 c_1 n^{-3}\lfloor n/\ell\rfloor^3s(\ell)^4
 \ge c_2\chi_n^2\ell^3. \tag{11}
$$

For bounded $\ell$ just keep the individual spins, each of fourth cumulant $-2$. No lower bound for a density of zeros or limiting four-point amplitude was assumed.

## 5. From one derivative and a strip to all orders and zero counts

Count **all** positive field zeros $ia$, including multiplicities and periodic copies. Lee–Yang, evenness and Hadamard factorization of an entire function of exponential type give
$$
 p_n(h)-p_n(0)=\frac{1}{n^3}\sum_{a>0}\log(1+h^2/a^2),\qquad
 \chi_n=\frac{2}{n^3}\sum_{a>0}a^{-2}.
$$
Indeed the two genus-one factors of each opposite pair cancel the linear exponentials, and evenness eliminates the remaining linear term. Define a probability law $\rho_n$ on $X=a^{-2}$ by weights $2/(n^3\chi_n a^2)$. Then

$$
 \frac{p_n'(h)}{\chi_n h}=\int\frac{d\rho_n(X)}{1+h^2 X},
 \qquad
 \frac{(-1)^{j-1}p_n^{(2j)}(0)}{(2j-1)!\chi_n}=\int X^{j-1}d\rho_n(X).
 \tag{12}
$$

For $n\le L$ the convergent sum for $\chi_n$ already gives $\alpha_n^{-2}\le n^3\chi_n/2$ (the sum over periods converges). For $n>L$ use the complex strip of Section 3 and $\chi_n\asymp\chi$. Hence with $T_n=\chi_n\ell^3$,
$$
 0\le X\le C T_n,\qquad E_{\rho_n}X=-p_n^{(4)}(0)/(6\chi_n)\ge cT_n . \tag{13}
$$
This proves (2)–(3) by support and Jensen. In particular $\rho_n\{X\ge cT_n/2\}\ge c/(2C)$. Each such zero carries weight at most $2CT_n/(n^3\chi_n)$. Conversely every zero with $a\le A_0/s(\ell)$ carries weight at least $2s(\ell)^2/(A_0^2 n^3\chi_n)$. This proves the count, with a fixed sufficiently large $A_0$. It does not locate the second zero or determine a microscopic density immediately above the first.

**Thermodynamic limit.** At fixed $K<K_c$ the weaker strip of Section 2 already gives common compact support in (12). The free-box $\chi_n$ converge to $\chi$ by Griffiths and summability, using interior points for the lower bound. For any weak subsequential limit $\rho$,

$$
 p(h)-p(0)=\frac{\chi}{2}\int\frac{\log(1+h^2X)}{X}\,d\rho(X)
$$

for real $h$, with value $h^2$ in the integrand at $X=0$. Real pressure determines the Taylor coefficients near zero and hence every moment, so the compactly supported limit is unique. The moment root limit in (12) gives $\alpha^{-2}=\sup\operatorname{supp}\rho$, and Pringsheim applied to the series in $-h^2$ gives singularities at $\pm i\alpha$. This also explains why control of finitely many derivatives alone would not supply the lower bound on $\alpha$. For convergence of individual first zeros under free exhaustion see [Jiang and Newman](https://arxiv.org/pdf/2210.03602). Under (A) both estimates in (13) pass to the limit. Even without (A), [RootFlow, Section 3](RootFlow.md) gives the upper half of (3) using $S_0^2\lesssim\chi L^3$ for $n>L$ and the elementary variance bound for $n\le L$.

**Direct spatial proof at fourth order.** This also gives absolute summability without using complex fields. For four sites, $0\le -U_4\le 2 G_{ij}G_{kl}$ for any pairing, by the current switching identity $-U_4=2G_{ij}G_{kl}\Pr^{ij,kl}(\text{all four marks connected})$, including repeated sites. See [the current identities in Section 3](Bubble.md). Bound free pairs by bulk pairs. Fix the first site. If the diameter is at most $\ell$, sum a single pairing using $\chi(\ell)$ for each pair and $O(\ell^3)$ choices of the second pair's anchor. For larger diameter $d$ in max norm, necessarily $\ell=L$ unless there are no such quadruples. Pair the two endpoints of a diameter. The remaining sum at this $d$ costs at most $C d^2 g(d)d^3\chi$, whether or not the fixed site is in the diameter pair. The exponential tail of Section 1 sums this to $C L^6 g(L)\chi$. Altogether $-p_n^{(4)}(0)\le C\chi_n^2\ell^3$. This argument also justifies summing fourth cumulants directly in the disordered bulk.

## 6. Real fields at and across the crossover

For finite $n$ or the disordered bulk, (13) immediately yields, for every $h>0$,

$$
 1-\frac{p_n'(h)}{\chi_n h}\asymp\min\{h^2\chi_n\ell^3,1\}.
 \tag{14}
$$

This measures the loss of linear response, which is hard to see from an order estimate of the response itself. At $h\asymp 1/s(\ell)$, integration gives a pressure change of order $\ell^{-3}$.

For the response beyond the linear range, choose $0<h\le1$ and the largest integer $r\le\ell$ with $h s(r)\le1$. Allow $n=L=\infty$ here, in which case $s(r)$ diverges by (1). There is always a choice since $s(1)\le1$. Then, under (A),

$$
 \boxed{\quad p_n'(h)\asymp h\,U(r),\qquad
 p_n(h)-p_n(0)\asymp h^2 U(r).\quad} \tag{15}
$$

To see the lower bound, fill a fixed volume fraction by free cubes of side $r$ and delete all their exterior bonds. Griffiths at positive field bounds the original mean from below by the weighted free means. For one such cube $Z$, writing $M$ for total spin, convexity gives
$$
 p_r'(h)\ge \frac{\log E_{Z,0} e^{hM}}{hr^3}
 \ge\frac{\log(1+h^2r^3\chi_r/2)}{hr^3}\ge c h U(r).
$$
This lower bound does not require (A). It extends by exhaustion. For $r=\ell<\infty$ the upper bound follows from $p_n'(h)\le h\chi_n$. Otherwise $1/8<h s(r)\le1$ by maximality and $s(r+1)\le8s(r)$.

For completeness the real shell estimate at the actual coupling is
$$
 \pi_K(r)\le C\sqrt{g_K(r)},\qquad r\le L. \tag{16}
$$
For large $r$, condition on a plus shell of radius $\lfloor r/2\rfloor$ and observe the sum on $Q_{\lfloor r/8\rfloor}$. Each inner mean dominates $\pi_K(r)$ by nesting the conditioned cube inside the radius-$r$ cube centred at the observed site. The conditional law on the inner cube has density bounded by a constant against its unconditional law. To see this, cover the shell by a bounded number of disjoint patches each fitting in a cube of side at most $\lfloor r/4\rfloor$ facing the inner cube with clearance at least $r/4$, and apply (7) successively with previous pins retained. The second moment of the inner sum is therefore at most $C r^3\chi(r)\le C r^6g_K(r)$. Taking the square root proves (16). Small radii follow by finite energy.

Enlarge to the homogeneous infinite system for an upper bound at positive field. Freeze the radius-$r$ shell plus, then integrate the inside field from zero to $h$ using Ding–Song–Sun. The mean is at most $\pi_K(r)+h\chi(r)\le C h U(r)$. This proves the first comparison of (15). Concavity of the positive-field mean by GHS gives the pressure comparison by integration, also at criticality by continuity of the zero-field mean.

## What the comparison determines

With (A), (2) gives $\alpha\asymp(\chi\xi^3)^{-1/2}$ as $K\uparrow K_c$. If $\chi=t^{-\gamma+o(1)}$ and $\xi=t^{-\nu+o(1)}$ for $t=K_c-K$, it follows that $\alpha=t^{(\gamma+3\nu)/2+o(1)}$. The logarithmic exponent statements of [Goel, Theorem 1.1](https://hexagonmath.org/pdf/2612.03280v1#page=2) for **fixed** response order are related. In fact, if his estimates for $\chi,\xi,-p^{(4)}$ are taken as inputs, the same logarithmic edge exponent follows without invoking (A) separately, by Section 2 and $\alpha^2\le6\chi/[-p^{(4)}(0)]$. At the level of constant factors, the uniformity in order of (3) is essential to take a moment root. It is supplied by the complex estimate, independently of any fitted exponent.

For the singularity at fixed $K$ see [EdgeResponse](EdgeResponse.md). For comparison, the planar gap problem is treated by [Borgnia, Chung and Shapiro](https://arxiv.org/abs/2609.25348). The positive real field at $K_c$ and zero density near the origin are studied in [Goel, Section 7](https://hexagonmath.org/pdf/2612.03270v2).

These bounds do not compute a limiting amplitude, the singularity exponent *at* the Lee–Yang edge, or the thermal dependence of $g_K$ from critical data alone. For explicit finite-coupling enclosures that use no critical inputs see [the walk and moment calculation](../series/Edge/README.md).
