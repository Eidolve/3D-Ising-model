# Bounding the magnetic gap from a bounded observation region

A small covariance at one separation is consistent with an extremely light mode of tiny weight. A lower bound on the mass needs an observable that controls **all** further separations. We use the response of a cube to reversing the field in a surrounding shell. The response at one radius bounds propagation through arbitrarily many shells. The constant in that bound is explicit.

This is a proposed deduction from the preprint inputs below. Together with [Ratios.md](Ratios.md) it gives bounds for the two amplitude ratios in [Goel, Question 9.3](https://hexagonmath.org/pdf/2612.03270v2#page=18). There is no evaluation of the continuum field law here. In particular one of the observables involves arbitrarily large local field strengths, even when the observation region is bounded.

## 1. The bounds

Use the notation of [Signs.md](Signs.md) at scaled field $t=1$. Write $K(s)=U_2^1(0,s e_1)$, $\mathfrak m=\mathfrak m(1)$ for the transfer gap, $M$ for the mean density and $p=\Delta/(3-\Delta)$. Put $Q_u=\{x:\|x\|_\infty\le u\}$, $A=Q_2$ and $B_r=\{r-1\le\|x\|_\infty\le r+1\}$ for integer $r\ge6$. Define
$$
 Z_r(u,v)=\mathbb E\exp\{u\Phi_1(1_A)+v\Phi_1(1_{B_r})\},\qquad
 \Gamma_r=\sup_{T>0}\log
 \frac{Z_r(T,T)Z_r(-T,-T)}{Z_r(T,-T)Z_r(-T,T)}.
$$
All tests in this definition can be centred without changing $\Gamma_r$. Set
$$
 N_r=6(2r+1)^2,\quad
 l_r=\max\{0,-r^{-1}\log[2N_r(\exp\Gamma_r-1)]\},\quad
 u_r=\frac1r\log\frac{K(r)}{2K(2r)}.
$$
Then
$$
 \boxed{\quad l_r\le\mathfrak m\le u_r,\qquad
 \lim_{r\to\infty}l_r=\lim_{r\to\infty}u_r=\mathfrak m .\quad} \tag{1}
$$
One may use the running maximum of lower bounds and the running minimum of upper bounds. For $l_r>0$, let
$$
 d_-^2=\frac{4\pi}{6pM}\int_0^r s^4 K(s)\,ds,\quad
 d_+^2=d_-^2+\frac{4\pi K(r)}{6pM}
 \sum_{j=0}^4 {4\choose j} r^{4-j}\frac{j!}{l_r^{j+1}}.
$$
The two intervals
$$
 \boxed{\quad
 \frac{M}{u_r^3}\le\frac{M}{\mathfrak m^3}\le\frac{M}{l_r^3},
 \qquad
 l_r d_-\le \lim_{h\downarrow0}\frac{\xi_2(h)}{\xi_{\exp}(h)}
 \le u_r d_+ \quad} \tag{2}
$$
shrink to points. Here $\xi_2^2$ uses $1/6$ times the normalized second moment. By the susceptibility sum rule and second-moment convergence the limit in (2) is $\mathfrak m[4\pi\int_0^\infty s^4 K(s)\,ds/(6pM)]^{1/2}$. The tail estimate follows by $K(r+s)\le K(r)e^{-l_r s}$. The upper endpoint can also be intersected with the strict upper bound in [Ratios.md, (5)](Ratios.md).

**Inputs.** We use [Goel, Theorems 1.1–1.3, Section 6, Proposition 8.1 and Corollary 8.2](https://hexagonmath.org/pdf/2612.03270v2) and the bounded-ratio case of [Huang, Corollary 14.10, (14.21)](https://hexagonmath.org/pdf/2612.02399v2#page=78). The latter applies with arbitrary fields and pins to sets separated by a positive fraction of the diameter of the smaller set, with the constant depending on that fraction. Homogeneous fields are obtained by exhaustion. We use also the conditional range inequality from [Goel, Section 3](https://hexagonmath.org/pdf/2612.03270v2#page=6), proved in [Screening.md, Section 1](Screening.md). This gives an expectation bound for an increment during a partial reveal. It does not assert that all conditional ranges decrease under additional pins.

## 2. A lattice inequality with no unknown constants

At fixed positive homogeneous field $h$ use integer $L$, $V=Q_L$ on the lattice, and $S=\{\|x\|_\infty=rL\}$. For $\sigma,\tau\in\{+,-\}$ write $P_{\sigma\tau}$ for the joint probability of the constant assignments $V^\sigma,S^\tau$. Set
$$
 \alpha_L=\log\frac{P_{++}P_{--}}{P_{+-}P_{-+}}.
$$
All four partition sums needed for this cross ratio can be taken **inside** $S$ with its spins fixed. Exterior factors cancel by the Markov property. Let $\mu_h$ be the axial inverse correlation length. We claim
$$
 L\mu_h\ \ge\ -r^{-1}\log[2N_r(e^{\alpha_L}-1)] . \tag{3}
$$
This step uses only ferromagnetism, locality and the axial decay rate.

Let $F$ be increasing and supported strictly beyond $S$, $D(F,V)=E[F\mid V^+]-E[F\mid V^-]$ and $W_\sigma=1_{V^\sigma}/P(V^\sigma)$. Reveal $S$ in disjoint patches contained in radius-$L$ cubes centred on $S$. The grid of multiples of $L$ on each face uses at most $N_r$ centres. Throughout the reveal the conditional means of each $W_\sigma$ lie between its two conditional means given $S^\pm$. Their ratio is at most $e^{\alpha_L}$, since monotonicity makes each of the two extreme ratios at least one when oriented in its increasing direction, and their product is $e^{\alpha_L}$. The interval contains one. Thus each martingale step for $W_\sigma$ is bounded by $e^{\alpha_L}-1$.

For a patch $T$ the expected absolute step for $F$ is at most $D(F,T)$, by averaging the conditional range. After the full reveal $F,W_\sigma$ are conditionally independent. Summing products of simultaneous increments and subtracting the two covariances gives
$$
 D(F,V)\le 2N_r(e^{\alpha_L}-1)\max_{z\in S}D(F,Q_L(z)).
$$
Take $F=\sigma_{ne_1}$. The initial covariance with $\sigma_0$ is at most $D(F,V)$. Iterate for $\lfloor(n-1)/(rL)\rfloor$ steps and use the terminal bound 2. The displacement per step is at most $rL$ in the axial coordinate. Sending $n\to\infty$ proves (3).

## 3. Passing the pins through the scaling limit

Now take $h=1/s_L$. We show
$$
 \limsup_{L\to\infty}\alpha_L\le\Gamma_r. \tag{4}
$$
A finite soft field is generally weaker than a hard pin. The extra thickness in $A,B_r$ is needed for this comparison.

For fixed $T$ tilt by fields $\sigma T/s_L,\tau T/s_L$ on the lattice dilates $LA,LB_r$. Denote the resulting law by $P^{\sigma,\tau}$. Its four **unnormalized** partition sums have log cross ratio converging to the expression defining $\Gamma_r$ at $T$. Indicator smears are obtained by smooth approximation from inside and outside. On a bounded region their centred second-moment errors tend to zero by the integrable short-distance majorant (Goel (2.2) and GHS), and the means converge by volume. Uniform exponential integrability at fixed $T$ follows from the centred bounds in [Signs.md, Section 2](Signs.md). The log cross ratio increases with $T$ by FKG and is bounded at fixed $r$ by the bounded-ratio input on the two separated sets. It is strictly positive for some $T$ by positivity of their limiting covariance.

In each quadrant also impose the matching hard pins $V^\sigma,S^\tau$. The new log cross ratio dominates $\alpha_L$. To see this, treat hard pins first as fields $\pm H$ and differentiate the cross ratio as the soft rectangle expands. Each derivative is a sum of differences of means ordered by FKG. Then take $H\to\infty$, cancelling the single-region factors. The change **from the soft ratio** is the alternating sum over $\sigma,\tau$ of
$$
 \log P^{\sigma,\tau}(V^\sigma)+
 \log P^{\sigma,\tau}(S^\tau\mid V^\sigma).
$$
In the first term compare with $P^{\sigma,0}(V^\sigma)$, in the second with $P^{0,\tau}(S^\tau)$. These replacements cancel in the alternating sum. Each replacement has error tending to zero as $L\to\infty$ followed by $T\to\infty$, as follows.

Use the comparison law with the single soft region as base. Write $W$ for the indicator of its pin event normalized to mean one. The other weight $F$, also normalized, is respectively the exponential on $LB_r$, or the exponential on $LA$ times the indicator of $V^\sigma$. It is nonnegative and monotone in one direction. We must bound $|\log E[WF]|$. Reveal a separating cube shell of radius $3L/2$ or $(r-1/2)L$ respectively, rounded to integers. Each step for $W$ is bounded by $C_r$ by conditional odds, uniformly in the fields and the pin probability. For large $T$, choose $\ell$ by $s_\ell=s_L/|1\pm T|$, using the sign of the single region. The shell is covered by at most $C_r(1+L/\ell)^2$ patches of radius at most $\ell$. Each patch has a surrounding cube of radius $L/4$ in homogeneous field $\pm1/s_\ell$, disjoint from the other weight.

By Goel (1.2) and conditioning on that cube boundary, each patch assignment probability under **any** exterior reweighting differs from the homogeneous value by a factor within $\exp(\pm C e^{-cL/\ell})$. This includes reweighting by $F$. Hence the unconditional range of $F$ on one patch is at most $C'e^{-cL/\ell}$, since $EF=1$. The expected absolute step has that bound also for decreasing $F$, by using $-F$. The martingale covariance identity gives
$$
 |E[WF]-1|\le C_r(1+L/\ell)^2 e^{-cL/\ell}.
$$
Regular variation gives $L/\ell\to |1\pm T|^{1/y}$ at fixed large $T$. This proves the replacements and (4). Combining (3), (4) and $L\mu_{1/s_L}\to\mathfrak m$ proves the lower inequality in (1).

## 4. Why the intervals close

For each $0<\nu<\mathfrak m$ we have
$$
 \Gamma_r\le C_\nu\exp(-\nu r). \tag{5}
$$
Here constants may depend on the preprint estimates. They are not needed to use (1). The rate matters, since an unspecified exponential rate would leave a gap between the bounds.

Use the homogeneous recurrence in [Goel, Section 6.3, p. 14](https://hexagonmath.org/pdf/2612.03270v2#page=14), just before its specialization to one spin. For $\nu<\nu'<\mathfrak m$ it gives fixed $\lambda,b,J>0$ with $J>b+2\lambda+2$, increasing $J$ if necessary, such that for all sufficiently large $L$ and increasing $F$ at Euclidean distance at least $JL$ from $w$,
$$
 D(F,Q_{\lfloor\lambda L\rfloor}(w))
 \le e^{-\nu' b}
 \max_{|z-w|_2\le bL}D(F,Q_{\lfloor\lambda L\rfloor}(z)).
$$
One can use the same two-shell argument as in [FilmMass.md, Section 1](FilmMass.md) with no slab boundaries. Apply this to the normalized exponential tilt on $LB_r$ of either sign, reversing a decreasing function for the range bound. Starting at a point of $\partial Q_{3L}$, the distance to its support is at least $(r-4)L$. Iterate for $\lfloor(r-4-J)/b\rfloor$ steps when positive. The final range is bounded by a constant by conditional odds and normalization. Thus the initial range is at most $C_\nu e^{-\nu r}$ uniformly in the strength of the tilt.

For the normalized inner exponential on $LA$ the steps on revealing $\partial Q_{3L}$ are bounded by the bounded-ratio estimate. Use a bounded number depending only on $\lambda$ of patches of radius $\lfloor\lambda L\rfloor$. The covariance identity bounds the absolute difference of the normalized joint expectation from one by $C_\nu e^{-\nu r}$. This holds for all four sign combinations, so taking log cross ratios for large $r$, then the scaling limit and supremum gives (5). Since $\log N_r=o(r)$, (5) proves $l_r\to\mathfrak m$.

Finally $sK(s)$ is a positive Laplace transform supported in $[\mathfrak m,\infty)$ by [Ratios.md, (3)](Ratios.md), restoring units. Its support reaches the gap. Indeed a centred bounded Lipschitz cylinder in positive time with nonzero spectral weight below $\mathfrak m+\eta$ has reflected translated covariance at least $c_\eta e^{-(\mathfrak m+\eta)s}$. Such a cylinder exists by density. Its covariance is at most $C_\eta K(s)$ by the lattice FKG linear majorant and reflection estimate in [FilmMass.md, Section 3](FilmMass.md), followed by the fixed-distance limit. This excludes a strictly higher spectral edge for the spin. Log convexity of $sK(s)$ gives the upper bound in (1) and convergence of its secant rates. This completes (1)–(2).

