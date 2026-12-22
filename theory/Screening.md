# Exponential screening of the two caps in a bulk field

Consider the simple cubic Ising model at $K_c$. For $0<h\le h_0$ set $R=(hm(h))^{-1/3}$, with $m(h)$ the bulk magnetization. In the notation of [SlabBounds.md](SlabBounds.md), **after the transverse area limit**, we obtain
$$
 \boxed{\begin{aligned}
 0\le \Delta_q(h)&\le C q^{-2}\exp(-c q/R),\\
 0\le e_q^0(h)+e_q^+(h)+2u_q(h)&\le C q^{-3}\exp(-c q/R).
 \end{aligned}} \tag{1}
$$
Here $\Delta_q=F_q^{++}+F_q^{00}-2F_q^{+0}$, $F_q^{AB}$ is log partition sum per unit area of $q$ layers, $e_q^\alpha=p-b_q^{\alpha\alpha}$ for matching caps, and $u_q=b_q^{+0}-p$ for a mixed pair. The constants may decrease in the exponential from line to line. The sharp rate requires the additional argument in [FilmMass.md](FilmMass.md).

## Inputs and scale conversion

In addition to the hypotheses of [FreeGap.md, (1)](FreeGap.md), use the following estimates as stated in recent preprints. We spell out their different scopes because one permits arbitrary pins and the other needs homogeneous couplings and fields near the observation.

* **Conditional odds.** In a finite free subgraph at critical coupling, under arbitrary fields and pins outside the sets being observed, two blocks of radii at most $b$ with centres separated by $L\ge C_0 b$ have absolute log density ratio bounded by $C(b/L)^{p_-}$, where $p_->1$. A set of diameter at most $C_1 L$ at distance at least $c_1 L$ from **any** other set has the same log bound with a constant depending only on $C_1,c_1$. For our purposes one may reduce $p_-$ slightly while keeping it above one. Then [Odds.md, (2)](Odds.md) proves both statements from the bulk pair and shell estimates alone. The sharper versions are [Huang, Corollary 14.10 and (14.21)](https://hexagonmath.org/pdf/2612.02399v2#page=78) with $A_L/A_b\lesssim(b/L)^{p_-}$. The density ratio means the joint mass divided by the product of the two marginals. Bounds on all assignments extend to nonnegative functions by summation.
* **Uniform interior mixing.** Under the infinite-volume homogeneous field $h$, a block of radius at most $R$ against any spins beyond distance $d\ge C_0 R$ from the centre has absolute log density ratio bounded by $C\exp(-c d/R)$. This is [Goel, Theorem 1.2, (1.2)](https://hexagonmath.org/pdf/2612.03270v2#page=3). For the scale conversion, write $n=\lfloor R\rfloor$. The variance normalization in that theorem satisfies $s_n\asymp n^3\sqrt{g(n)}$, by summing the axial pair bounds over cubes and the Gaussian tails. Here $g(n)$ is the critical zero-field axial pair. Since $g(n)\asymp m(h)^2$ by [FreeGap.md, Section 5](FreeGap.md), the parameter $hs_n$ stays in a compact subinterval of $(0,\infty)$. We may take blocks of radius at most $n$. The first input's $A_r$ is comparable to $g(r)$ by the same pair estimates.

In particular if a block in a finite slab lies inside a homogeneous cube with its boundary at distance $d$, the probability of **each** block assignment changes by a factor between $\exp(-C e^{-cd/R})$ and $\exp(C e^{-cd/R})$ under arbitrary changes beyond the boundary. Indeed condition on the separating shell. Each conditional law is the same as in the full lattice conditioned on those shell spins. Each is within this factor of the bulk marginal by the second input. Averaging over two different shell distributions doubles the log bound. This transfer makes no assumption about the signs of the boundary spins.

## 1. A lateral estimate stable under additional pins

We work in a finite free rectangular section of the slab. Denote the expectation in the presence of any fixed additional pins and fields by $E$. For an increasing function $F$ and a set $V$ of unpinned spins define
$$
 D(F,V)=E[F\mid V+]-E[F\mid V-].
$$
Both events mean all spins in $V$ pinned to the indicated sign. By positive association and monotone conditioning, $D$ is nonnegative and is the range of the conditional means on $V$.

If $B$ is a previously revealed set disjoint from $V$, the expected conditional range on $V$ is at most $D(F,V)$. Indeed $E[F\mid B,V+]$ increases with the spins on $B$, and $B$ conditioned on $V+$ dominates unconditioned $B$. Thus $E_B E[F\mid B,V+]\le E[F\mid V+]$. The reverse inequality holds with $V-$. This is the range inequality used in [Goel, Section 3](https://hexagonmath.org/pdf/2612.03270v2#page=6).

Suppose $V$ has diameter at most $2q$ and $F\ge0$ is increasing with support at lateral max-norm distance at least $d$ from a centre of $V$. When $d$ is a sufficiently large multiple of $q$,
$$
 D(F,V)\le C e^{-c d/q} E F. \tag{2}
$$
To prove this, fix a large integer $K$ and separate $V$ by the square ring at lateral max-norm radius $Kq$, times all heights. Intersect with the finite section, omit the already pinned sites and split the remainder into $O(K)$ patches $T$ of diameter at most $q$. Empty patches can be discarded. Assume the support of $F$ is beyond this ring. The ring and pre-existing pins separate the observations by the nearest-neighbour Markov property.

Reveal the ring patches successively. Write $W_\pm=1_{\{V\pm\}}/\Pr(V\pm)$. The martingale of conditional means of $W_\pm$ starts at one. Each reveal multiplies it by a factor with absolute log at most $C K^{-p_-}$, by the first input even with all earlier revealed spins pinned. Thus it stays bounded by $\exp(C K^{1-p_-})$, and each increment has absolute value at most $C'K^{-p_-}$. The expected absolute increment of the martingale for $F$ is at most $D(F,T)$ by the range inequality. Conditional independence at the full ring and orthogonality of the increments now give
$$
 \begin{aligned}
 D(F,V)&=\operatorname{Cov}(F,W_+)-\operatorname{Cov}(F,W_-)\\
 &\le C K^{-p_-}\sum_T D(F,T)
 \le C' K^{1-p_-}\max_T D(F,T).
 \end{aligned}
$$
An empty separator gives zero. Choose $K$ so that the final coefficient is at most $1/2$. The new patches can be centred at points within $(K+2)q$ of the previous centre. Repeat at least $\lfloor d/[2(K+2)q]\rfloor$ times for large $d/q$, then use the bounded-ratio clause of the first input to finish with $D(F,T)\le C EF$. This proves (2). The base law for this argument may itself already condition on arbitrary spins off $V$ and the support of $F$.

## 2. Transmitting one cap patch across the slab

Write $N=L^2$ for the transverse area and use the free slab at uniform field as base law, without any pins. Split the left face into patches $A$ of side at most $q$. Write $B$ for the entire right face. For one such patch put
$$
 W=\frac{\exp(K_c\sum_{x\in A}\sigma_x)}{E\exp(K_c\sum_{x\in A}\sigma_x)},
 \qquad
 F=\frac{\exp(K_c\sum_{x\in B}\sigma_x)}{E\exp(K_c\sum_{x\in B}\sigma_x)}.
$$
Both are increasing with expectation one. It suffices for now to take $q\ge C_2 R$. Reveal the middle plane in patches $T$ of side at most $\lfloor R\rfloor$, on a regular grid. By conditional independence,
$$
 E[WF]-1=\sum_T E[\delta_T W\,\delta_T F], \tag{3}
$$
where $\delta_T$ denotes the increment of the conditional-mean martingale on exposing $T$.

For the left observable, its conditional mean given **any** subset of the middle plane is at most a fixed constant by the bounded-ratio clause at scale $q$. In the conditional law after earlier reveals, apply (2) to the still increasing $W$ and the set $T$. For lateral distance $d(T,A)$ at most a fixed multiple of $q$ use directly the bounded-ratio clause. In both cases
$$
 |\delta_T W|\le C e^{-c d(T,A)/q}. \tag{4}
$$
For the right observable the **expected** absolute increment is at most $D(F,T)$ under the original law. If the centre of $T$ is at least $q$ from the transverse exterior, apply the uniform interior mixing estimate to $T$ with a separating cube of radius $\lfloor q/4\rfloor$. The reweighting by $F$ changes only the exterior. As $EF=1$, both $E[F\mid T\pm]$ then differ from one by at most $C e^{-cq/R}$. Thus
$$
 E|\delta_T F|\le C e^{-c q/R}. \tag{5}
$$
Crucially, (5) needs the uniform field only in the original law. Using it after previous reveals would put pins inside the homogeneous cube. For $T$ close to the transverse exterior, the first input still gives the bound $E|\delta_T F|\le C$.

## 3. Passing to pressure

By GHS the interaction of the two cap fields is subadditive in the left field. In fact the derivative of the interaction with respect to any left field is the integral of pair covariances as the right field is turned on. Increasing the other left fields can only lower this integral. Consequently
$$
 N\Delta_{q,L}(h)\le\sum_A \log E[WF]\le \sum_A (E[WF]-1).
$$
Use (3)–(5) for each $A$. For **each** middle patch $T$, the sum of $\exp(-c d(T,A)/q)$ over the regular $q$-grid of left patches is bounded by an absolute constant. The total number of middle patches is $O((L/R)^2)$ for $L\ge q$. Only $O(Lq/R^2)$ of these are near the transverse exterior. We obtain
$$
 \Delta_{q,L}(h)\le C R^{-2}\big(e^{-cq/R}+q/L\big).
$$
Take $L\to\infty$ at fixed $q,h$ and absorb $(q/R)^2$ by decreasing the exponential constant. For $q<C_2R$ the uniform critical bound $\Delta_q(h)\le \Delta_q(0)\le C q^{-2}$ follows from GHS and [SlabBounds.md](SlabBounds.md). The second line of (1) follows by taking the cap interaction at half the requested thickness and using the monotone sum bound there. No exponentially small estimate at fixed aspect ratio $L/q$ follows from the discarded edge term.

## 4. Consequences

* For either matching cap and $0<h\le h_0$, there exists a field-dependent surface term $s_\alpha(h)$ such that
  $$
  0\le F_q^{\alpha\alpha}(h)-q p(h)-s_\alpha(h)=\sum_{j\ge q}e_j^\alpha(h)
    \le C q^{-2}e^{-cq/R}.
  $$
  The identity is telescoping. In particular a two-thickness average $[F_{2q}^{\alpha\alpha}(h)-F_q^{\alpha\alpha}(h)]/q$ has exponentially small pressure error at positive field. Its **field change from zero** still contains the zero-field remainder.
* The variational inequalities in [FreeGap.md, (13)](FreeGap.md) now give an error $\le C m(h)e^{-cd/R}$ in the free or aligned magnetization at depth $d\ge R$. Indeed apply the same two-sided test in the central layer at a relative field step equal to $\exp(-c' d/R)$, with $c'$ smaller than the pressure decay constant after fitting the symmetric subslab.
* For $q\ge R$ and $S_q=[F_{2q}^{\alpha\alpha}-F_q^{\alpha\alpha}]/q$, both $|S_q'(h)-m(h)|/m(h)$ and $|S_q''(h)-m'(h)|/m'(h)$ are $O(e^{-cq/R})$. Apply the Taylor and Bernstein argument of [Surface.md, Section 6](Surface.md) on the real interval $[3h/4,5h/4]$. Throughout it $R(t)\asymp R(h)$ by concavity and monotonicity. The real error divided by $hm(h)$ is now $\le C(R/q)^3e^{-cq/R}$. The logarithms from differentiating are absorbed by a smaller exponential. This assertion is for infinite transverse slabs.

## 5. A two-sided exponential envelope

The exponential scale cannot be improved uniformly by replacing $R$ by a smaller order. For $q\ge R$,
$$
 \boxed{\quad c R^{-3}e^{-Cq/R}\le e_q^\alpha(h)\le
 C q^{-3}e^{-cq/R},\qquad \alpha=0,+ .\quad} \tag{6}
$$
The lower bound uses only the hypotheses of [FreeGap.md, (1)](FreeGap.md). First, for the bulk connected pair $C_h(x)$,
$$
 C_h(x)\ge c g(R)e^{-C\|x\|_1/R}.
$$
Indeed $C_h(x)\ge G(x)-m(h)^2$ by Griffiths. At distances $\le 2r$ with $r=\lfloor\epsilon R\rfloor$ and $\epsilon>0$ small, the right side is at least $g(2r)/2$ in the axial comparison. At axial distance $r$ we also have $C_h(re_1)\le g(r)$ by GHS. As in [FreeGap.md, Section 4](FreeGap.md) the axial connected pair is log convex by the transfer representation with the centred spin. Thus the secant slope of its log on $[r,2r]$, bounded below by $-C/R$, gives the result at every larger axial separation. Reflections through coordinate diagonal planes as in the same section give the bound in terms of $\|x\|_1$. The same argument holds at $2h$ since $R(2h)\asymp R(h)$.

In a slab of $q+1$ layers consider a middle site and a block of side $\lfloor R\rfloor$ just outside the nearer face. For free caps, restore all missing bonds with zero external field outside the slab and increase the field on the exterior block to $h$. By GHS throughout this interpolation the covariance to every added site is at least the bulk covariance at $h$. For aligned caps, start in the full lattice at $h$, raise the field on the same block to $2h$, and then pin the exterior planes to plus. This time use the covariance at $2h$. In either case the absolute mean gap at the middle is at least
$$
 c h R^3 g(R)e^{-Cq/R}\ge c' m(h)e^{-Cq/R}.
$$
For odd $q$ use the variational inequality of [FreeGap.md, Section 6](FreeGap.md) with a field step $-\delta h$ for free caps and $+\delta h$ for aligned caps. By concavity $|m((1\pm\delta)h)-m(h)|\le\delta m(h)$ for $0\le\delta\le1$. Choose $\delta$ equal to half the lower bound for the relative mean gap, reducing its prefactor if needed. This gives $e_q^\alpha\ge \delta^2 h m(h)$, as required. Even $q$ follows by monotonicity. For the matching of the **precise exponential rates** see [FilmMass.md](FilmMass.md).
