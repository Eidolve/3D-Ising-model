# Isolation of the first scaling excitation

Let $P$ be the stationary one-layer Markov operator on a critical $q$ by $q$ periodic cylinder, $\pi$ its stationary law and $E_i$ the energies in [Spectrum.md](Spectrum.md). Use $g(r)$ for the bulk zero-field axial pair and $a_r=\sqrt{g(r)}$. We consider $K=K_c$ and $|h|\le H/(q^3a_q)$ for fixed $H$. All constants may depend on $H$.

**Proposed result.** Under the inputs below, there are $c,C>0$ with
$$
 \boxed{ c\le qE_2\le C,\qquad q(E_3-E_2)\ge c .} \tag{1}
$$
The first two bounds are from [Spectrum.md](Spectrum.md). Strict Perron positivity in the monotone cone [at each fixed size](../layers/Phi.md) alone would allow the next gap to close in rescaled units. We prove a uniform bound by exhibiting two conflicting consequences of such a collision. The transfer order would give two asymptotically increasing uncorrelated observables. Weak noisy measurements of the actual spins rule that out.

Choose the unit first excited eigenfunction $\phi$ increasing, and write
$$
 M_j=(q^2 a_q)^{-1}\sum_{x\text{ in layer }j}(\sigma_x-\mathbb E\sigma_x).
$$
The argument also gives $c\le\langle M_0,\phi\rangle_\pi\le C$. Thus the same mode can be recovered from an averaged spin. In particular
$$
 \sup_x \left| e^{s E_2}(P^s M_0)(x)-
       \langle M_0,\phi\rangle_\pi\phi(x)\right|
 \le C e^{-c s/q}\qquad(s\ge q). \tag{2}
$$
The factor multiplying $P^s M_0$ cancels if one normalizes in $L^2(\pi)$. Equation (2) is uniform even on very unlikely configurations. It does not give a finite-dimensional parametrization of $\phi$.

## Inputs

Use the two bulk estimates in [Odds.md, (1)](Odds.md) with $0<p_-\le p_+<3/2$, including the upper bound on the plus-shell mean. The stronger upper exponent makes the square of the pair summable on a solid box after rescaling. We use [Ding–Song–Sun](https://arxiv.org/pdf/2107.09243#page=2) (DSS) and one additional pin replacement input as stated in [Huang, Theorem 14.9](https://hexagonmath.org/pdf/2612.02399v2#page=77). For a cube $B$ of radius $r$, write $Z_B=\sum_B\sigma/(|B|a_r)$. At bulk zero field, viewed from outside a concentric cube $L B$ for one sufficiently large fixed $L$, the all-plus pin on $B$ and the tilt $\exp(tZ_B)$ give densities whose ratio tends to one uniformly as $t\to\infty$, uniformly in $r$. Likewise for the two negative signs. This formulation follows from the absolute density difference in (14.20) and the bounded ratio at fixed clearance. Changing the scale of $Z_B$ by factors bounded above and below by positive constants has no effect. We need neither a rate nor a continuum limit for this result. The pin replacement is taken as a hypothesis from a recent preprint.

## 1. Two local estimates

Pass to the infinite cylinder from finite volumes with free axial ends. Work away from the ends. Even with arbitrary external fields and pins, for unpinned sites at separation $r$ with $1\le r\le C_0 q$,
$$
 0\le \operatorname{Cov}(\sigma_i,\sigma_j)\le C_{C_0}g(r). \tag{3}
$$
Distances use the shortest periodic representatives and the max norm. Surround one site with an unwrapped cube of radius comparable to $r$, smaller than $q/4$ and excluding the other site. Conditional on its exterior, the covariance of the two sites is zero. To gain a factor at each site, use two such disjoint nonadjacent cubes and condition on their exterior. Each conditional spin mean has oscillation at most $C a_r$ by DSS, comparing the effect of plus and minus exterior spins to that in zero field, and then by Griffiths monotonicity after restoring any removed sites. Conditional independence gives (3). Use a constant at bounded distances and put $g(0)=1$. The same single-cube argument bounds the covariance of a spin with any bounded distant observable by $C a_r$ times its supremum norm. Summing (3) gives $\operatorname{Var} Z_B\le C$ even with pins and tilts. Integrating this variance inequality gives a uniform sub-Gaussian bound on centred $Z_B$. Summing over a plane gives $\|M_0\|_2\le C$.

In the original homogeneous cylinder there are $c,\epsilon_0>0$ such that
$$
 \operatorname{Cov}(\sigma_i,\sigma_j)\ge c g(r)
 \qquad(1\ll r\le\epsilon_0 q). \tag{4}
$$
In the homogeneous full lattice this is the short-distance estimate in [FreeGap.md](FreeGap.md). Indeed the zero-field pair dominates $g(3r)$, and the square of the homogeneous mean is at most $C_Hg(q)$ by the shell and local field bound. To see the latter, first use a plus boundary a distance comparable to $q$ from the observation, then turn on the field inside. DSS bounds the derivative by a sum $O(q^3 g(q))$. The same comparison with both boundary signs shows that in cubes of radii comparable to $r$, conditional central spin means under arbitrary exterior conditions have magnitude at most $C_H a_r$. Replace the two spins by these conditional means on the two disjoint shells used for (3). Their joint shell law in the cylinder and in the full lattice has density ratio in $\exp(\pm C(r/q)^\gamma)$ by local unwrapping as in [Spectrum.md, Section 1](Spectrum.md), for some $\gamma>0$. The difference of the covariances is at most $C_H (r/q)^\gamma g(r)$, giving (4) by reducing $\epsilon_0$.

## 2. Every slowly varying increasing observation has a magnetic response

Let $F$ be an increasing function of layer zero with $\|F\|_\infty\le B_0$ and $\operatorname{Cov}(F(X_0),F(X_{2q}))\ge\eta>0$. Write $W$ for the solid slab of layers between $q/2$ and $3q/2$ with integer rounding. Then
$$
 \frac1{q^3a_q}\sum_{i\in W}\operatorname{Cov}(F,\sigma_i)\ge c(\eta,B_0)>0. \tag{5}
$$

Partition layer $q$ into $O(\delta^{-2})$ patches, each in a cube $B$ of radius $r=\lfloor\delta q\rfloor$ centred on that layer. Take $L\delta<1/8$. Reveal these patches in sequence. The whole layer separates the two observations. By the martingale covariance identity and monotonicity,
$$
 \eta\le 2B_0\sum_B D(F,B),\qquad
 D(F,B)=\mathbb E[F\mid B+]-\mathbb E[F\mid B-].
$$
Indeed the expected absolute step for $F$ is at most its unconditional range on the patch. Given a previous history the step is bounded by the conditional range. Averaging the upper endpoint of this range over histories costs at most the mean given the patch plus, since this conditioning stochastically increases the history and the conditional mean increases in it. The reverse bound holds for the lower endpoint. Enlargement to $B$ increases the range.

Temporarily set the field in $LB$ to zero. In any of the pinned or tilted laws, this change in the expectation of $F$ costs at most
$$
 C B_0 |h|(Lr)^3 a_{Lr}\le C_{H,L} B_0\delta^{3-p_+/2}
$$
by Cauchy–Schwarz and (3) along the interpolation. Constants from already fixed spins cancel in the covariance derivative. In the cleaned cube the pin replacement input applies unchanged. Indeed conditioning on an outer shell reduces both the cylinder and the bulk to the same interior law, and the new exterior marginal can reweight that shell arbitrarily. More explicitly, the likelihood ratio of the two interior operations as a function of the outer assignment varies by a factor $1+o_t(1)$, independently of the exterior law. Normalizing in the new law preserves that range. Thus one can replace each pin by the corresponding tilt, then restore the original field at the same cost. The sum of field costs over the plane tends to zero as $\delta\downarrow0$ since $1-p_+/2>0$. First fix $\delta$ small, then fix $t$ large. Some cube therefore has an absolute mean shift under one tilt bounded below by a positive constant.

For $Y=Z_B-\mathbb E Z_B$, this implies $|\operatorname{Cov}(F,e^{\pm tY})|\ge c$ by Jensen. Truncating the exponential at a fixed large constant loses at most $c/2$ by the uniform sub-Gaussian bound. For an increasing Lipschitz function $u$ with constant $D$, $DY-u(Y)$ is increasing. Association then gives $\operatorname{Cov}(F,u(Y))\le D\operatorname{Cov}(F,Y)$, and negation handles decreasing functions. Consequently $\operatorname{Cov}(F,Z_B)\ge c'$. Since $|B|a_r/(q^3a_q)$ is bounded below at fixed $\delta$, association gives (5).

## 3. A quantitative correlation inequality from a weak observation

Let $D$ be a small solid box inside $W$ of side comparable to $\epsilon q$ with fixed $\epsilon>0$. Let $F,G$ be bounded increasing observations, both supported at distance at least $c_0 q$ from $D$, not necessarily separated from each other. One may also take one of them to be $\sigma_x/a_q$ for a site that far away and at least $c_0q$ from the other observation. Use $c_{F,i}=\operatorname{Cov}(F,\sigma_i)$ and $B_q=q^3g(q)$. We claim the following implication, uniformly in $q$:
$$
 \sum_{i\in D} c_{F,i}c_{G,i}\ge \alpha B_q
 \quad\Longrightarrow\quad
 \operatorname{Cov}(F,G)\ge c(\alpha)>0. \tag{6}
$$

For the normalized spin option, if the other observation is off a small cube around $x$, replace the spin by its conditional mean on the boundary divided by $a_q$. This function is increasing, bounded by Section 1, and leaves the two covariances of interest unchanged. Only this separated case of the normalized spin option is used below.

Observe $Y_i(u)=u\sigma_i+W_i(u)$ on $D$ where the $W_i$ are independent standard Brownian motions independent of the spins. At time $u$ the posterior is the original ferromagnet with field increments $Y_i(u)$. Indeed the likelihood on the path is proportional to $\exp(\sum_i \sigma_iY_i(u))$, since the quadratic term of each sign is constant. Conditional on the observations the posterior remains positively associated. Write $\mathbb E_u$ for posterior mean, $C_{ij}(u)$ for spin covariance and $c_{F,i}(u)$ for the posterior covariance of $F$ with site $i$. The innovation increments $dI_i=dY_i-\mathbb E_u\sigma_i\,du$ are martingale increments with $d[I_i,I_j]=\delta_{ij}du$, by conditioning on the observed history. Itô's formula for the normalized exponential tilt gives
$$
 d\mathbb E_u F=\sum_i c_{F,i}(u)dI_i,\qquad
 dc_{F,i}(u)=\sum_j K_{F,ij}(u)dI_j
       -\sum_j C_{ij}(u)c_{F,j}(u)\,du ,
$$
where $K_{F,ij}(u)$ is the third joint cumulant of $F,\sigma_i,\sigma_j$. The second equation follows by applying the first to $F\sigma_i$ and the two factors of $\mathbb E_u F\,\mathbb E_u\sigma_i$. These computations use only a finite observation alphabet of spins.

For $r$ the separation of $i,j$ the following bounds are uniform in the observations:
$$
 |c_{F,i}(u)|\le C a_q,\qquad |C_{ij}(u)|+|K_{F,ij}(u)|\le C g(r). \tag{7}
$$
The first is the single-site bound in Section 1. For the cumulant, condition on spins supporting $F$. Each conditional mean of the two spins differs from its posterior mean by at most $C a_q$ since these additional pins are at distance at least $c_0 q$. Their conditional covariance is bounded by (3). In the product of the three centred variables the resulting terms are thus bounded by $C(g(r)+g(q))\le C'g(r)$, also for $i=j$.

By (7) the profile vector has norm at most $C\sqrt{B_q}$ and the spin covariance operator norm is at most $CB_q$ by row sums. Moreover
$$
 \sum_{i,j\in D}|K_{F,ij}(u)|^2
 \le Cq^3\sum_{r\le Cq}(1+r)^2g(r)^2
 \le C B_q^2
$$
using $2p_+<3$. The martingale isometry and the deterministic drift bound give, for $0\le u\le b/B_q$, $0<b<1$,
$$
 \mathbb E\|c_F(u)-c_F(0)\|_2^2
 \le C(b+b^2)B_q .
$$
Thus $\mathbb E\langle c_F(u),c_G(u)\rangle$ differs from its initial value by at most $C\sqrt b\,B_q$. Choose $b$ so this is at most $\alpha B_q/2$. Total covariance and posterior association imply
$$
 \operatorname{Cov}(F,G)
 \ge \operatorname{Cov}(\mathbb E_{b/B_q}F,\mathbb E_{b/B_q}G)
 =\int_0^{b/B_q}\mathbb E\langle c_F(u),c_G(u)\rangle\,du
 \ge b\alpha/2.
$$
This proves (6).

## 4. Positive response everywhere

For $F$ as in (5) we now obtain
$$
 \operatorname{Cov}(F,\sigma_i)\ge c a_q\qquad(i\in W). \tag{8}
$$
Partition $W$ into a bounded grid of boxes of side between $\epsilon q$ and $2\epsilon q$ with $\epsilon$ fixed small enough that $10\epsilon<\epsilon_0$ in (4). Adjacent boxes touch, so use as graph edges instead the jumps by two or three grid positions in any one coordinate. Each coordinate has at least eight boxes, hence the graph is connected, since increments of one can be made by a three and a reverse two, or a reverse two and a three. The two boxes on every such edge have all cross distances between $\epsilon q$ and $10\epsilon q$, including after periodic identification.

By (5) one box $D$ has $\sum_{i\in D}c_{F,i}\ge c q^3a_q$. For each site $x$ in a graph neighbour, take $G=\sigma_x/a_q$ and use the conditional replacement described before (7). By (4), $c_{G,i}\ge c'a_q$ for every $i\in D$. Apply (6) to obtain $\operatorname{Cov}(F,\sigma_x)\ge c''a_q$. Sum this over the new box to start the next step. The grid has bounded size, so after finitely many such steps, including a return to the initial box, the constants remain positive independently of $q$. This proves (8).

In particular **any two** bounded increasing layer functions with the persistence bound of Section 2 satisfy
$$
 \operatorname{Cov}(F,G)\ge c(\eta,B_0)>0. \tag{9}
$$
Indeed (8) gives the hypothesis of (6) on a common box. Taking $F=\phi$ in (8) is legitimate since the diagonal transfer bound gives $\sup|\phi|\le C$ and $\operatorname{Cov}(\phi(X_0),\phi(X_{2q}))=e^{-2qE_2}\ge c$. Summation on layer $q$ yields $e^{-qE_2}\langle\phi,M_0\rangle_\pi\ge c$.

## 5. Excluding a collision by the order of the transfer

Suppose along a sequence $q(E_3-E_2)\to0$. By the bounds in [Spectrum.md](Spectrum.md) and subselection, the first $m\ge2$ excited modes have $qE_i\to e>0$ for $2\le i\le m+1$ and $qE_{m+2}\ge e+\eta'$ for some $\eta'>0$. Indeed $\sum_i e^{-qE_i}\le C$, so the number of modes below any fixed rescaled energy is uniformly bounded. Choose real orthonormal eigenfunctions and let $\Phi(x)$ be the vector of those $m$ values at a layer $x$. All these vectors are uniformly bounded by the diagonal bound $R_q(x,x)\le C$, where $R_s(x,y)=P^s(x,y)/\pi(y)$ and $\pi(y)$ is the stationary mass. Take $s/q\to\infty$ sufficiently slowly that $s(E_{m+1}-E_2)\to0$. For $\rho=e^{-sE_2}$ the expansion
$$
 R_s(x,y)=1+\rho\,\Phi(x)\cdot\Phi(y)+o(\rho)
$$
is uniform in both arguments. The discarded modes contribute at most $C e^{-(s-q)E_{m+2}}$ by Cauchy–Schwarz on the diagonal at time $q$.

Let $D_q=\{\Phi(x)-\Phi(x'): x\ge x'\}$ for the sitewise order. Pass to a Hausdorff limit $D$ in a fixed compact ball of $\mathbb R^m$. Let $K$ be its closed convex conical hull and $K^*=\{w:w\cdot d\ge0\text{ for all }d\in D\}$. For $x\ge x'$, $y\ge y'$, ferromagnetic log-supermodularity gives
$$
 R_s(x,y)R_s(x',y')\ge R_s(x,y')R_s(x',y).
$$
Indeed products of positive ferromagnetic bond factors and site weights are log-supermodular. Summing over the intervening spins preserves log-supermodularity, and the row and column weights cancel in this comparison. Inserting the expansion and dividing by $\rho$ proves $d\cdot d'\ge0$ for all $d,d'\in D$. Thus $K\subseteq K^*$.

If $w\in K^*$ then $f_q=w\cdot\Phi$ is within $o(1)$ in supremum norm of the increasing function
$$
 F_q(x)=\max_{x'\le x} f_q(x').
$$
In fact $f_q(x)-f_q(x')\ge-\|w\|\,d_{\mathrm H}(D_q,D)$ for every such $x'$. Given two unit vectors $w,z\in K^*$, their increasing approximations are uniformly bounded, with individual lag-$2q$ covariances tending to $e^{-2e}$. By (9), taking the simultaneous limit,
$$
 w\cdot z=\lim_q\operatorname{Cov}(w\cdot\Phi,z\cdot\Phi)>0. \tag{10}
$$
In particular $K^*\subseteq K^{**}=K$, so $K$ is self-dual. A self-dual closed cone is pointed and spans the space, since its lineality space is the orthogonal complement of its span and lies within that span. In dimension at least two such a cone has a nonzero boundary vector. A supporting hyperplane there supplies a nonzero vector in the dual orthogonal to that boundary vector, contradicting (10). This proves (1) as $q\to\infty$. For bounded $q$ use finite-size simplicity and continuity on the compact field interval.

Finally $\|P^q\|_{2\to\infty}\le\sup_x\sqrt{R_{2q}(x,x)}\le C$. Apply this smoothing after $s-q$ steps on the modes above the first excitation, then use $\|M_0\|_2\le C$ and (1) to get (2). The same diagonal estimate gives
$$
 R_s(x,y)=1+e^{-sE_2}\big[\phi(x)\phi(y)+O(e^{-cs/q})\big]\qquad(s\ge q)
$$
uniformly on every pair. In particular $S_{2s}-1=e^{-2sE_2}(1+O(e^{-2cs/q}))$ by summing the squares of the discarded eigenvalues with the trace bound at time $2q$. This makes the first-mode normalization in [Budget.md](Budget.md) valid for simultaneous increases of distance and width. The distribution of $\phi$ still matters for the entropy cost.
