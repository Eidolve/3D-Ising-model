# How many modes survive propagation through a critical film?

Consider the nearest-neighbour simple cubic ferromagnet at $K_c$. The transverse section is the square torus of side $q\ge3$, the transfer direction is infinite. Use the [symmetric transfer](Layer.md) $T$ with half of every layer energy on each side. Write
$$
 A=T/\lambda_1,\qquad E_i=\log(\lambda_1/\lambda_i),\qquad
 S_s=\operatorname{tr}A^s=\sum_i e^{-sE_i},\quad
 N(E)=\#\{i:E_i\le E\}.
$$
The spectrum is positive and $E_1=0$. Count degeneracies. If $X_j$ denotes the whole layer in the stationary cylinder Gibbs state, write $I_s=I(X_0;X_s)$ for Shannon mutual information in nats. Let $D_\epsilon(s)$ be the least real matrix rank giving relative Frobenius error at most $\epsilon$ for $T^s$.

The [earlier periodic calculation](extensions/Periodic.md) already gave the zero-field trace, gap, counting and fixed-error propagation laws with a separate assumption on rare assignments. Here [Odds.md](Odds.md) derives that assumption, the argument covers a magnetic window and allows thickness and accuracy to vary together. The [physical joint law](Channel.md) and [positive entrywise approximation](Relative.md) require additional arguments. The long-distance [many-copy problem](Common.md) has a different transition.

## Claims and inputs

Let $g(j)$ be the critical zero-field axial pair. Uniformly for $|h|\le H/[q^3\sqrt{g(q)}]$ with $H<\infty$ fixed, the following bounds hold under the bulk estimates specified below. All constants can depend on those estimates and on $H$. No convergence of scaling functions, conformal invariance or exact value of a critical exponent is assumed.

For integers $1\le s\le q$,
$$
 \boxed{\quad I_s\asymp \log S_{2s}\asymp \log S_s\asymp (q/s)^2,
 \qquad E_2\asymp q^{-1} .\quad} \tag{1}
$$
For some $C_0>0$ and every $E\ge C_0/q$,
$$
 \boxed{\quad \log N(E)\asymp\min\{q^2,(qE)^{2/3}\}.\quad} \tag{2}
$$
For $1\le s\le q$ and $0<\epsilon\le1/2$,
$$
 \boxed{\quad
 \log(1+D_\epsilon(s))\asymp
 \min\!\left\{q^2,\ (q/s)^2+
        \left[\frac qs\log\frac1\epsilon\right]^{2/3}\right\}.\quad} \tag{3}
$$
In particular at $s=q$ the required rank is bounded independently of the transverse area at fixed accuracy. Even at $s=q$, improving the accuracy costs a stretched exponential in $\log(1/\epsilon)$ up to lattice saturation. In contrast at $s=1$ and fixed accuracy the rank is exponential in area. These statements concern a matrix between two entire layers. A low-rank approximation in this norm still needs a representation of its singular vectors, each with $2^{q^2}$ entries in spin coordinates. Equations (1)–(3) neither bound the PEPS bond dimension of those vectors nor supply a cheap contraction algorithm.

For the fully periodic cube with pressure $p_q^{\rm per}$ and the infinite lattice with pressure $p$ at the same field, we get
$$
 \boxed{\qquad p_q^{\rm per}-p\asymp q^{-3}.\qquad} \tag{4}
$$
This includes zero field. The [massive regime](PeriodicMass.md) has a different law.

**Bulk inputs.** The deduction requires only the pair and plus-shell estimates in [Odds.md, (1)](Odds.md). These are
$$
 c(R/r)^{p_-}\le g(r)/g(R)\le C(R/r)^{p_+},
 \qquad 0<p_-\le p_+<2,\qquad \pi(r)^2\le C g(r),
$$
where $\pi(r)$ is the zero-field central mean with a positive shell of radius $r$. See [CapRate.md, Section 5](CapRate.md) for sufficient hypotheses in recent preprints. We derive the needed conditional probability comparison [directly from these inputs](Odds.md). Its bounded-ratio case also follows from [Huang, Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78). We use [Ding–Song–Sun, Theorem 1.1 and Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) and classical Ising inequalities. Of the slab results in [FreeGap.md](FreeGap.md) we need only the local full-space pair estimate (11), whose proof needs merely $p_->0$.

## 1. The trace is an information bound

Let $v$ be the positive Perron vector with $\sum v_i^2=1$. The stationary layer process has invariant law $\pi_i=v_i^2$ and transition matrix $P_{ij}=A_{ij}v_j/v_i$. The joint density of $X_0,X_s$ relative to the independent product of their marginals is
$$
 R_s(i,j)=A^s_{ij}/(v_i v_j).
$$
Consequently
$$
 \sum_{i,j}\pi_i\pi_j R_s(i,j)^2=S_{2s},\qquad
 I_s=\mathbb E_{\rm joint}\log R_s\le\log S_{2s}.
 \tag{5}
$$
The inequality is Jensen. The identity is exact for every size, temperature and field. The nontrivial direction is to obtain a matching lower bound on Shannon information.

We use a local comparison repeatedly. Surround a patch by a cube whose radius $R$ is smaller than a third of every transverse period. In a cut cylinder clip this cube to the dynamical layers. Condition on all its outer neighbours across bonds. The cube and these neighbours form a free subgraph of the ordinary lattice, with any pre-existing pins inside retained. Applying conditional odds there compares every assignment of the patch under two different outer configurations within factors $\exp(\pm C_\gamma(r/R)^\gamma)$ for $0<\gamma<p_-/2$ in the large-separation case, or within constant factors at bounded aspect. One may take a slightly smaller integer radius to include the neighbours without wrapping. Averaging over outer configurations preserves the comparison. In an infinite cylinder away from any ends, with no previous pins in the cube, this also compares with the homogeneous full lattice. It remains valid after conditioning on any more distant event. Thus no inequality for an abstract periodic graph needs to be assumed.

## 2. Upper bound on the entire spectrum

Consider $s$ steps with both endpoint layers left free, and allow transverse periods anywhere in $[q,2q]$. The endpoint mass is proportional to $A^s(i,j)$ times a positive row and a positive column factor. Use full in-layer couplings on the endpoints for this representation. Split the left endpoint into at most $C(q/s)^2$ patches of diameter at most $s/20$ for large $s$. At bounded $s$ use single sites and finite energy.

Compare any two right endpoint assignments. Reveal the left endpoint one patch at a time, conditioning on a common earlier history. The local comparison in a clipped cube of radius about $s/4$ bounds each conditional log probability difference by a constant. The patches need no separation from each other since earlier pins are allowed. Summing and taking a difference for two left assignments gives
$$
 \max_{i,i',j,j'}\left|\log
 \frac{A^s(i,j)A^s(i',j')}{A^s(i,j')A^s(i',j)}\right|
 \le C(q/s)^2=:B.
$$
For two rows of $P^s$ the ratio has maximum divided by minimum at most $e^B$ and brackets one. Average the other row against $\pi$ to get
$$
 e^{-B}\pi_j\le P^s_{ij}\le e^B\pi_j .
$$
Summing diagonal entries yields $\log S_s\le B$. For $s=q$, $P^q$ contains a fixed fraction $e^{-C}$ of the stationary averaging kernel. Subtracting that kernel and rescaling gives another stochastic matrix. Thus $e^{-q E_2}\le1-e^{-C}$, so $E_2\ge c/q$. The entire upper argument holds **at arbitrary field**, including fields outside the window in (1).

## 3. Information survives conditioning on other patches

By spin reversal take $h\ge0$. First let $1\le s\le\delta q$ for a sufficiently small fixed $\delta$. In the full lattice take two aligned $s\times s$ squares in planes at distance $s$. For each square form
$$
 Y_i=\frac1{s^2\sqrt{g(s)}}\sum_{x\text{ in square }i}(\sigma_x-m(h)).
$$
Uniformly, $\operatorname{Cov}(Y_1,Y_2)\ge c_H>0$. Indeed the short-distance lower bound [FreeGap.md, (11)](FreeGap.md) applies to every cross pair, at distance at most $3s$ in the lattice metric. The field window at $q$ is contained in a constant multiple of the one at $s$ since $g(s)/g(q)\le C(q/s)^{p_+}$ with $p_+<2$. On each square the zero-field variance of the normalized sum is bounded by a constant. Sum the pair majorant $C g(s)(s/(1+j))^{p_+}$ over the $O(1+j)$ sites at distance $j$, enlarging the constant near $s$. Integrating the field comparison for the variance bounds the centred moment generating function by $e^{C u^2}$ at every real $u$. Hence clipping each $Y_i$ to $[-B_0,B_0]$ with a fixed sufficiently large $B_0$ retains covariance at least $c_H/2$, by Cauchy–Schwarz and the uniform tail bound.

Choose a fixed large $M$. Surround both squares by an unwrapped cube of radius $Ms$ with no pins inside. Even without the odds upper bound, the clipped covariance remains at least $c_H/4$ for **every** exterior condition, including mixtures, if $M$ is large enough. Indeed the law in the cube and the full-lattice law can both be coupled below the all-plus boundary law and above the all-minus one. At each site of either square the two extreme means differ by at most $2\pi(\lfloor Ms/2\rfloor)$ by Ding–Song–Sun, removing the background field, then moving the shell closer. The expected absolute error per clipped normalized sum in a comparison with the all-plus law is thus at most
$$
 2\pi(\lfloor Ms/2\rfloor)/\sqrt{g(s)}\le C M^{-p_-/2}.
$$
The product error is bounded by $B_0$ times the sum of the individual errors. Comparing the three bounded moments gives the claim. This direct argument isolates the information lower bound from the control of rare assignments.

Now pack $k\ge c_M(q/s)^2$ square pairs with transverse centres separated by at least $4Ms$, taking $\delta$ small enough. Write $U_j,V_j$ for their spin configurations on the first and second layers. Given any preceding assignments $U_1,\ldots,U_{j-1}$, the conditional joint law of $U_j,V_j$ still has the clipped covariance bound. Against the product of its two conditional marginals this gives total variation at least $c_H/(8B_0^2)$. Pinsker's inequality gives a strictly positive lower bound on the corresponding conditional mutual information. The chain rule and data processing now imply
$$
 I_s\ \ge\ \sum_{j=1}^k I(U_j;V_j\mid U_1,\ldots,U_{j-1})
 \ \ge\ c'_H(q/s)^2 . \tag{6}
$$
No independence of different patch pairs is used.

For $s_0=\lfloor\delta q\rfloor$ one clipped pair has covariance bounded below. As a covariance of two layer functions it is at most $B_0^2 e^{-s_0 E_2}$ by the spectral theorem, hence $E_2\le C/q$. Furthermore the two clipped functions are translates of the same layer function. Subtract its cylinder mean. Its lag-$s$ covariance is a positive sum $\sum_{i\ge2} w_i e^{-sE_i}$ with $\sum w_i\le B_0^2$. Jensen applied to $x^{s/s_0}$ keeps that covariance bounded below for $s_0\le s\le q$ since $s/s_0$ is bounded. One pair and Pinsker suffice on this range. The finitely many small $q$ can be included by positivity of the transfer spectrum, nonconstant layer observables, and compactness of the allowed field intervals. This proves (1).

## 4. Counting energies and approximating the matrix

For $1\le s\le q$,
$$
 \log N(E)\le sE+\log S_s\le sE+C(q/s)^2.
$$
At $E\ge C_0/q$ choose $s$ of order $(q^2/E)^{1/3}$ rounded within the interval, using $N(E)\le2^{q^2}$ at high energies. This gives the upper bound in (2). For the lower bound, use even $s$ with $2\le s\le q$ and put $E_s=B q^2/s^3$. Then
$$
 \sum_{E_i>E_s} e^{-sE_i}\le e^{-sE_s/2} S_{s/2}\le1
$$
for fixed sufficiently large $B$. Thus $N(E_s)\ge S_s-1$. Since $S_s\ge e^{c(q/s)^2}$ and $S_s-1$ alone can be small near $s=q$, choose $B$ also large enough to include $E_2$. This gives $\log N(E_s)\ge c'(q/s)^2$ throughout. Choose the smallest even $s\ge (B q^2/E)^{1/3}$, or 2 if smaller, taking $C_0$ sufficiently large. This proves (2), with constants adjusted for integer rounding.

For (3), the optimal squared residual after rank $D$ is the sum of $e^{-2sE_i}$ beyond the first $D$, divided by $S_{2s}$ for relative error. Write $a=(q/s)^2$, $w=\log(1/\epsilon)$. Truncating at energy $(Ca+2w)/s$ suffices, since the omitted sum is at most $e^{-Ca-2w}S_s\le\epsilon^2$. Count these modes by (2), enlarging $C$ if needed. Conversely $D\ge(1-\epsilon^2)S_{2s}$ since each mode contributes at most one. This supplies $\log(1+D)\ge c a$. If $w$ is larger than a sufficiently large multiple of $a$, each mode with $E_i\le w/(2s)$ contributes at least $e^{-w}>\epsilon^2 S_{2s}$. All must be retained, giving the other term by (2). For smaller $w$ that term is already bounded by a constant times $a$. This proves (3).

## 5. Thermodynamic pressure and an inverse measurement

The doubling identity in [PeriodicMass.md, Section 1](PeriodicMass.md) compares the pressures for lengths $q,2q$ with fixed transverse area $V$. Their difference lies between $\log S_q/(2qV)$ and $\log S_q/(qV)$. For the first doubling, (1) gives the lower bound in (4). For the upper bound apply Section 2 in each direction and then at each doubled scale. The field stays fixed throughout this sum and can leave the original window. The field-uniform upper bound is therefore essential. Summing the geometric series proves (4).

The finite doubling difference is itself of order $q^{-3}$ in the critical window. In the [massive regime](PeriodicMass.md) that difference determines the entire leading pressure error up to a relative error tending to zero. The corresponding relative conclusion does not follow from the critical bounds.
