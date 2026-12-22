# The bulk spin mass is the decay rate of the three film pressure errors

Use the nearest-neighbour simple cubic model at $K_c$, in positive field $h$. Transverse area goes to infinity first. For a free ($0$) or aligned ($+$) pair of faces on $q$ layers write
$$
 e_q^\alpha=p-[F_{q+1}^{\alpha\alpha}-F_q^{\alpha\alpha}],\qquad
 k_h(n)=\langle\sigma_0;\sigma_{ne_1}\rangle_h,\qquad
 \mu_h=\lim_{n\to\infty}-n^{-1}\log k_h(n).
$$
The first quantity is the magnitude of the dimensionless discrete critical Casimir force. The following claims concern its logarithmic decay, without determining its amplitude.

**Fixed field.** For every fixed $h>0$, in fact at every fixed $K>0$ on the nearest-neighbour hypercubic lattice in any dimension $d\ge2$,
$$
 \boxed{\quad \lim_{q\to\infty}-q^{-1}\log e_q^\alpha(h)=\mu_h,\qquad \alpha=0,+ .\quad} \tag{1}
$$

Section 4 gives the fixed-field proof using classical Ising results and Ott’s ratio weak mixing. It does not depend on the critical estimates or the magnetic scaling theory.

**Joint weak-field and thick-film limit at $K_c$ in three dimensions.** Use the magnetic normalization $s_L$ of [Goel](https://hexagonmath.org/pdf/2612.03270v2#page=3), the zero-field standard deviation of the Gaussian-weighted spin sum at scale $L$. Fix $t>0$, let $h=t/s_L$ and denote the positive continuum spectral gap at parameter $t$ by $\mathfrak m(t)$. Under the magnetic inputs below, along **every** sequence $L\to\infty$, $q/L\to\infty$,
$$
 \boxed{\quad -\frac{L}{q}\log\big[L^3 e_q^\alpha(t/s_L)\big]\ \longrightarrow\ \mathfrak m(t),\qquad \alpha=0,+ .\quad} \tag{2}
$$
Replacing $L^3$ by $q^3$ has no effect on (2). Dropping the normalization entirely could change the limit when $q/L$ grows slowly. The same limits hold for the full width $e_q^0+e_q^++2u_q$ and the smaller width $\min(e_q^0,e_q^+)+u_q$ of [SlabBounds.md](SlabBounds.md). Section 5 proves them also for the mixed error $u_q$ separately.

For (2) we take as inputs [Goel, Theorems 1.1–1.3 and Section 6](https://hexagonmath.org/pdf/2612.03270v2), specifically the continuum convergence and density of positive-time tests, $\mathfrak m(t)=\mathfrak m(1)t^{1/y_h}$, the interior ratio bound, and the **fixed scaled distance** pin estimate (6.3). We also use $s_L\asymp L^3\sqrt{g(L)}$, $m(h)\asymp\sqrt{g(L)}$ and the zero-field estimates in [Screening.md](Screening.md). These are deductions from recent preprints, without independent verification of the preprint inputs.

## 1. A local contraction inside the slab

We work in the laterally infinite free slab at field $h$. The base law here has **no** additional pins. At $K_c$, conditioning on a whole intermediate plane separates its two sides. Indeed the Ding–Song–Sun comparison bounds the effect of distant plus versus minus conditions by its zero-field free value on the underlying subgraph, in turn bounded by the critical bulk plus-shell estimate. The finite-region Markov property therefore passes to the infinite transverse limit. Section 4 treats general fixed $K$ by using only the finite-section Markov property. Write $E$ for its expectation. Let $F\ge0$ be increasing, supported on a finite subset of the right face, with $EF=1$. For any $V$ put $D(F,V)=E[F\mid V+]-E[F\mid V-]$. Let $u_j^*$ be the supremum of these ranges over subsets of cubes of radius $a$ with centre at depth $j$ from the left, using layer numbers $0,\ldots,q-1$ and clipping the cubes to the slab.

For the fixed-field case set $L=1$, $a=0$ (singletons), $\mathfrak m=\mu_h$. In the joint case put $\mathfrak m=\mathfrak m(t)$ and take $a=\lfloor\lambda L\rfloor$ for sufficiently small fixed $\lambda>0$ as in Goel (6.3). For any $0<\nu<\mathfrak m$ there are constants $b,J$ with $J>4b+10$, independent of $q$ and in the joint case of sufficiently large $L$, such that
$$
 u_j^*\le e^{-\nu b}
       \max_{|k-j|\le bL}u_k^*,
 \qquad \min(j,q-1-j)\ge J L . \tag{3}
$$
The maximum ranges over layer indices. We give details because the homogeneous estimate cannot be applied at the free face.

Choose a large fixed $r$, to be set before $J$. Consider the radius-$a$ cube $V$ at an interior centre $z$ and the separating shell at Euclidean distances $[rL,rL+1)$ about $z$ in the joint case. In the fixed-field case use the max norm and integer $r$. Split into patches $T$ each contained in a radius-$a$ cube centred on the shell. There are at most $C_\lambda r^3$ patches (also for singletons with $L=1$). For
$W_\pm=1_{\{V\pm\}}/\Pr(V\pm)$,
the range on $T$ of the conditional expectation of $W_\pm$ is bounded by
$$
 C_\lambda e^{-\mathfrak m r}. \tag{4}
$$
Here and below constants in this display are independent of $r$. In the homogeneous infinite-volume law (4) is exactly the content of [Goel, (6.3)](https://hexagonmath.org/pdf/2612.03270v2#page=14) in the joint case, enlarging $T$ to its cube by spin monotonicity. For singletons the range is bounded by $C_h k_h(r)$, since reflection Cauchy–Schwarz across an axial midpoint bounds the covariance at any displacement by the axial covariance at its largest coordinate. The constants for the two singleton signs are finite at fixed field. Log convexity of $k_h$ implies $k_h(r)\le k_h(0)e^{-\mu_h r}$.

**Local transfer of (4).** At fixed field, for this fixed $r$, uniqueness gives convergence of all the finitely many local joint probabilities uniformly in boundary conditions as $J\to\infty$. This suffices to preserve (4) up to a factor of two in its constant. In the joint limit the all-equal assignments can be extremely rare. The following argument gives the required *relative* control.

In the full lattice let $W$ be the normalized indicator of any assignment on the union of the two cubes in (4). Condition on the spins of a separating cube boundary at distance $\lfloor J L/2\rfloor$ from $z$. For any assignment the conditional probability differs from the unconditioned one by relative error at most $C J^3e^{-cJ}$, for $J\ge 10(r+2)$. Test first against $H$, the normalized indicator of **all plus or all minus** on the outer boundary. Reveal a separating shell of radius $\lfloor J L/4\rfloor$ in patches of radius at most $L$. Each increment of the conditional mean of $W$ is bounded by a constant, by the bounded-ratio clause of [Huang, Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) applied to its entire support versus the revealed subset. The expected absolute increment for $H$ is at most its unconditional range on the current patch by [Screening.md, Section 1](Screening.md), using $-H$ for the minus sign. This range is at most $C e^{-cJ}$ by Goel (1.2). The martingale covariance formula bounds $|E_{\rm bulk}(WH)-1|$ by $C J^3e^{-cJ}$.

For a general boundary assignment, compare instead the conditional joint law on the two cubes with its unconditional law. The ratio of their masses at any two configurations is extremized, as the boundary varies, by comparing the all-plus with the all-minus configurations on the two cubes and on the boundary. More precisely the FKG lattice condition makes the log ratio between all-plus and all-minus boundary laws increasing in the inside spins. Its range is the extreme log cross ratio, $O(J^3e^{-cJ})$ by the preceding four estimates. For any intermediate boundary assignment the same log ratio against the all-minus law is increasing, and so is its difference from the extreme ratio in the opposite order. Its range is thus at most the extreme range. Normalization bounds the absolute log ratio by this range. Averaging over any exterior law gives the stated relative estimate, after changing constants. This also applies to marginals. All unconditional ratios for separated cubes are bounded by Huang's conditional odds estimate. Taking $J$ sufficiently large depending on $r$, the extra error is smaller than $e^{-\mathfrak m r}$. This proves (4) inside the slab.

**Two shells.** Following [Goel, Section 6.3](https://hexagonmath.org/pdf/2612.03270v2#page=14), reveal the first shell in the stated patches. Let $B$ include the shell and its interior. Each increment for $F$ is bounded by $D(F,B)$, since every conditional mean is between the values for the two extreme assignments on $B$. The expected absolute increment for each $W_\pm$ is bounded by (4). The martingale covariance formula gives
$$
 D(F,V)\le C_\lambda r^3 e^{-\mathfrak m r}D(F,B).
$$
Now reveal a second shell at radius $(1+\rho)rL$, rounded up, with $0<\rho<1/4$ fixed and the same patch size. The normalized indicators of $B\pm$ have uniformly bounded conditional means throughout this reveal by the bounded-ratio clause, since the relative clearance is fixed. For $F$ use the expected absolute increment bound on each patch. Therefore
$$
 D(F,B)\le C_{\lambda,\rho} r^3
 \max_{|k-j|\le(1+2\rho)rL}u_k^* .
$$
Take $\rho$ with $(1+2\rho)\nu<\mathfrak m$, then $r$ large so the polynomial factors are absorbed by the slack in the exponential. Finally increase $J$ as above. This proves (3) with $b=(1+2\rho)r$, using monotonicity under enlarging the initial patch to $V$.

## 2. Closing the free end

Let $n=q/L$ and keep $b,J$ fixed as $n\to\infty$. Put $U=\sup_{j<JL}u_j^*$. This is bounded by the conditional odds estimate. On the right, stop the recurrence as soon as $q-1-j<JL$. The exit point is still at least $(J-b)L$ from that face, so its range is bounded by a constant independent of the support of $F$. Iterating (3) gives
$$
 u_j^*\le
 e^{-\nu(j/L-J)}U + C e^{-\nu((q-1-j)/L-J)}
 \qquad(JL\le j\le q-1-JL). \tag{5}
$$
Indeed each step moves at most $bL$ and costs $e^{-\nu b}$. Any chain staying inside indefinitely contributes zero since all interior ranges are bounded.

The first term in (5) could otherwise dominate the answer at the left face. Take a plane at $d=\lfloor\epsilon q\rfloor$ for fixed $0<\epsilon<1/4$. For **any** cube patch at $j<JL$, reveal that plane in radius-$a$ blocks. Each increment for the normalized indicator of the patch being all plus or all minus is bounded by $C_\epsilon e^{-c\,d_\parallel/q}$, with $d_\parallel$ the lateral distance to the revealed block. This follows from [Screening.md, (2) and (4)](Screening.md), now with vertical clearance at least $\epsilon q/2$. Every expected absolute increment for $F$ is at most $u_d^*$. The sum of the lateral weights is $O_\epsilon(n^2)$. The countable reveal is justified by bounded martingale convergence and summability. Thus
$$
 U\le C_\epsilon n^2 u_d^*.
$$
Substitute (5) at $d$. The coefficient $C_\epsilon n^2 e^{-\nu(d/L-J)}$ tends to zero, so the term returning to the left face can be absorbed. It follows that
$$
 u_d^*\le C_{\epsilon,J}e^{-\nu(1-\epsilon)n}. \tag{6}
$$
This argument uses FKG and the lateral estimate in the slab, without assuming a full-space mixing bound for a block touching the free surface.

Apply the same plane reveal to the normalized positive tilt $W$ of a left cap patch of side at most $q$. As in [Screening.md, (3)–(5)](Screening.md), $\log E[WF]\le C_\epsilon n^2 u_d^*$. Let $F$ range over normalized tilts of increasing finite subsets of the right face. To take the transverse pressure limit, first partition the left face of a finite section into $q$-patches and use GHS subadditivity. For an interior patch its ratio is the expectation of its unnormalized tilt under the right-capped law divided by the expectation under the free law. By Griffiths monotonicity the numerator is bounded above by the infinite-section numerator with the right face tilted, obtained by increasing finite tilts. The denominator converges to its free infinite-section value uniformly as the distance to the lateral exterior grows, by comparing to a centred smaller box. At fixed $q$ the neglected outer strip has vanishing fraction and its log ratios are bounded by $2K_c q^2$. Thus
$$
 \Delta_q\le C_{\epsilon,J}q^{-2} n^2e^{-\nu(1-\epsilon)n}.
$$
To bound the increments use [SlabBounds.md, (2)](SlabBounds.md) at $\lfloor(1-\epsilon)q\rfloor$. Letting first $\epsilon\downarrow0$ and then $\nu\uparrow\mathfrak m$ in the resulting logarithmic bound proves the lower limit in (1) and (2) for the negative logarithms.

## 3. The reverse rate from the central layers

For odd $q$, the fixed-vector variational argument in [FreeGap.md, Section 6](FreeGap.md) gives
$$
 e_q^\alpha(h)\ge \tfrac14 h m(h)
 \left[\min\{1,\ |M_\alpha(h)-m(h)|/m(h)\}\right]^2 ,
 \tag{7}
$$
where $M_\alpha$ is a central mean in the $q+1$ layer slab with the indicated faces. Use a relative field step of half the truncated relative gap, towards lower field for free caps and higher field for aligned caps. Concavity bounds the change of bulk mean by the step times $m(h)$. Even $q$ follows by $e_q^\alpha\ge e_{q+1}^\alpha$.

At fixed field the free mean gap is at least $h\,k_h((q+1)/2)$ by restoring just the field of the nearest exterior axial site after restoring all bonds with zero exterior field. This uses GHS. For the aligned cap, first raise the field of that site by one and then pin both exterior planes to plus. The first gain alone is $k_h((q+1)/2)\tanh(1)/(1+m(h)\tanh(1))$ by single-site reweighting. The definition of $\mu_h$ and (7) give the upper logarithmic limit in (1).

In the joint limit we need an axial lower bound with a uniform prefactor. For every $\eta>0$ there is a fixed $B$ so that for all large $L$,
$$
 k_{t/s_L}(j)\ge c_{\eta,t}g(L)e^{-(\mathfrak m(t)+\eta)j/L}
 \qquad(j\ge BL). \tag{8}
$$
Here is why the prefactor survives the joint limit. As in [Goel, Section 6.1](https://hexagonmath.org/pdf/2612.03270v2#page=12), take a real bounded Lipschitz function of finitely many smooth compact positive-time spin smears. Its centred continuum vector can be chosen to have nonzero projection in the spectral band $[\mathfrak m(t),\mathfrak m(t)+\eta/4]$, by density of their complex span in the orthogonal complement of the vacuum and the definition of the gap. For its centred lattice version $Y_L$,
$$
 0\le a_L(j)=E_h[(\theta Y_L)\tau_jY_L]\le C\,k_h(j)/g(L).
$$
Here $\theta$ reverses the first coordinate and $\tau_j$ shifts by $je_1$. The upper bound follows by bounding the covariance by the sum of spin covariances weighted by the two single-spin Lipschitz constants. Indeed add and subtract the function from its linear majorant to obtain increasing functions and use FKG. Reflection Cauchy–Schwarz bounds every pair by $k_h(j)$ since the axial separation is at least $j$. The sum of single-spin Lipschitz constants is at most $C L^3/s_L\lesssim 1/\sqrt{g(L)}$, independent of $j$.

For each fixed $B>1$, convergence of the smears and boundedness give
$$
 \lim_{L\to\infty} a_L(\lfloor BL\rfloor)
 \ge c e^{-(\mathfrak m(t)+\eta/4)B}
$$
by the spectral representation. The positive $c$ is independent of $B$. On the other hand $k_h(L)\le g(L)$. Fix $B$ so large that the secant slope of $\log k_h$ from $L$ to $\lfloor BL\rfloor$ is at least $-(\mathfrak m(t)+\eta)/L$ for all sufficiently large $L$. Log convexity then gives (8). This uses continuum convergence only at a single fixed scaled separation, after choosing the test function.

Use a block of side $L$ just outside the nearer face, as in [Screening.md, Section 5](Screening.md). Its sites are within lattice $\ell^1$ distance $(q+1)/2+O(L)$ of the middle site. Diagonal reflections give the axial lower estimate at the $\ell^1$ distance. For the free comparison, restore the field $h$ on that block, giving at least $hL^3$ times the smallest bulk covariance to the block at $h$. For the aligned comparison, increase its field by $\epsilon h$ before pinning, giving at least $\epsilon h L^3$ times the corresponding covariance at $(1+\epsilon)h$. Since $h L^3 g(L)\asymp m(h)$, (8) yields a relative gap at least
$$
 c_{\epsilon,\eta,t}
 \exp\left[-(\mathfrak m((1+\epsilon)t)+\eta)\frac{q}{2L}\right]
$$
in both cases. Equation (7) and $hm(h)\asymp L^{-3}$ give the upper logarithmic limit in (2), after $\epsilon,\eta\downarrow0$ and using continuity of $\mathfrak m(t)$. This proves the two claims.

The factor of two from squaring the magnetic gap in (7) cancels the half-distance to the nearest face. This is why the mass measured by the pressure increments in a positive field agrees with the spin mass. The argument makes no assertion of a universal amplitude or of convergence in a bounded $q/L$ window.

## 4. Fixed positive field without critical scaling assumptions

For the fixed-field limit (1), **all recent preprint inputs can be removed**. This gives (1) for every fixed uniform coupling $K>0$, every $h>0$ and every nearest-neighbour hypercubic dimension $d\ge2$. Here are the replacements in the argument above.

**A crude finite-graph bound valid at the boundary.** At constant positive field on any finite free subgraph,
$$
 0\le C_h(x,y)\le C(h)e^{-h\,{\rm dist}(x,y)} . \tag{9}
$$
To see it, use separate fugacities $z_v=e^{-2h_v}$ for minus spins. Let $P$ be the partition polynomial after dividing by the all-plus weight. It has constant term one, and by multivariate Lee–Yang is nonzero on the open unit polydisk. Holding all activities except $z_x$ fixed, $P=A+Bz_x$ with $|B/A|\le1$, so
$m_x=(A-Bz_x)/(A+Bz_x)$ is bounded by $(1+s)/(1-s)$ on every closed polydisk of radius $s<1$. For $x\ne y$, apply Cauchy's derivative estimate in $z_y$ on a larger polydisk to get $|-2z_y\partial_{z_y}m_x|\le C_s$ on that polydisk of radius $s$. With all variables equal to $z$ this analytic function is the covariance on the positive real ray.

Every monomial of $\log P$ with nonzero coefficient has connected support. In fact setting all other activities to zero factors $P$ over the connected components of the support, because reversing spins on nonadjacent components has additive energy cost. The differentiated monomials in $4z_x z_y\partial_{z_x}\partial_{z_y}\log P$ must include $x,y$. Their degrees are therefore at least $\operatorname{dist}(x,y)+1$. Schwarz's lemma on radius $s=e^{-h}$ evaluated at $z=e^{-2h}$ proves (9). This estimate passes to the infinite slab and the full lattice. In particular the mass is positive, and positivity of the first-neighbour covariance and log convexity make it finite.

**Interior contraction.** Set $L=1$, take singleton patches, and fix a right-face site $y$ with $F=1+\sigma_y$ (normalization is inessential). Apply the interior argument of Section 1 at fixed $h$. The only bound to replace is on the conditional means of the normalized all-plus and all-minus indicators of $B$ while revealing the outer shell. For the homogeneous infinite lattice [Ott, Corollary 1.2](https://arxiv.org/pdf/1905.12928#page=5) bounds the absolute deviation of each conditional ratio from one by $C_{K,h}r^{2d}e^{-c_{K,h}\rho r}$. The bound applies to every subset of that shell. Once $r$ is fixed and large, all finitely many joint probabilities in this calculation converge to their bulk values uniformly at sufficiently large distance $J$ from both free ends, by positive-field uniqueness. Increase $J$ to keep all those conditional means below three and preserve (4). The two shells each have at most $C r^d$ patches. The polynomial factor $r^{2d}$ is absorbed by the same slack as before, giving (3) with any $\nu<\mu_h$. Formula (5) holds with a constant at the right exit because $0\le F\le2$.

**Boundary feedback for singletons.** At each site $z$ in the free slab,
$$
 D(F,\{z\})=\frac{2C_h^{\rm slab}(y,z)}{1-m_z^2}.
$$
The denominator is bounded below by $\operatorname{sech}^2(h+2dK)$ by finite energy. Take $j_0=\lfloor\epsilon q\rfloor$. For a left site $x$ of depth less than $J$, reveal singletons of that plane for the covariance of $F$ and $\sigma_x$. The martingale steps for $\sigma_x$ are bounded by two and the expected absolute steps for $F$ are at most $D(F,\{z\})$. Keep sites within lateral distance $q^2$ of $y$, using (9) to sum the remaining tail. Uniformly in $x,y$ we have
$$
 U\le C_{K,h}q^{2(d-1)}u_{j_0}^* + C_{K,h}e^{-h q^2/2}.
$$
Thus the same absorption in (5) gives $U\le C_{K,h,\epsilon,\nu}q^{2(d-1)}e^{-\nu(1-\epsilon)q}$ for all large $q$. For general $K$ perform the plane reveal in finite sections and then pass to the limit. The number of retained sites is finite for fixed $q$, (9) controls all discarded terms uniformly, and the singleton ranges converge to those of the free infinite slab by exhaustion. This argument requires no uniqueness theorem for arbitrary signs on a whole plane.

Finally the double integral of cap covariances and GHS imply
$$
 \Delta_q\le K^2\sum_{z\in\mathbb Z^{d-1}} C_h^{\rm slab}((0,0),(z,q-1)).
$$
Here the last coordinate is the height. Take the limit from finite sections by (9) and convergence of interior local averages. Keep the same cutoff $q^2$ and use the preceding estimate on $U$ for the retained terms. Polynomial factors in $q$ do not affect the exponential rate. The final monotone pressure bound and the one-site variational lower bound in Section 3 are unchanged. In particular the matched-film rate at fixed field does not require the three-dimensional estimates needed in (2).


## 5. The repulsive mixed pair has the same mass

The separate result for the mixed cap is
$$
 \boxed{\quad -q^{-1}\log u_q\longrightarrow\mu_h\quad
 \text{and}\quad
 -(L/q)\log(L^3 u_q)\longrightarrow\mathfrak m(t)\quad} \tag{10}
$$
in the two respective regimes of (1) and (2). An upper bound on the width alone would permit the mixed term to be much smaller. We isolate its tail $W_q=\sum_{j\ge q}u_j$ by a pin and a deleted interface in an otherwise homogeneous sample.

Take a slab of layers $-N,\ldots,N$ with $N>q$. Write $P$ for pinning layer zero to plus and $D$ for deleting every bond between layers $q$ and $q+1$. Let $Z,Z_P,Z_D,Z_{PD}$ denote the four partition sums on a finite free transverse section of area $A$. On factoring the cut and pinned systems, the contribution from the fixed layer cancels and
$$
 \lim_{A\to\infty}\frac{1}{A}\log\frac{Z_P Z_D}{Z_{PD} Z}
 =F_N^{+0}-F_q^{+0}+F_{N+q+1}^{00}-F_{2N+1}^{00}.
$$
At fixed $q$ this tends to $W_q$ as $N\to\infty$. Indeed it is $\sum_{j=q}^{N-1}u_j+\sum_{j=N+q+1}^{2N}e_j^0$, with the second sum vanishing by the preceding bounds.

Before taking limits, implement $P$ by adding uniform field $v$ on the pinning plane and integrate from zero to infinity. In the derivative of the log ratio, each summand is the mean of a plane spin $x$ in the intact system minus its mean after $D$, at the same $v$. In the cut system we can zero the field on $R=\{y:y_3>q\}$ without affecting $x$, where the third coordinate denotes height (use the last coordinate in general dimension). Reinstalling the bonds can only increase the mean by Griffiths. Restoring the field on $R$ then gives, by GHS, at least
$$
 h\sum_{y\in R}\operatorname{Cov}_v(\sigma_x,\sigma_y)
$$
with the covariance evaluated in the intact system at the final field and pinning strength $v$. Summing over $x$ and integrating $v$ yields a lower bound $h\sum_{y\in R}(E_P\sigma_y-E\sigma_y)$ on the log ratio.

Retain any fixed finite number of layers of $R$ and pass to the limits. Equivalently one may use the following finite-block lower estimates for each retained spin before taking limits. Local means with finite enhancements converge by positive-field uniqueness for sites receding from the edges. Pinning can only improve these lower estimates. With $m_+(k)$ the mean at height $k$ above an infinite plus plane, the result is
$$
 W_q\ge h\sum_{k>q}[m_+(k)-m(h)]. \tag{11}
$$
For (11) itself, approximate the plane by increasing finite pin sets and use monotone convergence. Pinning an entire plane separates the halves, and the resulting upper-half mean agrees with the increasing free-section limit with a plus cap. This also follows by exchanging the two increasing exhaustions in the Griffiths comparison.

At fixed field it suffices to keep $k=q+1$ and raise just the field of the axial spin at height zero by one. The exact one-site formula gives
$$
 W_q\ge h\,\frac{\tanh(1)}{1+m(h)\tanh(1)}\,k_h(q+1).
$$
In the joint limit retain $q<k\le q+L$. For each $k$ raise the field by $\delta h$ on a block of side $L$ just below the pinning plane. Pinning the plane afterwards makes the block irrelevant to $k$. GHS and (8) at $(1+\delta)t$ give
$$
 W_q\ge c_{\delta,\eta,t}\,h^2 L^4g(L)
 \exp[-(\mathfrak m((1+\delta)t)+\eta) q/L] .
$$
The prefactor is comparable to $L^{-2}$ for fixed $\delta,\eta,t$. For both limits $2W_q\le\Delta_q$ supplies the matching upper rate from Sections 2 and 4.

Finally fix $\epsilon>0$ and let $b=\lceil(1+\epsilon)q\rceil$. The lower estimate at $q$ and the upper estimate at $b$, with sufficiently small exponent slack, give $W_b/W_q\to0$. Monotonicity gives $u_q\ge(W_q-W_b)/(b-q)$. Together with the width upper bound this proves (10). In the joint limit the cost of division by $b-q$ after restoring $L^3$ is only a factor of order $L/q$. Thus the attractive and repulsive forces both detect the spin mass in positive field.
