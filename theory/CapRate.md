# An exponent-free rate for finite boxes at criticality

Take the nearest-neighbour simple cubic Ising model at $K_c$ in zero bulk field. Use [the three cap increments](SlabBounds.md) in any rectangular transverse section of area $N$ with both sides at least $q$. Fixed nonnegative lateral fields that repeat along the transfer direction are allowed. With the cap interaction normalized **per transverse site**, we obtain
$$
 \Delta_q\le Cq^{-4/3},\qquad
 b_q^{+0}-\min(b_q^{00},b_q^{++})\le C' q^{-7/3}.
 \tag{1}
$$
This uses the inequality in [Li, Mei and Xia, Lemma 3.6](https://arxiv.org/pdf/2612.27027#page=10) and [Duminil-Copin and Panis, Theorem 1.3](https://arxiv.org/pdf/2404.05700#page=5). It needs neither existence of a critical exponent nor a uniform comparison of point and arm probabilities. The Li–Mei–Xia inputs in Sections 1 and 4 depend in turn on the finite-graph inequality in [Huang, Theorem 4.2 (15)](https://hexagonmath.org/pdf/2612.01421v1), via Section 4 of Li–Mei–Xia. The deductions use these recent preprints as stated. They bypass the stronger multiscale assertions in Huang's CFT construction and the free-slab input from Goel.

The two changes relative to a single-patch upper bound are to choose the location of the arm estimate by dyadic maximization and to charge the separator field at **all** distances together. Retaining the whole radial sum removes the logarithm in the three-dimensional pair estimate.

## 1. Removing the scale loss in the arm bound

Let $g(r)=G(re_3)$ be the infinite-volume critical axial pair, and $\pi(R)$ the central mean with a plus shell at radius $R$ in max norm. Li–Mei–Xia fix $\partial\Lambda_R=\Lambda_{R+1}\setminus\Lambda_R$. Write $\omega(R)=\pi(R+1)$ for their $\pi^w(R)$. Write
$$
 Q_s=\max_{1\le j\le s}j^2g(j),\qquad B(s)=\sum_{\|x\|_\infty\le s}G(x)^2.
$$
The axial comparison $g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$ and the infrared bound $g(j)\le C/j$ give
$$
 B(s)\le 1+C\sum_{j=1}^s \min(1,Q_s^2/j^2)\le C'Q_s
$$
by splitting at $Q_s$, since $Q_s\ge g(1)>0$. For $1\le L<U$ with $\omega(L)\le2\omega(U)$ and $v=\omega(U)$ sufficiently small, Li–Mei–Xia (3.9) supplies a scale $s$ with
$(U-L)v^2Q_s\le C B(s)$. Thus $(U-L)v^2\le C$. For general $R$, maximize $U\omega(U)$ over powers of two $U\le R$. Then $R\omega(R)\le2U\omega(U)$ and, for $U\ge2$, $\omega(U/2)\le2\omega(U)$. Critical continuity gives $\omega(U)\to0$, so all sufficiently large maximizers obey $U\omega(U)^2\le C$. Bounded maximizers are absorbed in the constant. Consequently
$$
 \omega(R)^2\le C/R,\qquad \pi(R)^2\le C'/R . \tag{2}
$$

## 2. The useful planar sum

Put $S_s=\sum_{j=1}^s jg(j)$. For every sufficiently large $s$ the pointwise lower bound (1.13) of Duminil-Copin–Panis implies
$$
 1\le C g(s)s S_s .
 \tag{3}
$$
Indeed the other term in their denominator, the bulk sum up to radius $4s$, is bounded by $C s S_{4s}$ by the axial comparison. Monotonicity gives $S_{4s}\le C S_s$ by bounding the extra terms by $C s^2 g(s)$.

Fix any large constant $A$. For large $r$ let $s$ be the largest $j\le r$ for which $g(j)\ge A/r$. Then
$$
 S_s\ge c_A r^{1/3}.
 \tag{4}
$$
In fact $s\to\infty$ and $S_s\ge c A s^2/r$. If $s=r$ this is more than enough. Otherwise applying (3) at $s+1$ gives $1\le C_A s S_s/r$. Substituting $s\le C_A\sqrt{r S_s}$ proves (4). The full sum $S_s$ appears directly in (3). Replacing it by $Q_s$ times a logarithm would weaken (4).

## 3. A sum over charged pairs on the separator

The interaction between the two caps is a double integral of covariances. By GHS it can only decrease on adding nonnegative lateral fields. Work with free sides. Use the nonnegative field $h$ on the middle plane in the [separator lemma](SlabBounds.md), with $w$ the two cap fields together. By (2) and comparison with a closer plus shell,
$$
 N\Delta_q\le \sum_z h_z m_z(w)\le C q^{-1/2}\sum_z h_z,\qquad
 m_z(h)\le C q^{-1/2}\quad(h_z>0).
 \tag{5}
$$
Enlarging the free section first justifies the shell comparison even near an edge.

Group sites by distance to the lateral exterior, truncated at $\lfloor q/4\rfloor$, into dyadic bands $[r,2r)$. Let $H_r$ be the sum of $h$ in this band and let $I_r$ be the active sites there. For $x,y\in I_r$ the free-box pair is at least $G(x-y)-C/r$. Indeed, condition the infinite lattice on the exterior of the box. By [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) the conditional covariance is at most the free-box pair, and the conditional means have magnitude at most $\pi(\lfloor r/2\rfloor)$. Thus for $0\le t\le1$, Griffiths' inequalities and (5) give
$$
 \operatorname{Cov}_{th}(\sigma_x,\sigma_y)\ge g(\|x-y\|_1)-C'/r .
$$
Choose $A>2C'$ in (4). For large $r$ the covariance is at least half the axial pair whenever $\|x-y\|_1\le s$. Integrate the field derivative of $m_x(th)$ and sum with weights $h_x$, dropping other nonnegative covariances by FKG. This gives
$$
 C q^{-1/2}H_r\ \ge\
 \sum_{\substack{x,y\in I_r\\ \|x-y\|_1\le s}}
 h_xh_y\,g(\|x-y\|_1).
 \tag{6}
$$

For any $1\le j\le s$, cover the band by a disjoint grid of patches of $\ell^1$ diameter at most $j$. There are at most $C Nr/(qj^2)$ patches. Indeed a side band of width at most $2r$ can be covered at that cost since both sides are at least $q$ and $j\le r$. The final band reaching the interior has $r\asymp q$ and can use the whole section. Cauchy–Schwarz on patch sums gives
$$
 \sum_{\substack{x,y\in I_r\\\|x-y\|_1\le j}}h_xh_y
 \ \ge\ c\,\frac{qj^2}{Nr} H_r^2 .
$$
Multiply by $g(j)-g(j+1)$ for $j<s$ and by $g(s)$ for $j=s$. The left sides add to at most the right side of (6), including on the diagonal, and the coefficients on the right sum with weights $j^2$ to $\sum_{j=1}^s(2j-1)g(j)\ge S_s$. Thus
$$
 H_r\le C q^{-1/2}\frac{Nr}{q S_s}
 \le C N q^{-3/2}r^{2/3}.
$$
This also holds for bounded $r$ by counting the sites and using $h_z\le\operatorname{arctanh}(C q^{-1/2})$ for large $q$ from (5) and the isolated-spin comparison. Summing over dyadic $r$ costs $O(q^{2/3})$. Substituting into (5) gives $\Delta_q\le Cq^{-4/3}$. Equation (2) of [SlabBounds.md](SlabBounds.md) at $a=\lfloor q/2\rfloor$ gives (1). Bounded $q$ are covered by the elementary bound on the cost of adding the two cap fields.

## Consequences

* For lengths $a,2a$ averaged in each direction, the transverse sides need only be at least $a$ since the cumulative directional error is at most $\Delta_a/a$. Three signed differences as in [SlabBounds.md, Section 5](SlabBounds.md) yield a finite-box interval of width $O(a^{-7/3})$. Direct transfer therefore needs at most $\exp(O(\varepsilon^{-6/7}))$ arithmetic operations to attain width $\varepsilon$. No unspecified constant enters the interval computed from the boxes.
* The explicit free-slab trial gives an upper bound $O((\log D)^{-7/3})$ on optimal two-dimensional PEPS pressure loss at criticality. The stronger conditional cubic rate remains compatible with this result.

## 4. A lower bound from the cost of the magnetization

Here the transverse width tends to infinity at each fixed $q$. Write $e_q^+=p(K_c,0)-b_q^{++}$, and let $m(h)$ denote the bulk magnetization at $K_c$. Then
$$
 e_q^+\ge \sup_{h\ge0}\left\{h\sqrt{g(q+2)}-[p(K_c,h)-p(K_c,0)]\right\}
 \ \ge\ c\frac{g(q)^2}{B(q)}
 \ \ge\ c' q^{-5}.
 \tag{7}
$$
Only the first inequality uses the variational argument. The second uses [Li–Mei–Xia, Proposition 3.5](https://arxiv.org/pdf/2612.27027#page=10). This concerns the aligned trial and the width of the pressure bounds, without assuming a free-slab decay estimate.

For odd $q=2n+1$ let $T$ be the zero-field transfer in a finite free section and $x=T^{n+1}e_+$, with $e_+$ the all-plus coordinate vector. In the normalization of [SlabBounds.md](SlabBounds.md) we have $T e_+=d(+)d_+$, with $d(+)$ the value of the zero-field half-layer weight at the all-plus configuration. Thus
$$
 Z_q^{++}=d(+)^{-2}e_+^{\mathsf{T}}T^{q+1}e_+,\qquad
 \frac{x^{\mathsf{T}} T x}{x^{\mathsf{T}}x}
 =\frac{e_+^{\mathsf{T}} T^{2n+3} e_+}{e_+^{\mathsf{T}} T^{2n+2} e_+}
 =\frac{Z_{q+1}^{++}}{Z_q^{++}}.
$$
Use the *same* $x$ for the transfer at field $h$. Its entries are
$$
 (T_h)_{s,t}=T_{s,t}\exp[h(M_s+M_t)/2],\qquad M_s=\sum_i s_i .
$$
By the variational inequality and Jensen,
$$
 p_L(h)\ge N^{-1}\log\frac{x^{\mathsf{T}} T_h x}{\|x\|^2}
 \ge b_q^{++}+h\,\overline m_L ,
$$
where $\overline m_L$ is the mean spin averaged over the two middle layers in the slab with the two plus planes $2n+3$ bonds apart. Each middle layer is $n+1$ bonds from its nearer cap.

In the infinite-length zero-field cylinder, condition on the entire layer at height zero. The two sides are independent and have the same conditional law by reflection. Hence for a fixed transverse site $i$,
$$
 \mathbb E\big[\mathbb E(\sigma_{i,n+1}\mid\sigma_{\cdot,0})^2\big]
 =\langle\sigma_{i,n+1}\sigma_{i,-n-1}\rangle .
$$
By spin reversal and monotonicity the all-plus condition maximizes the magnitude of this inner mean. Pinning the second plane to plus can only raise the mean. This bounds the corresponding middle spin from below by the square root of the displayed pair. As $L\to\infty$, the transverse average of these square roots converges to $\sqrt{g(q+1)}$. Indeed, all but a vanishing fraction of the sites admit any fixed surrounding free box, giving the lower limit by Griffiths monotonicity and then exhaustion. The bulk pair bounds each finite-cylinder pair from above. This proves the first part of (7) for odd $q$. For even $q$ use $e_q^+\ge e_{q+1}^+$.

Griffiths' inequality gives $g(q+2)\ge g(1)^2g(q)$. For $0<h\le1/2$ and $\lambda\ge1$, Proposition 3.5 gives
$$
 m(h)\le C\left[(\lambda h B(q))^{1/3}+\sqrt{g(q+1)/\lambda}\right].
$$
First fix $\lambda$ sufficiently large and then $c_0>0$ sufficiently small. At $h=c_0g(q)^{3/2}/B(q)$ this gives $m(h)\le\sqrt{g(q+2)}/2$. Convexity gives $p(K_c,h)-p(K_c,0)\le h m(h)$, proving the second inequality of (7). Finally (3) and $S_q\le Cq$ imply $g(q)\ge c/q^2$, while $B(q)\le Cq$.

### What follows about the exponent

Let $\alpha=\liminf_{q\to\infty}[-\log g(q)]/\log q$. The infrared bound and (3) imply $1\le\alpha\le3/2$, since $S_q\le q^{2-\alpha+o(1)}$ whenever $\alpha<2$, and $\alpha\ge2$ is impossible by applying (3) with any trial power between $3/2$ and $2$. Summing radial shells gives $B(q)\le q^{3-2\alpha+o(1)}$. Thus along any sequence where $g(q)=q^{-\alpha+o(1)}$, (7) gives
$$
 e_q^+\ge q^{-3-o(1)} .
$$

Even without existence of a pair exponent, **three is a limit point** of $-\log E_q/\log q$ for each of
$$
 E_q=e_q^+,\qquad E_q=b_q^{+0}-\min(b_q^{++},b_q^{00}).
$$
In particular if either of these exponents exists it equals three. To prove this, take $r\to\infty$ along a sequence attaining $\alpha$ above. Each $E_r$ is at least $r^{-3-o(1)}$. For fixed $\epsilon>0$ put $R=\lceil r^{1+\epsilon}\rceil$. [Li–Mei–Xia, Proposition 3.2](https://arxiv.org/pdf/2612.27027#page=7) gives
$$
 (R-1) \min\{\pi(R)^2,g(r)\} Q_r^\kappa\le R^{o(1)},\qquad
 \kappa=(\alpha-1)/(2-\alpha).
$$
Since $Q_r\ge r^2g(r)$, we have $R g(r) Q_r^\kappa\ge r^{\epsilon+o(1)}$. Hence $\pi(R)^2/g(r)\le r^{-\epsilon+o(1)}$. Equations (3) and (2) in [SlabBounds.md](SlabBounds.md), using a patch of diameter $r$ at thickness $4R$, give
$$
 E_{8R}\le C\Delta_{4R}/R\le r^{-3-2\epsilon+o(1)} .
$$
Letting $\epsilon\downarrow0$ shows that the upper limit of the exponent is at least three. The lower limit is at most three. Each $E_q$ decreases, with $E_q\ge cq^{-5}$. Therefore the exponent can fall by at most $O(1/(q\log q))$ per step, so three is a limit point even when the two limiting inequalities are strict.

If the bulk pair exponent exists, the lower bound $e_q^+\ge q^{-3-o(1)}$ holds for **all** large $q$. By Li–Mei–Xia Corollary 1.2 the arm then satisfies $\pi(q)^2=q^{-\alpha+o(1)}$. Using a patch of size $\lfloor q^{1-\epsilon}\rfloor$ in [SlabBounds.md, Section 3](SlabBounds.md) gives the matching upper power after $\epsilon\downarrow0$. Hence
$$
 e_q^+=q^{-3+o(1)},\qquad
 b_q^{+0}-\min(b_q^{++},b_q^{00})=q^{-3+o(1)} .
$$
These conclusions require no lower bound on the free trial and do not constrain an optimized PEPS from below.

## 5. A single bulk estimate suffices for the cubic law

In addition to the inputs in Sections 1 and 4, assume only the uniform bubble bound
$$
 B(s)\le C s^3 g(s)^2 \qquad (s\ge1). \tag{8}
$$
Then in the **infinite transverse area** limit,
$$
 \boxed{\quad
 e_q^+\asymp b_q^{+0}-\min(b_q^{++},b_q^{00})\asymp q^{-3},
 \qquad \Delta_q\asymp q^{-2}.\quad} \tag{9}
$$
No relative lower power on $g(r)/g(R)$ or arm comparison is assumed. The aligned error is bounded below by (7) and (8). For the upper bound choose $R=\lfloor q/4\rfloor-1$, so $\omega(R)=\pi(\lfloor q/4\rfloor)$. As in Section 1 maximize $U\omega(U)$ over powers of two $U\le R$ and write $v=\omega(U)$. Then $2Uv\ge R\omega(R)$ and $v\ge\omega(R)$. If $U$ is bounded, the patch $j=1$ already has $j^2g(j)\ge c R^2\omega(R)^2$ and $g(j)\ge10\omega(R)^2$ for large $R$.

For large $U$ apply Li–Mei–Xia Lemma 3.6 with $L=U/2$ and its specific scale $s=\max\{k\ge1:Q_k\ge400k^2v^2\}$. We have
$$
 U v^2 Q_s\le C B(s),\qquad
 400s^2v^2\le Q_s <400(s+1)^2v^2.
$$
Since $s^2g(s)\le Q_s$, (8) gives $B(s)\le C Q_s^2/s\le C' s v^2 Q_s$. Hence $s\ge cU$. A maximizer $j\le s$ of $j^2g(j)$ satisfies
$$
 j^2 g(j)=Q_s\ge c U^2 v^2\ge c' q^2\omega(R)^2,\qquad
 g(j)\ge400v^2\ge400\omega(R)^2 .
$$
If $j>\lfloor q/8\rfloor$, replace it by $\lfloor q/8\rfloor$. Both lower bounds still hold up to constants since $g$ decreases and the new diameter is comparable to $q$. Thus [SlabBounds.md, (3)](SlabBounds.md) gives $\Delta_q\le Cq^{-2}$. Equation (2) there gives the cubic upper bound. Conversely $\Delta_q\ge\sum_{k=q}^{2q}e_k^+\ge c q^{-2}$ by the finite telescoping inequality.

### Relation to the literature

[Chang, Liu, Ma and Xu, Theorem 2.11 (2.23)](https://hexagonmath.org/pdf/2612.02172v1) states the uniform bound $B(s)\le C\chi_s^2/s^3$ with $\chi_s=\sum_{\|x\|_\infty\le s}G(x)$. This recent preprint estimate implies (8) directly. For an integer $A>1$, split $\chi_{As}$ at $s$. Cauchy–Schwarz on the inner cube and the axial upper comparison outside give
$$
 \sqrt{B(As)}\le C\frac{\chi_{As}}{(As)^{3/2}}
 \le C_1 A^{-3/2}\sqrt{B(As)}+ C_2(As)^{3/2}g(s).
$$
Choose $A$ fixed so the first term can be absorbed, then use $B(s)\le B(As)$. Conversely $\chi_s\ge c s^3g(s)$ by restricting to $\|x\|_1\le s$, so the two upper bounds are equivalent. This formulation of (9) uses the uniform bubble estimate as reported, without asserting an independent verification of its proof.

### What suffices at finite width

From the axial lower comparison on $\|x\|_1\le r$ and (8),
$$
 r^3g(r)^2\asymp B(r),\qquad
 g(r)/g(R)\le C(R/r)^{3/2}\quad(1\le r\le R).
$$
In particular, the patch selected above gives $q^2\omega(R)^2\le Cj^2g(j)\le C'q^2g(q)$. Taking $q=4k$ proves $\pi(k)^2\le Cg(k)$. For the finite-width cubic **upper** bound it now suffices to add the estimate
$$
 B(R)\le C(R/r)^{1-\delta}B(r),\qquad \delta>0 ,
$$
from [Hübner, Theorem 1.1](https://hexagonmath.org/pdf/2612.02410v2). Indeed this implies $g(r)/g(R)\ge c(R/r)^{1+\delta/2}$. Hence all inputs to [SlabBounds.md, Section 5](SlabBounds.md) follow, with $p_+=3/2$ and $p_-=1+\delta/2$. In particular the signed finite-box interval has width $O(q^{-3})$ at lengths $q,2q$, at most $\exp(O(\varepsilon^{-2/3}))$ arithmetic operations by direct transfer for a target width $\varepsilon$. This statement uses both bubble estimates. The lower bound (9) takes the transverse area to infinity first.
