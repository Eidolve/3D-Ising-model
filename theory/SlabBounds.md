# How much pressure is lost by truncating the transfer direction?

The three boundary conditions below give lower and upper bounds at the **same** thickness. Their separation can be summed exactly. Section 1 is independent of any critical scaling assumption. Sections 2–4 study the order of the error at criticality, specifying the extra inputs.

## 1. A two-sided bound on the infinite-volume pressure

Use a free square section of side $L$ and area $N=L^2$. On $q$ dynamical layers write $F_q^{AB}=N^{-1}\log Z_q^{AB}$. A cap $A$ or $B$ is either $0$ (free) or $+$ (add field $K$ to each site of the adjacent face). For $q=1$ add both fields on the same layer. Exclude constants from fixed spins. A nonnegative bulk field is allowed. By reflection $F_q^{+0}=F_q^{0+}$. Put
$$
 b_q^{AB}=F_{q+1}^{AB}-F_q^{AB},\qquad
 \Delta_q=F_q^{++}+F_q^{00}-2F_q^{+0}.
$$
Write $p_L=N^{-1}\log\lambda$ for the Perron pressure. For every $q\ge1$,
$$
 \max(b_q^{00},b_q^{++})\le p_L\le b_q^{+0}.
 \tag{1}
$$
Both lower sequences increase and the upper sequence decreases. With
$e_q^A=p_L-b_q^{AA}$ and $u_q=b_q^{+0}-p_L$,
$$
 \boxed{\ \Delta_a=\sum_{q\ge a}(e_q^0+e_q^++2u_q),\qquad
 e_b^0+e_b^++2u_b\le\frac{\Delta_a}{b-a+1}\quad (b\ge a).\ }
 \tag{2}
$$
In particular $\Delta_a$ at half the target thickness gives a bound on the pressure error using only thinner slabs.

**Proof.** With the symmetric transfer $T$ in [Free.md](Free.md), include half the field in each diagonal factor and put $d_0=d$, $d_+(s)=d(s)\exp(K\sum_i s_i)$. Then
$Z_q^{AB}=d_A^\mathsf{T}T^{q-1}d_B$. The strictly positive spectrum at $K>0$ gives log convexity for matching caps, and Perron convergence gives the common limit of the increments. At $K=0$ all increments coincide.

For the mixed cap, form $N b_q^{+0}$ by adding one new free layer on the right. It equals the log partition function of the isolated layer plus the gain from turning on its bonds to the existing slab. In the analogous construction for $q+1$, force every spin of the **leftmost** layer to be positive by increasing its field to infinity, both before and after turning on those right bonds. Each derivative of the gain with respect to a left field is nonnegative by the second Griffiths inequality. The isolated factors on the fixed layer cancel, and the next layer now has field increment $K$. The resulting gain is exactly the one for $q$. Thus $b_{q+1}^{+0}\le b_q^{+0}$. This proves (1).

Perron factorization gives $\Delta_q\to0$ at fixed $L$. Subtracting consecutive $\Delta_q$ gives $e_q^0+e_q^++2u_q$. This proves (2). Each fixed-thickness quantity has a limit as $L\to\infty$ by the surface estimate, and $p_L\to p$. Therefore (1) and the finite bound in (2) hold with infinite transverse area. The tail equality there also holds when the limiting $\Delta_q$ tends to zero, by telescoping after taking that limit. We use the same notation in the area limit.

[CapRate.md](CapRate.md) improves the exponent-free estimate below, retaining the full planar sum. [FreeGap.md](FreeGap.md) derives the required free-slab correlation bound from the bulk hypotheses and extends the estimates to positive fields. [Surface.md](Surface.md) treats field derivatives and cancellation of surface errors.

[Mixed.md](Mixed.md) now proves the order of the mixed increment itself down to zero field. [FilmMass.md](FilmMass.md) gives a common logarithmic decay rate for all three errors at fixed positive field. [Aligned.md](Aligned.md) and [Opposite.md](Opposite.md) address the limiting critical forces with specified wall signs.

## 2. Reducing the interaction between the caps to a patch of one plane

From here on take $K=K_c$, zero bulk field, $g(r)=\langle\sigma_0\sigma_{re_3}\rangle$, and let $\pi(R)$ be the mean at the center of the cube with a plus shell at max-norm radius $R$. Write $v=\pi(\lfloor q/4\rfloor)$. For any integer $1\le j\le q/8$ with $g(j)\ge 10v^2$, we obtain, after the area limit,
$$
 \boxed{\ \Delta_q\le C\,\frac{v^2}{j^2g(j)}.\ } \tag{3}
$$
All constants here are uniform in the displayed scales. The gain over a bound based on a single reflected pair comes from summing the response induced by a whole patch.

Here is the separator argument of [Li, Mei and Xia, Lemmas 3.3–3.4](https://arxiv.org/pdf/2612.27027#page=8) in the notation needed for the slab. In a finite free system set $\Psi(f)=\log Z(f)-\log Z(0)$ and $m(f)=\nabla\Psi(f)$. Put the two cap fields $l,r$ on opposite faces, $w=l+r$, and minimize $\Psi(w-h)$ over nonnegative $h$ supported on a middle plane $S$. Then
$$
 N\Delta_q\le h\cdot m(w),\qquad m_z(h)\le 2m_z(w)\quad(h_z>0). \tag{4}
$$
For completeness, coercivity follows from the contribution of the configuration aligned with the field. At the minimum $M=m(w-h)$ satisfies $M|_S\le0$ and $h\cdot M=0$. Delete the edges between $P=\{M_x>0\}$ and its complement. Indeed, as those edges are turned on again, the derivative of $\inf_f(\Psi_J(f)-f\cdot M)$ in each such coupling is
$$
 \operatorname{Cov}_{J,f}(\sigma_x,\sigma_y)+M_x M_y
 -\langle\sigma_x\sigma_y\rangle_{J,0}\le0
$$
by [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2). The minimizer has mean $M$, is unique and varies smoothly by full support, strict positivity of the covariance matrix and $|M_x|<1$. Evaluating the cut functional at $f=w1_P$ leaves a term $\sum_{x\notin P}w_x M_x\le0$. No component inside $P$ reaches both caps. Factorization and Griffiths monotonicity therefore give $\Psi(w-h)\le\Psi(l)+\Psi(r)$. Convexity gives the first part of (4). At an active site, $m_z(h-w)=0$ by spin reversal. Monotonicity and Ding–Song–Sun Theorem 1.1 give
$m_z(h)\le m_z(h+w)-m_z(h-w)\le2m_z(w)$.

A plus shell at distance $\lfloor q/4\rfloor$ dominates the effect of the caps at every middle site. For sites close to the lateral sides, first enlarge the free section by Griffiths monotonicity. Thus $m_z(w)\le v$. For two middle sites $z,y$ away from the sides by at least $\lfloor q/4\rfloor+1$, the zero-field pair in the finite box obeys
$$
 G_{\rm box}(z,y)\ge G_{\infty}(z-y)-v^2 .
$$
Condition the infinite lattice on the exterior. Each conditional covariance is bounded above by the free-box pair by Ding–Song–Sun and each conditional mean has absolute value at most $v$ by the shell comparison.

Tile the interior of $S$ by squares of side $\max(1,\lfloor j/2\rfloor)$. In the same patch $G_\infty(z-y)\ge g(j)$ by the axial monotonicity comparison $G_\infty(x)\ge g(\|x\|_1)$ [Li–Mei–Xia, (3.1)]. For active $z,y$ in one patch, Griffiths monotonicity of the pair and (4) imply
$$
 \operatorname{Cov}_{t h}(\sigma_z,\sigma_y)\ge g(j)-5v^2\ge g(j)/2,\qquad 0\le t\le1 .
$$
For one active $z$ integrate the field derivative of $m_z(th)$, dropping nonnegative covariances from outside the patch. Thus $\sum_{y\ {\rm in\ patch}} h_y\le4v/g(j)$. Empty patches cost nothing. Each omitted edge site has $h_z\le\operatorname{arctanh}(2v)$ by comparison with an isolated spin. There are $O(qL)$ such sites at fixed $q$, and $2v<1$ under the hypothesis on $j$. Summing (4) and taking $L\to\infty$ proves (3).

## 3. What is needed for a cubic decay rate?

Suppose that for $1\le r\le R$,
$$
 c(R/r)^{p_-}\le g(r)/g(R)\le C(R/r)^{p_+},
 \quad 0<p_-\le p_+<2,\qquad \pi(R)^2\le Cg(R).
 \tag{5}
$$
Choose $j=\lfloor\epsilon q\rfloor$ with $\epsilon>0$ sufficiently small. Then (3) gives $\Delta_q=O(q^{-2})$. Equation (2) at $a=\lfloor q/2\rfloor$ proves
$$
 0\le b_q^{+0}-\max(b_q^{00},b_q^{++})
 \le b_q^{+0}-b_q^{00}\le C q^{-3}.
 \tag{6}
$$
The same order bounds $p-b_q^{++}$. The explicit free-slab PEPS of depth $n$ has pressure $b_{2n+1}^{00}$ and bond dimension at most $2^{n+1}$. Under (5) this gives an $O((\log D)^{-3})$ upper bound on the best loss at budget $D$. No contraction speed follows from this statement.

The inputs can be weakened.

* If $g(r)=r^{-\alpha+o(1)}$ and $\pi(r)^2=r^{-\alpha+o(1)}$ for $0<\alpha<2$, take $j=\lfloor q^{1-\epsilon}\rfloor$ and then let $\epsilon\downarrow0$. The upper errors are $q^{-3+o(1)}$ or smaller. [Li–Mei–Xia, Corollary 1.2](https://arxiv.org/pdf/2612.27027#page=2) deduces the arm exponent assuming the bulk pair exponent exists.
* Even without exponent existence, take the bound $\pi(R)^2\le R^{-1+o(1)}$ from their Theorem 1.1. Write $Q_s=\max_{1\le j\le s} j^2g(j)$. Their (3.4), from the [Duminil-Copin–Panis estimate](https://arxiv.org/pdf/2404.05700), gives $1\le Cg(s)sQ_s\log(2s)$, hence $Q_s\ge c\sqrt{s/\log(2s)}$. For $s=\lfloor q^{2/3-\epsilon}\rfloor$ a maximizing $j$ satisfies $g(j)\ge Q_s/s^2\gg v^2$. Equations (2)–(3) give an upper bound $q^{-7/3+o(1)}$ after letting $\epsilon\downarrow0$.

These depend on the indicated estimates in recent preprints. The [earlier $O(q^{-2})$ free-slab estimate](Free.md) uses only the classical pointwise upper bound and covariance comparison.

## 4. Is the upper bound sharp?

Under (5) and the additional **free slab** plane-sum bound in [FreeLower.md](FreeLower.md), the pressure error of the free sequence satisfies
$$
 p-b_q^{00}\asymp q^{-3}.
$$
The extra input prevents the free slab from reproducing fluctuations of the infinite cylinder on sufficiently large lateral scales. The companion proof separates their central-layer laws by the squared magnetizations of distant squares. In particular $\Delta_q\asymp q^{-2}$ by summing the free deficits in (2). These are claims for this specific family of trials under explicit lattice estimates. The lower bound does not apply to optimized PEPS.

The underlying scaling estimates are hypotheses here. [Huang](https://hexagonmath.org/pdf/2612.02399v2) and [Goel](https://hexagonmath.org/pdf/2612.04100v1) are the candidate sources discussed in the companion note. A power law for a finite list of thicknesses would give no substitute for a uniform estimate.

## 5. Finite cuboids with a computable upper and lower endpoint

To eliminate one infinite direction, for $a<b$ replace it by the signed difference of lengths $b$ and $a$ divided by $b-a$. Use matching caps in this direction for a lower bound, and one plus cap for an upper bound. This averages (1) over the intervening thicknesses. Use log partition sums **without** division by lengths of sides that are already finite. For example, if two lengths remain infinite, normalize first by their product. The operation introduces the extra division by $b-a$ and so has the correct units. Any existing caps on the transverse sides contribute fixed nonnegative fields, identical across all slices. For infinite transverse sides apply the finite inequality and pass to their limits.

Repeat until all three lengths are finite, **interchanging upper and lower choices for the subtracted term**. One fixed choice of lengths per direction needs at most eight partition functions per endpoint. It is also valid to intersect over length pairs or matching cap choices at each intermediate step. No critical exponent enters this construction.

### A uniform rate including the edges

Assume (5) with $p_->1$. For all transverse rectangles with sides at least $q$ the cap interaction still satisfies $\Delta_q\le C/q^2$, uniformly even if arbitrary nonnegative fields from other faces are present. To see this, write the mixed difference as a double integral of pair covariances in the two cap fields. By GHS these can only decrease when the other fields are added. It suffices to consider a laterally free rectangle.

Repeat Section 2, partitioning sites of the middle plane by dyadic distance to the lateral sides, capped at $q/4$. In a band of distances $[r,2r)$, $r$ dyadic, use patches of diameter $j=\lfloor\epsilon r\rfloor$ in the $\ell^1$ metric. Balls of radius $\lfloor r/2\rfloor$ fit in the box. The finite free pair is at least $g(j)-\pi(\lfloor r/2\rfloor)^2$ within a patch. The active means are still at most $2v$ because the cap field is bounded by its value in the laterally enlarged slab. By (5) one small fixed $\epsilon$ makes the covariance at least $g(j)/2$ in all sufficiently wide bands. At bounded distances use singletons, where $h_z\le\operatorname{arctanh}(2v)=O(v)$ for large $q$. A band fits in $O(N/(qr))$ grid squares of side comparable to $r$, including the entire interior when $r$ is comparable to $q$. Therefore
$$
 \Delta_q\le C\sum_{r\ {\rm dyadic},\ r\le q}\frac{g(q)}{qr g(r)}
 \le \frac{C'}{q^2}\sum_{r\ {\rm dyadic},\ r\le q}(r/q)^{p_- -1}.
$$
This is $O(q^{-2})$ for $p_->1$ and $O(q^{-2}\log q)$ if only $p_-=1$ is available.

Use the same lengths $a,2a$ on each axis. For transverse sides at least $a$, the total directional error of the averaged increment is at most $\Delta_a/a$ by (2), without needing a rectangle of width $2a$ in that estimate. Each previous signed difference multiplies the supremum of the per-site error by at most $2+1=3$. Thus each endpoint is within $13\sup\Delta_a/a$ of the bulk pressure. Under (5) with $p_->1$ the width is $O(a^{-3})$. A direct transfer costs $\exp(O(a^2))$ arithmetic operations, or $\exp(O(\varepsilon^{-2/3}))$ for width $\varepsilon$ under these hypotheses. This improves the exponent in the [four-box sufficient cost](Boxes.md) under stronger assumptions. The interval itself states when the desired precision has been reached, with no scaling input. This is an arithmetic count, not a bit complexity estimate.

### Integer calculation

The [implementation](../pressure/caps.py) uses equal and unequal bond weights $P,Q$ at $K'=\frac12\log(P/Q)$. A dynamical or cap bond contributes the common normalization $(PQ)^{-1/2}$. In a layer, propagate both possible initial weights, free and plus. At the final layer, summing with or without the additional plus factor gives all three cases. Correct the final pressure at the target decimal $K$ by at most $3|K-K'|$, since there are three bulk bonds per site.

For each integer $n$ evaluate $\log n=j\log 2+\log(n/2^j)$ where $j=\lfloor\log_2 n\rfloor$. Truncating the normalized number down at 140 binary places costs at most $2^{-140}$ in its logarithm. On $1\le u\le2$ sum $2\sum_{i=1,3,\dots,73}((u-1)/(u+1))^i/i$ with rational arithmetic. The omitted tail is at most $2\cdot3^{-75}/(75(1-1/9))$. Even for $j<10^9$, rounding the result down to 24 decimal places leaves an error below $2\cdot10^{-24}$. All interval operations after that use fractions. Decimal exponentiation only selects the nearby rational. The error bound is recomputed from the actual integers.


Run `python caps.py > caps.csv` from the pressure directory. At $K=0.221654626$ the [calculated intervals](../pressure/caps.csv) are

| Largest box | Lower | Upper |
|---|---:|---:|
| $2\times2\times6$ | 0.774172489843 | 0.817195900146 |
| $3\times3\times6$ | 0.776342146670 | 0.793393247985 |
| $4\times4\times6$ | 0.776820232782 | 0.788264230989 |

The last width is about 3.61 times the width from the [existing transverse calculation](../pressure/pressure.csv). These small integer boxes therefore do not improve those endpoints. Their advantage here is a direct bound with no binary floating-point assumption or fitted prefactor. The fixed-height comparison does not measure a critical exponent.
