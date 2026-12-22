# Exponential lateral decay in a critical free slab via a single pair of sources

Let $S_q=\mathbb Z^2\times\{1,\ldots,q\}$ have free faces, zero field and nearest-neighbour coupling $K_c$ of the simple cubic lattice. Write $G_{S_q}$ for its free two-point function. For $x=(\bar x,x_3)$ and $y=(\bar y,y_3)$ put $d_\parallel(x,y)=\|\bar x-\bar y\|_\infty$ and
$$
 X_R=\sup\{G_{S_q}(x,y):d_\parallel(x,y)\ge R\}.
$$
Use the bulk hypotheses (5) of [SlabBounds.md](SlabBounds.md) with $p_->1$. Explicitly, for the critical axial pair $g$ and the central plus-shell magnetization $\pi$ assume
$$
 c(R/r)^{p_-}\le g(r)/g(R)\le C(R/r)^{p_+},
 \qquad 1<p_-\le p_+<2,
 \qquad \pi(r)^2\le Cg(r) \quad(1\le r\le R). \tag{1}
$$
[CapRate.md, Section 5](CapRate.md) derives these inputs from two bubble estimates and Li–Mei–Xia. Under (1) we obtain
$$
 X_R\le C g(q)e^{-cR/q}\quad(R\ge q),\qquad
 \sup_{x\in S_q}\sum_{\bar y\in\mathbb Z^2}
 G_{S_q}(x,(\bar y,k))\le C q^2 g(q) \quad (1\le k\le q).
 \tag{2}
$$
The constants are uniform in $q$ and the two heights. The same upper bounds hold after deleting sites or bonds or lowering nonnegative couplings, by comparison with the original free slab.

The point of the argument is a quadratic recurrence. A separator must transmit the effect of **two single spins**, so the field it needs to balance is bounded by the slab pair at half the separation. The cost of each patch is quadratic in that same field. Squaring at each doubling of distance supplies exponential decay.

## 1. An exact separator inequality at half the distance

Fix an integer $R\ge q$ and two sites with $d_\parallel(x,y)\ge 2R$. In a finite free rectangular exhaustion of the slab use the separator
$$
 S=\{z:\|\bar z-\bar x\|_\infty=R,\ 1\le z_3\le q\}.
$$
Take the rectangle large enough to contain $x,y$ with $S$ at distance at least $q$ from the lateral exterior. With $a=H1_{\{x\}}$, $b=H1_{\{y\}}$ for fixed $H>0$, the log partition interaction is exactly
$$
 \Psi(a+b)-\Psi(a)-\Psi(b)
 =\log(1+\tanh^2(H)G_{\rm box}(x,y))
 \ge c_H G_{\rm box}(x,y).
$$
Here $\Psi(f)=\log Z(f)-\log Z(0)$. At every $z\in S$, GHS subadditivity and the one-site field formula give
$$
 m_z(a+b)\le m_z(a)+m_z(b)
 =\tanh H\,[G_{\rm box}(z,x)+G_{\rm box}(z,y)]\le 2X_R .
$$
The [separator lemma, (4)](SlabBounds.md) supplies $h\ge0$ on $S$ with
$$
 c_H G_{\rm box}(x,y)\le 2 X_R\sum_{z\in S}h_z,\qquad
 m_z(h)\le 4X_R\quad(h_z>0). \tag{3}
$$
We fix $H=1$ from now on. All pair estimates in the source bound use the same free slab.

## 2. Cost of the vertical bands

Partition $S$ into dyadic bands $r\le \min(z_3,q+1-z_3)<2r$. Each band can be partitioned along its four faces into $O_\epsilon(R/r)$ patches of $\ell^1$ diameter at most $\epsilon r$ for a fixed small $\epsilon>0$, using singletons when $r$ is bounded. For $z,w$ in the same patch of a sufficiently large band,
$$
 G_{\rm box}(z,w)
 \ge G(z-w)-\pi(\lfloor r/2\rfloor)^2
 \ge g(\lfloor\epsilon r\rfloor)-C g(r).
$$
For the first inequality, condition the full lattice on the exterior of the finite box. The conditional covariance is bounded by the free-box pair by [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2), and each conditional mean in absolute value is bounded by the closer plus shell. The second inequality uses axial monotonicity and (1).

For active $z,w$ and $0\le t\le1$, Griffiths' inequalities and (3) give
$$
 \operatorname{Cov}_{th}(\sigma_z,\sigma_w)
 \ge G_{\rm box}(z,w)-16X_R^2
 \ge c g(r).
$$
Indeed $X_R\le g(R)\le g(r)\le1$, and the lower power in (1) permits one fixed $\epsilon$ to absorb both subtractions. For the finitely many small band widths take singletons. Their variances are at least $1-16X_R^2\ge1/2$ for all $R\ge R_0$ with fixed $R_0$, since $X_R\le g(R)\to0$.

For an active $z$ integrate the derivative of $m_z(th)$ from zero to one, retaining only terms in its patch by positive association. Equation (3) gives
$$
 \sum_{w\text{ in patch}}h_w\le C X_R/g(r).
$$
This also holds for empty patches. Summing over the separator,
$$
 \sum_{z\in S}h_z\le C X_R\sum_{r\le q\text{ dyadic}} \frac{R}{r g(r)}
 \le C' X_R\frac{R}{q g(q)},
$$
because $\sum_{r\le q\text{ dyadic}}(r/q)^{p_--1}$ is bounded. Use (3), take the lateral exhaustion, then the supremum over both sites. We have proved
$$
 \boxed{\quad X_{2R}\le C_0 \frac{R}{q}\frac{X_R^2}{g(q)}
 \qquad(R\ge\max(q,R_0)).\quad} \tag{4}
$$

## 3. Doubling and the free-trial error

Set $Y_R=2 C_0(R/q)X_R/g(q)$. Then $Y_{2R}\le Y_R^2$. Since $X_{Dq}\le g(Dq)$, (1) gives $Y_{Dq}\le C D^{1-p_-}$. Choose an integer $D\ge R_0$ independent of $q$ so that $Y_{Dq}\le1/2$. Iterating gives
$$
 Y_{2^n Dq}\le 2^{-2^n}.
$$
Monotonicity of $X_R$ between these radii, and $X_R\le g(q)$ on $[q,Dq]$, give (2)'s exponential estimate. For the sum over any plane use the exponential tail beyond $q$ and $1+C\sum_{j=1}^q jg(j)\le C' q^2g(q)$ inside, the latter by $p_+<2$.

In particular the plane-sum input of [FreeLower.md](FreeLower.md) follows from (1), since $q^{-3}\sum_{\|x\|_\infty\le q}G(x)\asymp g(q)$ by the same shell sum in three dimensions. Together with the free-trial upper estimate in [SlabBounds.md](SlabBounds.md), the overlap argument there gives
$$
 p(K_c,0)-b_q^{00}\asymp q^{-3}.
$$
This is a statement about that specific trial family. [Goel, Lemma 3.24](https://hexagonmath.org/pdf/2612.04100v1) gives a related slab bound covering additional couplings near criticality. The argument here requires no near-critical window or estimate on conditional odds. Its inputs are the critical bulk estimates (1), the separator lemma and classical correlation inequalities.

## 4. Matching mass scale and central-plane lower bound

Take $k=\lceil q/2\rceil$ and $C_q(n)=G_{S_q}((0,0,k),(n,0,k))$. Then
$$
 \begin{aligned}
 c g(q)e^{-C R/q}&\le G_{S_q}((0,0,k),(a,b,k))\le C g(q)e^{-c R/q},
 & R&=\max(|a|,|b|)\ge q,\\
 c/q&\le m_q:=\lim_{n\to\infty}-n^{-1}\log C_q(n)\le C/q .
 \end{aligned} \tag{5}
$$
In particular the order of the lateral correlation length is the thickness. These comparisons do not give a limit for $qm_q$.

To see the lower bound, use the transfer along the first coordinate. At fixed finite width in the second coordinate the infinite-length cylinder correlation has the form $\langle Dv,(T/\lambda)^n Dv\rangle$, where $D$ is the diagonal spin observable at the marked transverse site, $v$ the unit Perron vector and $T$ the symmetric positive definite transfer. Its spectral representation is a positive mixture of powers with bases in $[0,1]$. Thus it decreases and is log-convex in $n$. The free width limit preserves both properties, so the slopes of $\log C_q$ increase and $m_q$ exists.

Fix $r=\lfloor\epsilon q\rfloor$ for sufficiently small fixed $\epsilon$. For all large $q$, the same comparison with a free box as in Section 2 gives
$$
 C_q(r)\ge g(r)-\pi(\lfloor q/4\rfloor)^2\ge g(r)/2,
 \qquad C_q(\lfloor r/2\rfloor)\le g(\lfloor r/2\rfloor)\le C g(r).
$$
The secant slope from $\lfloor r/2\rfloor$ to $r$ is at least $-C'/q$. Every later slope is at least this large, so $C_q(n)\ge c g(q)e^{-C'n/q}$ for $n\ge q$. For bounded $q$ the direct chain comparison $C_q(n)\ge(\tanh K_c)^n$ suffices after changing the constant.

For completeness, by sign reflections assume $a,b\ge0$. Reflect across the vertical plane $x_1-x_2=a$, which takes $(a,b,k)$ to $(a+b,0,k)$. The origin of the marked layer and $(a,b,k)$ lie on the same closed side. Condition on spins on the reflecting plane. The two open sides are then independent and have identical conditional laws after reflection. Thus the same-side correlation minus the reflected one is an average of conditional covariances, nonnegative by positive association. For an endpoint on the mirror the comparison is equality. These claims follow first in finite reflection-symmetric free regions, then by exhaustion. Since every nearest-neighbour path between the open sides meets the reflecting plane, conditioning indeed separates them. This gives $G_{S_q}((0,0,k),(a,b,k))\ge C_q(a+b)$, and $a+b\le2R$. Combining with (2) proves (5).

## 5. Magnetic response and the crossover thickness

Keep (1). Write $m(h)$ for the bulk magnetization and $m_{q,k}(h)$ for the free slab at height $k$ in uniform field $h$. Define
$$
 h_q=\frac1{q^3\sqrt{g(q)}},\qquad R(h)=[h m(h)]^{-1/3}.
$$
For $0<h\le h_0$ with $h_0$ small and any middle height $q/4\le k\le 3q/4+1$ in the slab,
$$
 \boxed{\quad m_{q,k}(h)\asymp\min\{h q^3g(q),m(h)\}.\quad} \tag{6}
$$
With $R=R(h)$, we obtain the following estimates in the two regimes.
$$
 \begin{aligned}
 0\le 1-m_{q,k}(h)/m(h)&\le C (R/q)^{3/2} &&(q\ge R),\\
 m_{q,k}(h)/m(h)&\asymp(q/R)^3 g(q)/g(R)
 \le C(q/R)^{3-p_+} &&(q\le R).
 \end{aligned} \tag{7}
$$
Real radii in $g$ are rounded down. The field estimates use nonnegative fields. Spin reversal extends the magnetization statements to their negatives.

First, (2) summed over heights and GHS give $m_{q,k}(h)\le C h q^3g(q)$ at all heights. The bulk bound follows by Griffiths monotonicity. For a lower bound at a middle site $x$, use the free zero-field comparison in Section 2 on a cube $U$ of radius $\lfloor\epsilon q\rfloor$ about $x$. With $\epsilon$ small, $G_{S_q}(x,y)\ge c g(q)$ for all $y\in U$. For $0\le t\le c_0 h_q$ the field $t1_U$ gives means at most $Ct q^3g(q)$ everywhere by the upper bound. The pair can only increase. Thus for small $c_0$ the covariances from $x$ to $U$ remain at least $c g(q)/2$. Integrating this local field and then using monotonicity gives
$$
 m_{q,k}(h)\ge c' \min(h,h_q)q^3g(q). \tag{8}
$$
The same argument works inside a free cube of radius $q$ about its center since the slab upper bound applies by comparison. For bounded $q$ the single-spin bound $\tanh h$ suffices.

For clarity, the relation $m(h)^2\asymp g(R)$ of [Dilation.md](Dilation.md) can be obtained directly under (1). For any $s\ge1$, pin a plus shell and integrate the bulk field within it. GHS, the zero-field pair sum and the shell mean imply
$$
 m(h)\le C[\sqrt{g(s)}+h s^3 g(s)]. \tag{9}
$$
At $s=\lfloor R\rfloor$ this implies $m(h)\le C'\sqrt{g(R)}$ since $hR^3=1/m(h)$. For the reverse inequality, on the ball $\|y\|_1\le\lfloor R\rfloor$ we have
$g(R)\le G(y)\le m(h)^2+\operatorname{Cov}_h(\sigma_0,\sigma_y)$ by Griffiths. The sum of connected pairs is at most $m(h)/h$ by GHS, first on finite tori then in the limit. Dividing by the ball volume gives $g(R)\le C m(h)^2$.

For $q\le R$, $h/h_q\le C(q/R)^{3-p_+/2}$ by (1), so (8) gives the second line of (7). For $q\ge R$, the difference between bulk and slab means is at most the increase from pinning a plus shell of radius $\lfloor q/8\rfloor$ about $x$ in the slab. Indeed, pinning the shell in either system yields the same interior. By GHS this increase is bounded by the corresponding zero-field shell mean, at most $C\sqrt{g(q)}$. This gives the preliminary bound $C(R/q)^{p_-/2}$. Section 7 sharpens it to the first line of (7). For $q\ge D R$ with fixed $D$ large it gives $m_{q,k}(h)\ge m(h)/2$, while on $R\le q\le DR$ the same comparison up to a positive constant follows from (8) and (1). This proves (6).

## 6. Nonzero fields throughout any bounded crossover window

For every fixed $A>0$ and all sufficiently large $q$, uniformly over $0\le h\le A h_q$, both matching cap increments satisfy
$$
 \boxed{\quad p(K_c,h)-b_q^{00}(h)\asymp_A q^{-3},\qquad
 p(K_c,h)-b_q^{++}(h)\asymp_A q^{-3}.\quad} \tag{10}
$$
The transverse area tends to infinity at each fixed $q,h$. In particular the smaller interval using the better of the two lower endpoints still has width of this order. For upper bounds, GHS gives $\Delta_q(h)\le\Delta_q(0)$ by integration in the two cap fields. [SlabBounds.md, (2)](SlabBounds.md) gives the cubic upper bound at every $h\ge0$ under (1).

The discrete critical Casimir force per area in units of $k_BT$ is $b_q^{\alpha\alpha}-p$, the negative of this error. This is the finite-difference convention of [Vasilyev and Dietrich, Eq. (2)](https://arxiv.org/pdf/1309.7302#page=5) at thickness $q+1/2$, up to field-independent boundary conventions. Their work studies the scaling functions numerically. Here the target is a two-sided bound uniform on each bounded field window, without evaluating a scaling function.

### A local lower bound for connected pairs

For fixed $A,B>0$, on the full lattice with any nonnegative site fields $f\le A h_q$, and $\|x-y\|_1\le Bq$, we claim
$$
 \operatorname{Cov}_f(\sigma_x,\sigma_y)\ge c_{A,B}g(q). \tag{11}
$$
One may work in all sufficiently large finite free boxes containing the following construction. Pin a plus shell of radius $Mq$ around $x$, for a large fixed integer $M>2B+2$. By GHS this can only decrease the covariance. With zero interior field and this shell, the raw pair is at least $G(x-y)$ by adding the pins in the full zero-field lattice and using Griffiths monotonicity. Each mean is at most $C\sqrt{g(\lfloor Mq/2\rfloor)}$. By (1), choosing $M$ large gives covariance at least $c_B g(q)$ before turning on $f$.

On a finite graph, $Z(u)^2\operatorname{Cov}_u(\sigma_x,\sigma_y)$ is nondecreasing in any nonnegative field vector $u$. To see this take two independent copies, and let $D$ denote the set where their spins disagree. In the product of the two weights all edges from $D$ to $D^c$ cancel in the exponent. The identity for the covariance using the two spin differences gives
$$
 Z(u)^2\operatorname{Cov}_u(\sigma_x,\sigma_y)
 =2\sum_{D\ni x,y}
 Z_{D^c}(2J,2u) Z_D(2J,0)
 \langle\sigma_x\sigma_y\rangle_{D,2J,0}.
$$
Each term is nonnegative and nondecreasing by Griffiths. Use this with the shell represented by its nonnegative field on the adjacent sites. Writing $Z_+$ for the resulting partition sum inside, we get
$$
 \operatorname{Cov}_{+,f}(\sigma_x,\sigma_y)\ge
 \left[Z_+(0)/Z_+(f)\right]^2
 \operatorname{Cov}_{+,0}(\sigma_x,\sigma_y).
$$
The cost of the field is bounded uniformly in $q$. Indeed, the total zero-field plus mean is at most $C_M q^3\sqrt{g(q)}$ by summing $C\sqrt{g(d)}$ over layers at distance $d$ from the shell, using $p_+<2$. The total covariance is at most $C_M q^6 g(q)$ by GHS and comparison of free pairs with the bulk. Taylor integration gives
$$
 \log[Z_+(f)/Z_+(0)]
 \le C_M [A h_q q^3\sqrt{g(q)}+A^2 h_q^2 q^6 g(q)]\le C_{M,A}.
$$
This proves (11). No control of the full-lattice partition ratio is needed.

### How the central magnetization separates the trials

For odd $q$ let $M_F(h),M_+(h)$ denote the means averaged over the two middle layers in the slab of **$q+1$ dynamical layers** with free or aligned caps, respectively, after taking the transverse limit. We have
$$
 m(h)-M_F(h)\ge c_A h q^3g(q),\qquad
 M_+(h)-m(h)\ge c_A\sqrt{g(q)}. \tag{12}
$$
Both inequalities in (12) also hold **pointwise at every height**, with $M_F,M_+$ replaced by the free and aligned means in a slab of either $q$ or $q+1$ layers, for every integer $q\ge 1$. The pointwise comparison does not use parity.

For the first bound, embed the free slab in the full lattice initially with field $h$ only in the slab. Restoring all bonds increases its mean. Turn on field $h$ on a cube of $q^3$ sites just beyond one face at distances at most $5q$ from the marked site. The increase is at least $c_A h q^3g(q)$ by (11). Increase the remaining fields to $h$. For the second bound start with uniform $h$ in the full lattice and add field $h_q$ on that same cube. The increase is at least $c_{A+1,5} h_q q^3g(q)$ by (11). Pinning the two exterior planes to plus can only raise the mean and isolates the aligned slab. These comparisons hold by finite exhaustion. For either cap the limiting transverse average equals the infinite-slab value since, by Griffiths monotonicity, every site a fixed distance from the lateral edges admits the corresponding centered finite section as a lower bound.

Now take $q$ odd. Put $p(h)=p(K_c,h)$ and set $M_0=M_F$. For either cap $\alpha\in\{0,+\}$ and every $t\ge0$, the transfer variational argument in [CapRate.md, Section 4](CapRate.md) gives
$$
 p(t)\ge b_q^{\alpha\alpha}(h)+(t-h)M_\alpha(h).
$$
In a finite lateral section of area $N$ put $S(s)=\sum_i s_i$, $d_{\alpha,h}(s)=d_{\alpha,0}(s)\exp[h S(s)/2]$ and $x=T_h^{(q-1)/2}d_{\alpha,h}$. Then $x^{\mathsf T}x=Z_q^{\alpha\alpha}(h)$, $x^{\mathsf T}T_h x=Z_{q+1}^{\alpha\alpha}(h)$, with no exterior constants. Change only the central transfer factor, leaving $x$ fixed. Its entry ratio is $T_t(s,s')/T_h(s,s')=\exp[(t-h)(S(s)+S(s'))/2]$. Jensen's inequality gives the slope $\mathbb E_h[(S(s)+S(s'))/(2N)]$ from the central two layers of the numerator. The upper variational bound on the quotient is the finite-section Perron pressure after taking the logarithm and dividing by $N$. Pass to the limit using the preceding transverse-average comparison and convergence of the Perron pressures. Differentiating $b_q^{\alpha\alpha}(h)$ itself would also differentiate the trial vector. The bound is valid for both signs of $t-h$.

Given any $\eta>0$, GHS and (9) allow $\delta>0$ independent of $q$ so that
$$
 |m(t)-m(h)|\le m(\delta h_q)\le\eta\sqrt{g(q)}
 \quad(t,h\ge0,\ |t-h|\le\delta h_q).
$$
Indeed use (9) at $s=Dq$, first taking $D$ large and then $\delta$ small. For the aligned cap use $t=h+\delta h_q$. Convexity and (12) give
$$
 p(h)-b_q^{++}(h)\ge\delta h_q[M_+(h)-m(t)]\ge c_A' q^{-3}
$$
for suitably small $\delta$. For the free cap fix any $a>0$ and restrict first to $a h_q\le h\le A h_q$. Use $t=h-\delta h_q$ with $\delta<a$. The same calculation gives
$$
 p(h)-b_q^{00}(h)\ge\delta h_q[m(t)-M_F(h)]\ge c_{a,A} q^{-3}.
$$

### The free cap down to zero field

The statistic of [FreeLower.md](FreeLower.md) handles the vanishing linear signal at $h=0$, giving $e_j^0(0)\ge c j^{-3}$ by Section 3. Since $e_j^0(h)=p(h)-b_j^{00}(h)$ decreases in $j$ and $p(h)\ge p(0)$,
$$
 e_q^0(h)\ge\frac1q\sum_{j=q}^{2q-1}e_j^0(h)
 \ge c' q^{-3}-\frac{F_{2q}^{00}(h)-F_{2q}^{00}(0)}q
 \ge c' q^{-3}-C h^2 q^3g(q).
$$
The last step integrates the free-slab upper bound in Section 5 over the field at all $2q$ heights. Thus $h\le a h_q$ with fixed sufficiently small $a>0$ gives the desired bound. Finally the odd-$q$ bounds extend to even $q$ by $e_q^A(h)\ge e_{q+1}^A(h)$ and $h_{q+1}\asymp h_q$, adjusting the fixed window constant. This proves (10).

For the signed cuboid construction in [SlabBounds.md, Section 5](SlabBounds.md) at lengths $q,2q$, the width is therefore $\Theta_A(q^{-3})$ throughout the same field window. Indeed the first direction already loses at least $c_A q^{-3}$ on the lower side when averaging either matching increment over $[q,2q)$. Later signed replacements can only decrease that lower endpoint. The upper bound follows from the uniform finite-section estimate there and GHS. This conclusion concerns the specified construction, with no claim about alternative approximations.

## 7. A summable error bound at each depth

Write $m_{q,k}^+(h)$ for the height-$k$ mean in the slab with aligned caps. For $0<h\le h_0$, $R=R(h)$ and $d=\min(k,q+1-k)$, the bounds hold at every height:
$$
 \boxed{\begin{aligned}
 0&\le \frac{m(h)-m_{q,k}(h)}{m(h)}
 \le C\min\{1,(R/d)^{3/2}\},\\
 0&\le \frac{m_{q,k}^+(h)-m(h)}{m(h)}
 \le C(R/d)^{3/2}.
 \end{aligned}} \tag{13}
$$
The exponent here is an upper estimate on the relative error. Its summability permits the surface limit in [Surface.md](Surface.md).

First consider the two center layers of an even slab of length $j+1$, so $j$ is odd. They have identical means by reflection. Apply the fixed-vector variational inequality from Section 6 at $t=(1-\delta)h$ for the free trial, $0<\delta\le1$, and at $t=(1+\delta)h$ for the aligned trial, $\delta>0$. The two respective gaps satisfy
$$
 \begin{aligned}
 m(h)-M_F(h)&\le m(h)-m((1-\delta)h)+e_j^0(h)/(\delta h),\\
 M_+(h)-m(h)&\le m((1+\delta)h)-m(h)+e_j^+(h)/(\delta h).
 \end{aligned}
$$
This uses the secant bounds for the convex bulk pressure. Both magnetic differences are at most $\delta m(h)$ by concavity. Since $e_j^\alpha(h)\le C j^{-3}$ uniformly for $h\ge0$, either relative gap is at most
$$
 \delta+C(R/j)^3/\delta .
$$
Choose $\delta=(R/j)^{3/2}$. When this exceeds one the free relative gap is already bounded by one. The signs of the gaps follow by restoring the missing bonds for the free slab, or pinning the two exterior planes for the aligned slab.

For a site in a slab of $q\ge2$ layers fit a subslab of $2n$ layers around it with $n=\min(d,\lfloor q/2\rfloor)$, taking it as one of the two central layers. Such a subslab fits since one distance to the exterior is at least $n+1$ and both are at least $n$. Its index $j=2n-1$ is comparable to $d$. Cutting the bonds to the deleted layers gives a lower bound for the free mean by Griffiths. Pinning the subslab's two exterior planes gives an upper bound for the aligned mean by spin monotonicity. This proves (13) for $q\ge2$. At $q=1$ use the trivial bounds and $1/m(h)\le C R^{p_+/2}$ from Section 5. Taking $d$ comparable to $q$ proves the first line of (7).
