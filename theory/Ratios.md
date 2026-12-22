# Bounds on amplitudes and the two-replica length

Consider the positive-field scaling limit at the critical coupling. Write $C_t(x)$ for its connected spin covariance at scaled field $t$. The following calculations address part of [Goel, Question 9.3](https://hexagonmath.org/pdf/2612.03270v2#page=18). They give two-sided bounds on a dimensionless integrated covariance, a lower bound on $M/\mathfrak m^3$, a quantitative upper bound on $\xi_2/\xi_{\exp}$, and a comparison to the second-moment length of the [centred overlap](Overlap.md). For convergent two-sided bounds using additional bounded-region observables see [Mass.md](Mass.md).

Use the bulk scaling inputs in [Aligned.md](Aligned.md), including the normalization $s_R,b_R$, and assume the stated results of [Goel, Theorems 1.1–1.3, Corollary 7.1 and Proposition 8.1](https://hexagonmath.org/pdf/2612.03270v2). In particular the limit at $t=1$ is Euclidean invariant, has transfer spectrum bounded away from zero on the orthogonal complement of the vacuum by $\mathfrak m>0$, and has continuous radial covariance off zero with $\int C_1=pM$. We use $\xi_{\exp}=1/\mathfrak m$. The upper bound on the integrated covariance additionally uses [Envelope.md, (2)](Envelope.md), including its finite-graph input.

## 1. Removing the units

Put
$$
 a=2\Delta\in(1,3/2),\quad d=3-a,\quad p=\frac{\Delta}{3-\Delta},
 \qquad C_0(x)=c_\sigma |x|^{-a},\qquad
 \mathbb E\Phi_1(x)=M .
$$
Here and below the constant mean is understood as a density. Normalize by
$$
 L=(c_\sigma/M^2)^{1/a},\qquad f(r)=C_1(Lr)/M^2,\qquad
 I=\int_{\mathbb R^3} f(|x|)\,dx=\frac p{ML^3}.
$$
By GHS and Griffiths monotonicity of the uncentred pair,
$$
 (r^{-a}-1)_+\le f(r)\le r^{-a}. \tag{1}
$$
These inequalities pass to the limit by smearing with separated nonnegative tests, then shrinking their supports. Write $\kappa=(1+1/\sqrt3)/3$. We obtain
$$
 \boxed{\qquad I_-\le I\le I_+,\qquad
 I_-=\frac{4\pi a}{3d},\qquad
 I_+=\frac{4\pi}{d}
 \left[\frac{18\kappa(1-p)d}{p^3(3-2a)}\right]^{d/a}.\qquad} \tag{2}
$$
Thus in the specified normalization $M=(I c_\sigma^{3/a}/p)^{a/(6-a)}$ is bounded in terms of the spin dimension and the zero-field normalization.

**Derivation.** The lower bound follows by integrating (1). To see the upper bound, use the finite-torus inequality of Envelope.md in real space with $h=1/s_R$, first taking the volume limit at fixed $h$. The covariance sums converge to $\chi(h)=m'(h)$. For instance, the sum of nonnegative connected pairs is at most $m'(h)$ by the torus limit of the derivatives and Fatou. Conversely a field increment $u>0$ on a finite set increases the mean by at most $u$ times the connected-pair sum there by GHS. Exhaust the lattice, then let $u\downarrow0$. This gives equality and hence tightness of the finite-torus covariance sums. The product sum against the bounded zero-field pair converges by local uniqueness and this tightness.

With $G$ the infinite lattice pair at zero field and $C_h^{\rm lat}$ its positive-field connected counterpart,
$$
 \frac{b_R^4}{R^3}\sum_z G(z) C_h^{\rm lat}(z)
 \longrightarrow \int_{\mathbb R^3} c_\sigma |x|^{-a} C_1(x)\,dx .
$$
On a compact annulus use local uniform convergence for the positive-field density and weak convergence of the zero-field relative pair measure. The latter follows from joint test convergence and translation invariance by smearing the first point with a unit approximate identity. More explicitly the relative measures have uniformly bounded mass on compact sets by the pair-sum bound, so translating the second test by the first point changes the integral by an amount controlled by its modulus of continuity. Near zero both rescaled pairs at a lattice site $z$ are bounded by $C(R/(1+\|z\|_\infty))^{p_+}$ for $\|z\|_\infty\le R$, with $p_+<3/2$ by [Goel, (2.2)](https://hexagonmath.org/pdf/2612.03270v2#page=4). Their product is uniformly integrable there. At infinity use the exponential bound (1.3) on the connected pair. The same estimates give convergence of its square, including second moments.

Since $b_R m(h)\to M$, $b_R\chi(h)/s_R\to pM$ and $s_R b_R=R^3$, multiplication of [Envelope.md, (2)](Envelope.md) by $b_R^5/R^3$ yields
$$
 p^4 M^4 \le 18\kappa(1-p)M\int c_\sigma |x|^{-a} C_1(x)\,dx,\qquad
 p^3 I\le 18\kappa(1-p)\int |x|^{-a} f(|x|)\,dx .
$$
At fixed $I$ the last integral is maximized under $0\le f(r)\le r^{-a}$ by filling the ball $r\le s=(d I/(4\pi))^{1/d}$ to its allowed density, with zero density outside. Indeed subtract $s^{-a}$ from the objective weight before comparing equal masses. The resulting maximum is $4\pi s^{3-2a}/(3-2a)$. This gives (2).

## 2. A positive spectral measure

Put $\mu=L\mathfrak m$. There is a positive measure $W$ supported on $[\mu,\infty)$ such that
$$
 r f(r)=\int e^{-\lambda r} W(d\lambda),\qquad
 I=4\pi\int\lambda^{-2}W(d\lambda),\qquad
 \nu(d\lambda)=\frac{4\pi}{I}\lambda^{-2} W(d\lambda). \tag{3}
$$
Thus $\nu$ is a probability. Here is a direct derivation from the transfer spectrum, in the spirit of [Goel, Corollary 8.2](https://hexagonmath.org/pdf/2612.03270v2#page=17). The plane integral of the covariance is $k(s)=2\pi\int_s^\infty r f(r)\,dr$ for $s\ge0$, continuous and finite by (1) and integrability. In these rescaled units take centred spin tests with time smearing a nonnegative unit-mass bump supported in $(0,\epsilon)$ and spatial smearing $A^{-1}\psi(x/A)$, with $\psi$ smooth of compact support in the plane and unit $L^2$ norm. Pair the reflected test with the time translate by $s$ of the test. This is the Laplace transform of a positive finite measure on $[\mu,\infty)$ by the transfer spectral theorem and centring. The transverse autocorrelation tends to one and is bounded by one. Sending $A\to\infty$ then $\epsilon\downarrow0$ gives $k(s)$, also at $s=0$, by domination with the plane integral and its continuity. The spectral measures have bounded mass, so a subsequence on the compactified half line gives $k(s)=\int e^{-\lambda s}\rho(d\lambda)$ for $s>0$. Differentiating gives $W(d\lambda)=\lambda\rho(d\lambda)/(2\pi)$. This proves (3). A single spectral atom is impossible by the divergence of $r f(r)$ at zero in (1).

## 3. A lower bound on the magnetic amplitude divided by the cubed gap

For $0<\alpha<1$ let
$$
 Z=4\pi\Gamma(d)\,\alpha^{1-a}(1-\alpha)^{-d}.
$$
By (1) and (3),
$f(r)\le\alpha f(\alpha r)e^{-(1-\alpha)\mu r}
\le \alpha^{1-a}r^{-a}e^{-(1-\alpha)\mu r}$.
Integrating yields $I\mu^d\le Z$. Thus
$$
 \boxed{\qquad \frac M{\mathfrak m^3}=\frac p{I\mu^3}
 \ge\frac{p I_-^{a/d}}{Z^{3/d}} . \qquad} \tag{4}
$$
This uses only the lower bound in (2). The best choice in this estimate is $\alpha=(a-1)/2$. Even $\alpha=1/2$ yields a uniform lower bound exceeding $10^{-4}$, since $p>1/5$, $I_->2\pi/3$, $a/d>1/2$, $Z=16\pi\Gamma(d)\le16\pi$ and $3/d<2$.

## 4. Quantifying the departure from a single exponential

With the Euclidean second-moment convention $\xi_2^2=\int |x|^2 C_1(x)\,dx/(6\int C_1)$, put $z=\xi_2/\xi_{\exp}$. Formula (3) gives $z^2=\mathbb E_\nu(\mu/\lambda)^2$. For every $x>0$,
$$
 \boxed{\displaystyle
 1-z^2\ge \pi e^2 x^d
 \left[1-x^a I_+^{a/d}-
 \frac{Z^{2/d}}{4\pi}x^{a-1}\right].} \tag{5}
$$
One can maximize the right side over $x$ or simply take
$x=\min\{4^{-1/a}I_+^{-1/d},(\pi/Z^{2/d})^{1/(a-1)}\}$,
for which the bracket is at least $1/2$. The strict improvement can be small. A dimension-independent separation as $a\downarrow1$ is not obtained.

To prove (5), note that
$$
 \frac{4\pi}{I}(r^{1-a}-r)
 \le \mathbb E_\nu[\lambda^2 e^{-\lambda r}]
 \le \mu^2+\frac4{e^2 r^2}(1-z^2).
$$
The upper estimate follows by separating $\lambda^2=\mu^2+\lambda^2(1-\mu^2/\lambda^2)$ and maximizing $\lambda^2 e^{-\lambda r}$. Use $\mu^2\le (Z/I)^{2/d}$ and set $r=x I^{1/d}$. This proves (5). If $I$ itself is measured, one may use it in place of $I_+$ and omit the one-bubble input.

## 5. The centred overlap has a shorter second-moment length

Let $\xi_O$ be the second-moment length for the covariance $C_1^2$ of the centred product of two independent replicas. Equivalently use the limit of lattice second-moment lengths after rescaling, justified in Section 1. Then
$$
 \boxed{\displaystyle \xi_O/\xi_2<1/\sqrt{12} .} \tag{6}
$$
No one-bubble inequality is required for this comparison. From (3) and radial integration,
$$
 \frac{\xi_2^2}{L^2}=\mathbb E_\nu\lambda^{-2},\qquad
 \frac{\xi_O^2}{L^2}=
 \frac{\iint(\lambda+\lambda')^{-3} W(d\lambda)W(d\lambda')}
 {3\iint(\lambda+\lambda')^{-1} W(d\lambda)W(d\lambda')}.
$$
For the second ratio normalize $(\lambda+\lambda')^{-1} WW'$ to a probability. Pointwise convexity gives
$(\lambda+\lambda')^{-2}\le(\lambda^{-2}+\lambda'^{-2})/8$
with strict inequality off equality, which occurs with positive probability. The first marginal of this probability has density relative to $\nu$ proportional to
$\lambda^2\int(\lambda+\lambda')^{-1} W(d\lambda')$,
an increasing function. Its mean of the decreasing function $\lambda^{-2}$ is at most the $\nu$ mean, by the covariance inequality for oppositely ordered functions. Combining the two steps proves (6). A single Yukawa pole would give equality.

