# Both pointwise signs occur at every order from four onwards

**Question.** [D. Goel, *Any Magnetic Field Opens a 3D Ising Mass Gap and Pins Down Critical Exponents*, v2, Question 9.3](https://hexagonmath.org/pdf/2612.03270v2#page=18) asks about universal amplitude ratios and the signs of connected functions in the massive magnetic scaling field. Here we address the sign question. The statement concerns varying the positions at fixed field. It gives no rule for the sign at a prescribed tuple.

**Proposed result using the cited preprint's scaling and mixing results.** For each $t>0$ and each integer $n\ge4$, the connected density $U_n^t$ is strictly positive on a nonempty open set of pairwise distinct points and strictly negative on another. The same holds at $t<0$ by spin reversal. In particular, the alternating signs of the integrated magnetic susceptibilities cannot be extended pointwise. Neither sign is a contact term. For each sign there are open boxes of configurations on the lattice with separations proportional to the magnetic length on which the sign persists for **all sufficiently small** positive fields.

A single three-point experiment suffices for every order. Fix **any** smooth, nonnegative, nonzero compactly supported $f$. At order $n$, smear three observations with this same $f$ and integrate the other $n-3$ points over space. This partially integrated observable takes both signs as $t$ varies. By scale covariance this is equivalent to varying the common size of the three probes at fixed positive $t$. The signed integral over *all* relative positions has just one sign.

[Mass.md](Mass.md) and [Ratios.md](Ratios.md) discuss the separate amplitude part of the question. Their finite-window bounds still require information about the continuum law.

## 1. Precise inputs

Use the simple cubic nearest-neighbour Ising model at $K_c$. In the notation of Goel (1.1), let $s_L$ be the standard deviation of the Gaussian-weighted block spin at field zero, $b_L=L^3/s_L$ and $X_L(f)=s_L^{-1}\sum_x f(x/L)\sigma_x$. Assume the following inputs from [Theorems 1.1–1.3](https://hexagonmath.org/pdf/2612.03270v2#page=3) and [Proposition 8.1](https://hexagonmath.org/pdf/2612.03270v2#page=17) of that manuscript.

* $s_L$ varies regularly with index $y=3-\Delta$, $1/2<\Delta<3/4$. At field $t/s_L$ the scaled spins converge in all test-function moments to $\Phi_t$. The mean is $M t^p$ with $p=\Delta/y\in(0,1)$ and $M>0$.
* For $n\ge2$ the cumulants have continuous densities off the diagonals, no contact terms, and translation-invariant kernels integrable in all relative variables. Scaled lattice densities converge locally uniformly at distinct points. The sum rule is
  $$
  \int U_n^t(0,x_2,\ldots,x_n)\,d x_2\cdots d x_n
  =(d/dt)^{n-1}(M t^p).
  $$
* On compact positive intervals of $t$, the lattice ratio mixing bound (1.2) holds for a fixed macroscopic observation region and the exterior at rescaled distance $D$, with log ratio $O(e^{-cD})$. Covering a larger fixed region can be avoided below by rescaling $f$ to fit in the unit cube, or using a fixed multiple of $L$ as the reference length.

Scaling gives, for $a=t^{1/y}$,
$$
 U_n^t(x_1,\ldots,x_n)=a^{n\Delta} U_n^1(a x_1,\ldots,a x_n). \tag{1}
$$
Indeed compare the normalizations at $L$ and $L/a$, using $s_{L/a}/s_L\to1/t$ and $b_L/b_{L/a}\to a^\Delta$. For the negligible variation in the rescaled field, squeeze positive tests by monotone coupling and convergence of the means. Uniform moment bounds on the tests then give convergence of their joint moments.

## 2. The missing insertion identity

Let $F(t)=\operatorname{cum}_3(\Phi_t(f))$. For every $k\ge0$,
$$
 F^{(k)}(t)=\int f(x_1)f(x_2)f(x_3)
       U_{3+k}^t(x_1,\ldots,x_{3+k})\,d x_1\cdots d x_{3+k}. \tag{2}
$$
The susceptibility sum rule with only one point fixed does not by itself give (2). Here is a way to pass a homogeneous perturbation through the partially smeared cumulant.

Fix $t$ and take $u$ real with $|u|<t/2$. Let $g_D$ be smooth between zero and one, one on the cube of radius $D$ and zero outside radius $2D$. At lattice spacing $1/L$ tilt the law at $t/s_L$ by $\exp(uX_L(g_D))$. On the cube of radius $D L$ the new field is precisely $(t+u)/s_L$. Compared with the homogeneous law at this new field, the law of the spins in the support of $f$ has probability ratios in $[e^{-\epsilon_D},e^{\epsilon_D}]$ with $\epsilon_D\le C e^{-cD}$. Indeed, condition on the shell just inside the homogeneous region. Each shell assignment has positive probability. Its conditional interior law is the same for both models by the nearest-neighbour property. Under the homogeneous law the ratio bound with the shell holds for each assignment, hence for any reweighting of the shell. This reasoning uses the homogeneous mixing theorem only.

The first three raw moments of $X_L(f)$ differ by $O_f(e^{-cD})$ since the homogeneous absolute moments are uniformly bounded, by monotonicity of the mean and GHS bounds on centred moments. The cumulant differs by the same order. For fixed $D$, the tilted cumulant converges to
$$
 F_D(u)=\partial_z^3\log\mathbb E_t e^{z\Phi_t(f)+u\Phi_t(g_D)}\big|_{z=0}.
$$
Moment convergence suffices here. In finite boxes the centred Laplace transform of any nonnegative test at nonnegative background is bounded for real arguments by the zero-field sub-Gaussian bound, using the signed-field covariance comparison of [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) and integration. The zero-field variances of $X_L(f),X_L(g_D)$ are bounded by $C_f,C D^6$ respectively by covering with unit cubes and using Cauchy–Schwarz. These estimates pass to the limits and give uniform integrability for fixed $D$. In particular
$$
 |F(t+u)-F_D(u)|\le C_f e^{-cD}.
$$
On $|u|\le t/2$ the tilted field is still nonnegative. The same centred bounds, Hölder and the cumulant formula give
$|F_D^{(k+1)}(u)|\le C_{f,k}D^{3(k+1)}$ for $D\ge1$. The centring incurs no powers of the extensive mean since joint cumulants of order at least two ignore constant shifts.

For each fixed $k$ the $k$th forward difference divided by the step to power $k$ therefore differs from $F_D^{(k)}(0)$ by at most
$$
 C_k |u|^{-k}e^{-cD}+C_k |u|D^{3(k+1)}
$$
when applied to $F$ at $t$ with step $u$, $k|u|\le t/2$. Take $D$ a sufficiently large multiple of $\log(1/|u|)$. Both errors vanish. The ordinary derivative on the left exists already by (1), changing integration variables so that only the three smooth tests and a scalar prefactor depend on $t$. The derivative on the right is the integral in (2) with $k$ extra factors $g_D$. Absolute integrability in relative positions gives the limit by domination. This proves (2) for all orders.

## 3. Why a sign reversal is forced

Spin reversal and GHS give $F(0)=0$ and $F(t)\le0$. Continuity at zero follows by coupling the nonnegative test at fields $0,t/s_L$. Its expected increment tends to $Mt^p\int f$ and the uniform centred bounds give convergence of moments as $t\downarrow0$.

For every $k\ge0$, (1), (2) and dominated convergence give
$$
 \lim_{t\to\infty} t^{2+k-p}F^{(k)}(t)
 =M\,p^{\underline{2+k}}\int f(x)^3\,dx. \tag{3}
$$
Here $p^{\underline{j}}=\prod_{i=0}^{j-1}(p-i)$. Keep $x_1$ fixed and change all other variables to $a(x_i-x_1)$. The power of $a$ is $(3+k)\Delta-3(2+k)$ and the two moving tests both tend to $f(x_1)$. The integral reduces to the stated susceptibility sum rule at $t=1$. The limit is nonzero with sign $(-1)^{k+1}$. In particular $F$ is strictly negative somewhere, and all its derivatives tend to zero at infinity.

The mean value theorem now gives $F'<0$ somewhere between zero and a negative value of $F$, and $F'>0$ somewhere later. Whenever a derivative takes both signs and tends to zero at infinity, its derivative takes both signs as well. Induction and (2) prove the asserted partially smeared sign changes. Each strict sign of an integral against nonnegative weights must occur on the distinct-point locus. Equation (1) moves both configurations to any prescribed $t>0$, and continuity gives disjoint small neighbourhoods of each of their points. Local uniform convergence there gives the two lattice signs at $h=t/s_L$. As $s_L$ is continuous and strictly increasing to infinity in real $L$, this covers all small positive $h$.

## 4. A consequence for numerical reconstruction

Define $I_n^\pm(t)$ by integrating the positive and negative parts of $U_n^t(0,\cdot)$ over all relative positions. For $n\ge4$ both are strictly positive and finite. By (1)
$$
 I_n^\pm(t)=t^{p+1-n} I_n^\pm(1),\qquad
 \frac{I_n^+(t)+I_n^-(t)}{|I_n^+(t)-I_n^-(t)|}>1 .
$$
The ratio is independent of $t$. Weighted $L^1$ convergence in Proposition 8.1 gives convergence of the lattice ratio as $h\downarrow0$. The equation of state fixes the difference alone. Replacing the cumulant by its absolute value and then assigning its integrated sign gives a nonvanishing relative bias even in the scaling limit.

