# Aligned films from the bulk field and the critical Casimir amplitude

Take the simple cubic nearest-neighbour Ising ferromagnet at $K_c$. Let $F_q^{++}(h)$ be the log partition sum per unit transverse area for $q$ dynamical layers, with a pinned positive plane at each end, excluding constants from the pins. The transverse area goes to infinity **first**. Write $P(h)$ for bulk pressure and
$$
 e_q(h)=P(h)-[F_{q+1}^{++}(h)-F_q^{++}(h)] .
$$
With the [discrete force convention](https://arxiv.org/pdf/1309.7302#page=5), $-e_q$ is the critical Casimir force per area in units of $k_BT$.

The following is a conditional derivation using recent preprints as inputs. It constructs a limiting function from the bulk spin field without assuming convergence of boundary states or an expansion in corrections to scaling. No numerical evaluation of the resulting continuum functional is claimed.

## Result and inputs

Use a real length $r\ge1$, the variance normalization
$$
 s_r^2=\operatorname{Var}_0\sum_{z\in\mathbb Z^3} e^{-|z/r|_2^2}\sigma_z,\qquad
 b_r=r^3/s_r,\qquad y=3-\Delta,\qquad p=\Delta/y .
$$
Under the inputs below there is a continuous strictly positive function $\Theta$ with
$$
 \boxed{\displaystyle
 \lim_{q\to\infty}q^3 e_q(t/s_q)=\Theta(t)\quad(t\ge0).} \tag{1}
$$
Convergence is uniform on compact subsets of $[0,\infty)$. In particular the zero-field amplitude exists. If $M$ is the bulk amplitude in (3) and $B_0>0$ is the limiting mean spin averaged over a zero-field aligned film in units of $1/b_q$, then
$$
 \Theta(t)=\Theta(0)-(1-\Delta)B_0t
          +\frac{M}{1+p}t^{1+p}+O(t^2)\qquad(t\downarrow0). \tag{2}
$$
The linear coefficient involves the film. The first noninteger power has precisely the bulk pressure amplitude in this normalization. Sections 1–4 express both $\Theta(0)$ and $B_0$ as functionals of the critical bulk law.

We take the following specific statements as hypotheses.

* [Huang, Theorems 1.1 and 14.8](https://hexagonmath.org/pdf/2612.02399v2), and the pair estimates summarized in [Goel, (2.1)–(2.2)](https://hexagonmath.org/pdf/2612.03270v2#page=4). The variables $X_r(f)=s_r^{-1}\sum_z f(z/r)\sigma_z$ at zero field converge in joint moments on smooth compact tests to the bulk field $\Phi$, of spin dimension $1/2<\Delta<3/4$. The normalizations $s_r,b_r$ vary regularly with indices $y,\Delta$, respectively. With $g(r)$ the axial pair we have $b_r^{-2}\asymp g(r)$ and the bulk pair and plus-shell estimates [FreeGap.md, (1)](FreeGap.md). In particular $\pi(r)\le C/b_r$ for the zero-field central mean with a positive shell.
* [Goel, Theorems 1.2 and 1.3](https://hexagonmath.org/pdf/2612.03270v2#page=3). In **homogeneous** field $1/s_\ell$, the log ratio of joint to product probability is bounded in absolute value by $C e^{-c d/\ell}$ for arbitrary positive-probability events, one on a cube of radius at most $\ell$ and the other at maximum-norm distance $d\ge C\ell$ from its centre. For $m=P'$,
$$
 b_r m(t/s_r)\longrightarrow Mt^p\qquad(t\ge0),\quad M>0 . \tag{3}
$$

We also use classical correlation inequalities and the estimates in [FreeGap.md](FreeGap.md) derived there from the stated bulk comparisons. A uniform estimate on the probability ratio, including events of very small probability, is important in this argument.

## 1. Constructing a hard positive boundary by magnetic fields

Put the observed spin at the origin. For $u,v>0$ use positive walls at heights $-\lfloor ru\rfloor$ and $\lfloor rv\rfloor$, with the positive wall omitted when $v=\infty$. Give the dynamic region uniform field $t/s_r$, $t\ge0$. Denote the central mean multiplied by $b_r$ by $H_r(u,v;t)$. In the full lattice put a **finite** field $\lambda/s_r$ on the exterior, including the two wall planes, with $\lambda\ge t$. Keep the interior field $t/s_r$. Write $L_r(u,v;t,\lambda)$ for the scaled mean. By monotonicity $L_r\le H_r$. Replacing everything beyond a cube of radius $Ar$ by zero field changes the mean in this full-lattice construction by at most $\pi(\lfloor Ar\rfloor)$ by GHS and a comparison with a pinned shell. All positive-field constructions can equivalently be defined by monotone exhaustion.

### The soft limit

For fixed finite $\lambda$, $L_r\to L$. To specify the limit let $f_A$ be the continuum profile, equal to $t$ on $-u<x_3<v$ and $\lambda$ on its complement, truncated to the cube of radius $A$. Let $\varphi_\rho$ be a nonnegative smooth approximate identity of integral one supported in the cube of radius $\rho$. Then
$$
 L(u,v;t,\lambda)=
 \lim_{A\to\infty}\lim_{\rho\downarrow0}
 \frac{\mathbb E[\Phi(\varphi_\rho)e^{\Phi(f_A)}]}
      {\mathbb E[e^{\Phi(f_A)}]} . \tag{4}
$$
Indeed the tilted smeared means converge for fixed $A,\rho$. For smooth profiles this follows by moment convergence and GHS, which bounds the exponential moments of each nonnegative smear by the Gaussian bound with its zero-field variance. Approximate the profile at jumps by smooth nonnegative cutoffs. The error in $X_r(f_A)$ has variance at most $C_{A,\lambda}$ times the relative volume of the transition strips, since $\sum_{\|x\|_\infty\le 3Ar}G(x)\lesssim_A r^3/b_r^2$. This also covers integer rounding, and exponential integrability gives convergence of the tilted expectations. The same variance argument defines the continuum smear for this discontinuous profile.

In a cube of radius $\rho r$ about zero the scaled point means differ by at most $C_{A,u,v,\lambda}(\rho+1/r)$. To see this translate the profile instead of the observation. The changed fields lie in strips of volume at most $C_A r^3(\rho+1/r)$ a fixed macroscopic distance away. By GHS their influence is at most the zero-field pair, bounded there by $C/b_r^2$. Multiply by $b_r\lambda/s_r$ and use $s_r b_r=r^3$. Thus the inner limit in (4) yields the truncated point limit. The outer truncation error after scaling is at most $C b_r/b_{Ar}$ in the large-$r$ limit, which vanishes with $A$. These bounds also allow bounded shifts of the wall positions in lattice units.

### The hard limit

The limit $L_\infty(u,v;t)=\lim_{\lambda\to\infty}L(u,v;t,\lambda)$ exists. It is finite by pinning a closer shell and using GHS and (3). Scaling $r$ to $a r$ in (4) or directly on the lattice gives
$$
 L_\infty(au,av;t)=a^{-\Delta}L_\infty(u,v;a^y t). \tag{5}
$$
For finite $\lambda$ the right-hand side also has $a^y\lambda$ as its exterior field parameter. Convergence for varying parameters on compact sets follows by truncation and GHS applied to field differences, with the same finite-volume pair-sum bound as above. Then increase $\lambda$ to infinity.

The issue is whether the limits in $r$ and the pin strength commute. We show
$$
 \boxed{\quad H_r(u,v;t)\longrightarrow \mu(u,v;t)=L_\infty(u,v;t).\quad} \tag{6}
$$
Fix $0<a<1$. Start instead from the finite exterior field profile for $au,av$. The desired hard planes at $u,v$ lie a distance at least $3\epsilon r$ within that exterior, with fixed $\epsilon>0$ chosen small compared to $(1-a)\min(u,v)$. Pinning these planes gives a scaled mean **at least** $H_r(u,v;t)$, since the field inside the pins is everywhere at least $t/s_r$.

Take $\lambda$ large and fixed and let $\ell$ solve $s_\ell=s_r/\lambda$. Then $r/\ell\to\lambda^{1/y}$. Cover the parts of the two planes in a cube of radius $Ar$ by $O((1+Ar/\ell)^2)$ disjoint patches of radius at most $\ell$. The total increase from pinning is at most the sum of their separate increases by GHS. The omitted pins outside that cube cost at most $\pi(\lfloor Ar\rfloor-1)$ in unscaled mean. To estimate one patch, place a cube of radius $\lfloor\epsilon r\rfloor$ about its centre, entirely inside the homogeneous exterior. For large $\lambda$ the patch is deep inside it.

Conditional on the spins on that cube's boundary, the probability of the patch being all positive is the same function of those spins as in the infinite homogeneous field $1/s_\ell$, by the Gibbs property. The probability ratio bound of Theorem 1.2 applied there puts every such conditional probability between $e^{\pm C e^{-c\epsilon r/\ell}}$ times the **same** homogeneous patch probability. This bound persists after conditioning on arbitrary spins outside the cube in the inhomogeneous system, by averaging over its boundary. Therefore pinning this patch changes the distribution of any more distant spins by a density factor $1+O(e^{-c\epsilon r/\ell})$.

For the central spin one needs the additional factor $1/b_r$. Condition on a shell of radius $\lfloor d r\rfloor$ about zero, with fixed $d$ small enough that it is in the uniform interior and disjoint from the patch cube. The conditional central mean has magnitude at most $m(t/s_r)+\pi(\lfloor dr\rfloor)$ by comparison with plus and minus shells and GHS. It is the same function of the shell before and after pinning the patch. Its scaled magnitude is uniformly bounded. The single-patch cost in scaled mean is thus at most $C_{d,t} e^{-c\epsilon r/\ell}$. Summing and passing to the limit,
$$
 \limsup_r H_r(u,v;t)
 \le L(au,av;t,\lambda)+
 C_{d,t}(1+A\lambda^{1/y})^2 e^{-c\epsilon\lambda^{1/y}}
 +C A^{-\Delta}.
$$
First let $\lambda\to\infty$, then $A\to\infty$. By (5) and monotonicity in $t$ the resulting bound is at most $a^{-\Delta}L_\infty(u,v;t)$. Let $a\uparrow1$. The reverse bound follows from $L_r\le H_r$ at the original positions, proving (6). The same argument and monotonicity give (6) for any wall distances divided by $r$ tending to $u,v$, squeezing them between common dilates. In particular the two dilates squeeze to the same value by (5), field monotonicity and wall monotonicity.

The construction applies to one wall as well. In particular $\mu(u,\infty;0)=u^{-\Delta}\mu(1,\infty;0)$. The proof uses homogeneous mixing only inside a neighborhood of a displaced patch, with the infinite-field limit taken **after** the continuum limit.

## 2. Integrating the profiles

Write $m_{q,k}^+(h)$ for the mean on layer $k$, and $m_{\infty,k}^+(h)$ for the single-wall mean. Define
$$
 \begin{aligned}
 D_q(h)&=\sum_{k=1}^q[m_{q,k}^+(h)-m(h)],\\
 D_\infty(h)&=2\sum_{k\ge1}[m_{\infty,k}^+(h)-m(h)],\\
 B(t)&=\int_0^1[\mu(x,1-x;t)-Mt^p]\,dx,\\
 D(t)&=2\int_0^\infty[\mu(x,\infty;t)-Mt^p]\,dx\qquad (t>0).
 \end{aligned}
$$
Set $B_0=B(0)$. Then
$$
 \frac{b_q}{q}D_q(t/s_q)\to B(t),\qquad
 \frac{b_q}{q}D_\infty(t/s_q)\to D(t)=\kappa t^{(\Delta-1)/y},\quad
 \kappa=D(1)>0 . \tag{7}
$$
The second limit is for positive $t$ only. By pinning a closer shell and applying GHS the excess at depth $d$ is at most $C\sqrt{g(d)}$. Thus the contributions near a face in scaled units are dominated by $C(d/q)^{-p_+/2}$, locally integrable by $p_+<2$ in [FreeGap.md, (1)](FreeGap.md). For fixed $t>0$ the tail in the half space is bounded by $C_t(d/q)^{-3/2}$ for $d\ge q$ by [FreeGap.md, (13)](FreeGap.md), since $[h m(h)]^{-1/3}\asymp_t q$ at $h=t/s_q$. The pointwise half-space estimate follows by sending the opposite wall to infinity, or directly by pinning a closer second wall in (13). This proves (7) by dominated convergence and (6). Homogeneity (5) gives the power of $t$ in $D$. Positivity of $B_0,\kappa$ follows by the pointwise lower bound [FreeGap.md, (12)](FreeGap.md). In the half space the same exterior cube argument there uses just one wall.

The function $B(t)+Mt^p$ is nondecreasing and Lipschitz on $[0,\infty)$. Indeed an upper bound on the susceptibility of any layer is $Cq^3 g(q)$ by GHS and the free-film pair bound [FreeGap.md, (2)](FreeGap.md) summed over heights. After scaling by $b_q/s_q$ the bound is uniform. This argument also gives convergence along $t_q\to t$ for the integrated film.

The near-zero singularity in (7) admits uniform integration. With $R(h)=[h m(h)]^{-1/3}$, the same depth bounds split at $R(h)$ yield
$$
 D_q(h)+D_\infty(h)\le C R(h)m(h),\qquad
 \frac{b_q}{q}R(t/s_q)m(t/s_q)= t^{-1/3}[b_q m(t/s_q)]^{2/3}.
$$
By monotonicity and (3), on each $0<t\le T$ the right side is at most $C_T t^{-1/3}$. For fixed $h>0$ we also have $\lim_{n\to\infty}D_n(h)=D_\infty(h)$ by splitting at the middle and using the summable depth bound. At fixed depth moving the opposite wall away changes the mean by at most the corresponding distant shell estimate.

## 3. Anchoring the pressure tail at large scaled field

Let
$$
 W_q(h)=\sum_{j\ge q} e_j(h)=F_q^{++}(h)-qP(h)-S_\infty(h),\qquad
 S_\infty(h)=\lim_{n\to\infty}[F_n^{++}(h)-nP(h)].
$$
The sum exists uniformly for $h\ge0$ by the matching cap upper bound $0\le e_j(h)\le C j^{-3}$ of [FreeGap.md, Section 6](FreeGap.md). The lower bound there gives $W_q(0)\asymp q^{-2}$.

For $h=1/s_\ell$ and $q\ge C\ell$ we claim
$$
 0\le W_q(h)\le C\ell^{-2}\exp(-c q/\ell). \tag{8}
$$
Take parallel, congruent square patches $I_N,J_N$ with $N$ sites each on the two planes at separation $q+1$. Use $I_N^+,J_N^+$ for their all-positive events in the homogeneous bulk law. Then
$$
 W_q(h)=\lim_{N\to\infty}\frac1N
 \log\frac{\mathbb P_h(I_N^+\cap J_N^+)}
           {\mathbb P_h(I_N^+)\mathbb P_h(J_N^+)} . \tag{9}
$$
Here is a justification of this planar limit. First pin additional infinite planes on the outside, leaving $d$ unpinned layers between each additional plane and the closest observed plane. The change in the normalized log ratio is at most $C\pi(\lfloor d/2\rfloor)$ uniformly in $N$. Indeed split each event into successive one-spin conditional probabilities. Previously imposed positive spins and the uniform field can only decrease the magnetization gain from the added pins by GHS. The zero-field gain is at most the plus-shell mean. Each conditional probability is at least $1/2$, so the same bound applies to its log change. Work first with finite pins and pass by monotonicity.

For fixed $d,q$ cut the bonds along the lateral perimeter of the square between the two added planes. The cost in each log partition sum is $O((2d+q+2)\sqrt N)$, negligible per area. In the isolated square column the pin factors on the two observed planes cancel between the four log sums. The remaining normalized expression tends to
$$
 F_q^{++}(h)+F_{q+2+2d}^{++}(h)-2F_{q+1+d}^{++}(h).
$$
Send $d\to\infty$ to prove (9). To bound its right side, partition $I_N$ into $O((1+\sqrt N/\ell)^2)$ patches of radius at most $\ell$. The log interaction with $J_N$ is at most the sum of their separate log interactions. Indeed for finite nonnegative pin fields this follows by integrating the cross-covariances with the $J_N$ fields and applying GHS to the earlier patch fields, then letting the fields increase to infinity. Goel's probability ratio bound gives $C e^{-cq/\ell}$ per patch even for the entire event on $J_N$. This proves (8).

## 4. The amplitude and the scaling function

For $0\le h_1<h_2$ integrate the finite-film derivatives and then take the thick-film limit in Section 2. This gives
$$
 W_q(h_1)-W_q(h_2)=
 \int_{h_1}^{h_2}[D_\infty(h)-D_q(h)]\,dh .
$$
For fixed $0\le t<T$ set $h_1=t/s_q$, $h_2=T/s_q$. Multiplication by $q^2$ gives precisely the factors $b_q/q$ of (7) in the integral. For the remaining endpoint solve $s_\ell=s_q/T$, so $q/\ell\to T^{1/y}$. By (8), for large $T$,
$$
 \limsup_{q\to\infty} q^2 W_q(T/s_q)
 \le C T^{2/y}e^{-cT^{1/y}} .
$$
Consequently
$$
 \boxed{\displaystyle q^2 W_q(t/s_q)\longrightarrow
 Q(t)=\int_t^\infty[D(u)-B(u)]\,du .} \tag{10}
$$
The improper integral converges by the same endpoint estimate applied to differences, with the displayed truncation error. It has nonnegative integrand since each aligned film excess at a site is at most the sum of the two single-wall excesses by GHS. The convergence holds for sequences $t_q\to t\ge0$ by local uniform integrability in Section 2. In particular $0<Q(0)<\infty$.

At fixed $h=t_q/s_q$ let the thickness vary. For each fixed $a>0$, regular variation gives
$$
 q^2 W_{\lfloor aq\rfloor}(h)\to a^{-2} Q(a^y t).
$$
The right side is differentiable in $a$, including when $t=0$ because it then reduces to $a^{-2}Q(0)$. The sequence $e_j(h)$ is decreasing in $j$ by [SlabBounds.md, (1)](SlabBounds.md). Hence $q^3 e_q(h)$ lies between the negative forward and backward secant slopes of the rescaled tail on $[1,1+\epsilon]$ and $[1-\epsilon,1]$ with rounded grid endpoints. Pass to the limit first in $q$, then in $\epsilon$. This proves (1) with
$$
 \Theta(0)=2Q(0),\qquad
 \Theta(t)=2Q(t)-y t Q'(t)\quad(t>0).
$$
It is strictly positive by [FreeGap.md, (10)](FreeGap.md) because $s_q\asymp q^3\sqrt{g(q)}$. From (7), $D(t)=\kappa t^{2/y-1}$, so its contribution to the local variation of $\Theta$ cancels exactly:
$$
 \boxed{\displaystyle
 \Theta(t)=2Q(0)+2\int_0^t B(u)\,du-y t B(t).} \tag{11}
$$
In particular $\Theta$ is continuous also at zero. Sequential convergence along $t_q\to t$ gives compact-uniform convergence by compactness. Since $B(t)=B_0-Mt^p+O(t)$ by Section 2 and $y(1+p)=3$, equation (11) gives (2). Moreover (8) and $e_q(h)\le C W_{\lfloor q/2\rfloor}(h)/q$ give $\Theta(t)\le C t^{2/y}\exp(-ct^{1/y})$ at large $t$.

This argument uses aligned walls. The step relating a wall to the full-lattice field in (6) uses monotonicity in a nonnegative exterior perturbation. Removing the wall bonds for a free surface changes that step. No free-wall amplitude or equality between the two amplitudes is inferred here.

## 5. The exact exponential rate of the scaling function

With the additional hypotheses of [FilmMass.md, (2)](FilmMass.md), the large-field tail satisfies
$$
 \boxed{\displaystyle -\lim_{t\to\infty}t^{-1/y}\log\Theta(t)=\mathfrak m(1).} \tag{12}
$$
Indeed take any $t_j\to\infty$. For each fixed $t_j$ choose $q_j$ so large that $q_j^3 e_{q_j}(t_j/s_{q_j})$ has relative error at most $1/j$ from $\Theta(t_j)>0$. Also require that $s_{L_j}=s_{q_j}/t_j$ gives $L_j\ge j$ and $q_j/L_j=t_j^{1/y}(1+O(1/j))$, possible by regular variation at each fixed $t_j$. The joint limit of FilmMass.md with scaled field one applies along this diagonal and gives (12). Interchanging two iterated limits without its uniform control would leave the exponent unjustified.

Combining (2) and (12), the first noninteger small-field coefficient and the exponential rate at large field determine the same ratio as in [Mass.md](Mass.md). Explicitly,
$$
 \frac{M}{\mathfrak m(1)^3}
 =\frac{(1+p)\displaystyle\lim_{t\downarrow0}
 [\Theta(t)-\Theta(0)-t\Theta'(0+)]/t^{1+p}}
 {\left(\displaystyle\lim_{t\to\infty}-t^{-1/y}\log\Theta(t)\right)^3}.
$$
The unknown linear surface response cancels. The formula requires resolved data on both sides of the crossover.
