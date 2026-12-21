# Magnetic response and the incipient cluster in a joint limit

Research note · 21 December 2026

For the nearest-neighbour Ising ferromagnet, a local test of the magnetization profile determines whether conditioning on the field gives the same local law as conditioning on a connection to a very distant spin. For positive uniform fields the test is automatic, with no relation required between the rates of approach of temperature and field. A separate estimate shows that microscopic periodic patterns also satisfy it. The arguments apply in dimensions three and four. They use the divergence of the critical bubble, and do not assume conformal covariance or the existence of any numerical critical exponent.

## 1. A local equivalence

Take finite nearest-neighbour boxes exhausting $\mathbb Z^d$, with the origin tending away from the boundary, or periodic cubes of diverging side. Use free boundary on boxes. Let $d=3$ or $4$. All physical bonds have coupling $K_n>0$, where $K_n\to K_c$. The dimensionless site fields $h_n(x)\ge0$ tend to zero at every fixed site. They are finite and at least one is positive on each graph. Put
\[
 m_n(x)=\langle \sigma_x\rangle_n,\qquad
 G_n(x,y)=\langle \sigma_x\sigma_y\rangle_n,\qquad
 G(x)=\langle \sigma_0\sigma_x\rangle_c .
\]
Here $c$ denotes the infinite critical zero-field state. Use a ghost vertex $g$ and edges of coupling $h_n(x)$ from $x$ to $g$. In the resulting zero-field spin law, conditioning $\sigma_g=+1$ recovers the field model. Couplings $J_e$ give FK probabilities $p_e=1-e^{-2J_e}$ with cluster weight two. Let $\Phi_n^g$ denote the law of the **physical** FK edges conditioned on $0\leftrightarrow g$ in the enlarged graph, a positive-probability event of probability $m_n(0)$ before conditioning. All limits of edge or current laws below concern fixed finite sets of physical edges.

Write $\Phi_\infty$ for the incipient infinite cluster law constructed by Panis [1] from the critical FK law conditioned on $0\leftrightarrow y$ as $|y|\to\infty$.

**Theorem 1.** The following assertions are equivalent.

1. For every fixed $u$, $m_n(u)/m_n(0)\to1$.
2. $\Phi_n^g$ converges locally to $\Phi_\infty$.
3. For every odd local spin function $F$,
   \[
   \frac{\langle F\rangle_n}{m_n(0)}
     \longrightarrow b(F)
     :=\lim_{|y|\to\infty}
       \frac{\langle F\sigma_y\rangle_c}{G(y)} .
   \]

The limit defining $b$ exists for all such $F$. In particular the odd part of the spin response on each fixed set is a single linear functional times the magnetization, to first order in that magnetization. This gives a shape for the response. It leaves the magnitude $m_n(0)$ to be determined.

The proof adapts the two-current averaging idea in Hübner [2, Sections 2–4]. A single physical ghost eliminates the ordered deletion of target clusters in that argument. We give the details, including a converse and a choice of averaging radii. The only infinite-volume inputs needed below are critical uniqueness and decay $G(x)\to0$ [3], critical bubble divergence [4], and the critical point-source current limit [1]. In particular, the conclusion of Hübner's conditioning theorem is not used as an input.

### 1.1. Currents, parity and local observables

On the enlarged graph a current $n_e\in\{0,1,\ldots\}$ has weight $\prod_e J_e^{n_e}/n_e!$. Its source set consists of vertices of odd incident degree. In this paragraph write $P^A$ for the normalized law conditional on sources $A$, and $G_D(A)$ for the zero-field spin moment on this graph. Repeated vertex labels cancel modulo two. Expansion of the exponential shows that the total current weight at $A$ divided by the sourceless weight is $G_D(A)$. In particular $G_D(xg)=m_n(x)$ and $G_D(xy)=G_n(x,y)$ for physical vertices.

The parities $b_e=n_e\bmod 2$ have weights proportional to $\prod_e(\tanh J_e)^{b_e}$ at fixed sources. Conditional on the entire parity configuration, counts are independent with the factorial weights restricted to the prescribed parities. For a finite set of physical edges $H$ let $\partial H$ be its odd vertices and set
\[
 w_{n,H}(b)=\prod_{e\in H}(\tanh K_n)^{1-2b_e}.
\]
Toggling these edges gives
\[
 E^{A} w_{n,H}=\frac{G_D(A\triangle\partial H)}{G_D(A)}. \tag{1}
\]
The weights for all subsets of a fixed window form a basis of functions of its parities, since the two one-edge values of $w$ are distinct. This remains true at $K_c$.

Let $\eta$ be the critical sourceless current law, $\eta_{0u}$ the critical current with sources $0,u$, and $\alpha$ the limit of $\eta_{0u}$ as $|u|\to\infty$ from Panis [1, Theorem 3.1]. Critical uniqueness gives convergence of every fixed even spin moment along the given finite systems. Indeed every subsequential local spin limit satisfies the critical zero-field Gibbs specification. By (1), sourceless and fixed-pair currents converge locally on physical edges to $\eta$ and $\eta_{0u}$, using $G(u)>0$. The conditional factorial tails on any fixed physical window are uniform in $n$.

For any odd set of sites $S$ choose a finite collection of edges $H$ with $\partial H=S\triangle\{0\}$. Such a collection exists by pairing the vertices and taking paths modulo two. Applying (1) to the critical point-source current for $0,y$ gives
\[
 b\Big(\prod_{x\in S}\sigma_x\Big)=E_\alpha w_{c,H}.
\]
It also gives $b(\sigma_u)=1$. For the latter identity, the ratio $G(y-u)/G(y)$ has a positive finite limit by (1), since $w_{c,H}$ is bounded above and away from zero. Approaching along $y=ku$ and $y=-ku$ for $u\ne0$ yields reciprocal limits by symmetry and the same limit by [1]. This proves the claim. Odd monomials span the odd local functions.

The local convergence of the current at $0,g$ to $\alpha$ implies assertion 3 by (1), and assertion 3 implies assertion 1 by taking single spins. It is also equivalent to assertion 2. To see this, open all odd edges of a current with sources $0,g$ and independently add Bernoulli edges with parameters $\tanh J_e$. The probability of a given open graph is proportional to
\[
 {\bf 1}_{0\leftrightarrow g}\,2^{|E_{\rm open}|-|V|+k_{\rm open}}
 \prod_{e\ {\rm open}}\tanh J_e
 \prod_{e\ {\rm closed}} (1-\tanh J_e).
\]
The power of two counts the compatible parity patterns, by the dimension of the cycle space. This is FK conditioned on the connection, since $p_e/(1-p_e)=2\tanh J_e/(1-\tanh J_e)$. The same construction applied to $\alpha$ gives $\Phi_\infty$ by the critical point limit. Conversely, the probability of no open edges on $H$ equals $(1-\tanh K_n)^{|H|}$ times the probability that all parities on $H$ vanish. Inclusion-exclusion recovers the joint parity law and hence the count law. The Bernoulli parameter in this construction applies to sprinkling on top of odd edges. Starting with the full support of the current would require a different parameter.

### 1.2. Averaging over the critical bubble

Assume assertion 1. Sample independent currents with sources $0,g$ and $\varnothing$, and let $N$ be their sum. Let $I_u$ indicate that $0$ connects to $u$ using edges of positive total count in the enlarged graph. Take $I_0=1$. Given any subsequence, extract a further subsequence along which the first currents at $u,g$ converge locally for every fixed $u$, with limits $\lambda_u$. Also take joint limits of all visit indicators at fixed vertices and the physical total counts on fixed windows. Tightness follows from the parity representation. Write $E_*$ for these limiting expectations. We do not assume that connectivity is continuous in the topology of local convergence.

For any bounded function $F$ of finitely many physical total counts, switching sources between two colours along a path from $0$ to $u$ yields
\[
 E_{0g,\varnothing}[I_u F(N)]
 = G_n(0,u)\frac{m_n(u)}{m_n(0)} E_{ug,0u}[F(N)] .
\]
At fixed total counts one can label the copies of each edge. The two-colour allocations then have equal weight, and switching a chosen path in the total gives a bijection. The reversed event is automatic because the second current has sources $0,u$. Thus
\[
 E_*[I_u F(N)] = G(u) (\lambda_u*\eta_{0u})(F),
 \qquad E_* I_u=G(u). \tag{2}
\]
Here $*$ means addition of independent counts. Switching $u,v$ on the event $I_u I_v=1$ and dropping the event in the new allocation gives
\[
 E_{0g,\varnothing}[I_u I_v]\le
 G_n(u,v)G_D(0guv)/m_n(0).
\]
The four-spin moment is at most the sum over the three pairings by the same path switch, according to which other mark connects to $g$. This also holds when labels coincide. Consequently
\[
 E_*[I_u I_v]\le G(u-v)\,[G(u)+G(v)+G(u-v)]. \tag{3}
\]

We need $\lambda_u\to\eta$ locally as $|u|\to\infty$. Fix a physical test $H$, put $A=\partial H$, and choose $u$ outside the window. Then
\[
 0\le \frac{G_D(Aug)}{m_n(u)}-G_D(A)
 \le \sum_{i\in A}G_n(u,i)
       \sum_{j\in A\setminus\{i\}}\frac{m_n(j)}{m_n(u)} . \tag{4}
\]
For the difference, take sources $Aug,\varnothing$ and remove the submass where $u$ reaches $g$, which equals $G_D(A)m_n(u)$ by switching. In the remainder $u$ must reach some $i\in A$. Switch $u,i$ and drop the event. In the current with remaining sources $g$ and $A\setminus\{i\}$, the ghost must reach one of those physical sources. Switch again against a fresh sourceless current, then bound the remaining even moment by one. This proves (4). Take $n\to\infty$ and then $|u|\to\infty$. The right side vanishes by assertion 1 and critical decay. Equation (1) and the parity basis now give the required convergence. In (2) it follows that
\[
 \lim_{|u|\to\infty}\frac{E_*[I_u F(N)]}{G(u)}
   =(\eta*\alpha)(F). \tag{5}
\]

Put $Q_R=[-R,R]^d\cap\mathbb Z^d$,
$B_R=\sum_{Q_R}G(v)^2$ and $U_R=B_R^{-1}\sum_{Q_R}G(v)I_v$. Then $E_* U_R=1$, and $B_R\to\infty$ by [4, Theorem 1.8]. We may choose unbounded radii with both
\[
 B_{2R}\le C B_R,\qquad B_{R+k}/B_R\to1\quad\text{for each fixed } k\ge0.
\]
Indeed there are arbitrarily large integers $L$ with $B_{4L}\le 4^{d+1}B_L$ by the trivial polynomial upper bound. Partition $[L,2L]$ into disjoint consecutive intervals of length $\lfloor\sqrt L\rfloor$, ignoring any remainder. The product of the endpoint ratios is bounded by $4^{d+1}$, so some interval has ratio tending to one. Its left endpoint works.

Along these radii (3) gives $E_* U_R^2\le C'$. For example
\[
 \sum_{u,v\in Q_R}G(u)^2G(v)G(u-v)
   \le B_R\sqrt{B_R B_{2R}} .
\]
The symmetric term obeys the same estimate. Grouping the last term by displacement gives at most $B_R B_{2R}$ by Cauchy–Schwarz. For fixed $u$, (3) also gives $\limsup_R E_*[I_u U_R]\le G(u)$. For the leading term use
$\sum_{v\in Q_R}G(v)G(u-v)\le\sqrt{B_R B_{R+|u|_\infty}}$.
In the other two sums one of the factors $G(v)$ or $G(u-v)$ tends to zero off every growing finite set and the remaining square sum is $O(B_R)$. Hence $\limsup_R E_*[U_r U_R]\le1$ for each fixed $r$.

Choose $k$ such radii successively, sufficiently far apart and sufficiently large that all cross moments are at most $1+\epsilon$ and each $E_*[U_R F(N)]$ is within $\epsilon$ of $(\eta*\alpha)(F)$ by (5) and $B_R\to\infty$. Their average $\bar U$ satisfies
\[
 E_*[(\bar U-1)^2]\le C'/k+\epsilon .
\]
Cauchy–Schwarz and then $k\to\infty,\epsilon\downarrow0$ give
$(\lambda_0*\eta)(F)=E_*F(N)=(\alpha*\eta)(F)$.
On each finite window the probability generating function of $\eta$ is strictly positive on the open unit cube. Cancel it to obtain $\lambda_0=\alpha$. Every original subsequence gives the same current limit. This proves Theorem 1.

## 2. Which fields have the same local response?

### 2.1. Homogeneous fields, the ordered phase, and a point field

On periodic cubes with $h_n(x)=t_n>0$, the ratio in assertion 1 is exactly one. Hence all three conclusions hold along every trajectory
\[
 L_n\to\infty,\qquad K_n\to K_c,\qquad t_n\to0^+ .
\]
This includes either side of the transition, with no scale separation. The conclusions for local observables also hold in the infinite-volume uniform positive-field state. Here and in the next paragraph we use the standard uniqueness of the ferromagnetic Ising state at uniform nonzero field, monotonicity in the field, and the Edwards–Sokal coupling [7,8].

For detail, given a cylinder event $D$ on physical FK edges, let $q_{n,D}(\sigma)$ be the probability of $D$ when equal-spin edges are opened independently with parameter $1-e^{-2K_n}$ and unequal-spin edges are closed. The exact identity
\[
 \Phi_n^g(D)=
 \frac{\langle \sigma_0 q_{n,D}(\sigma)\rangle_n}{m_n(0)}
 \tag{6}
\]
follows by colouring the ghost cluster plus and giving all other clusters independent fair signs. The right-hand side involves only local moments with a nonzero denominator. At each fixed $K_n,t_n>0$ approximate the infinite-volume ratios for the first $n$ tests in a countable list of cylinders and spin monomials by a periodic cube of side at least $n$, within $1/n$. The finite-volume theorem gives the infinite-volume assertion by this diagonal sequence. Equation (6) defines the limiting conditioned edge law, avoiding an interchange of an infinite connection event and a local weak limit.

At fixed $K>K_c$, taking the uniform field to zero from above gives the zero-field plus state. Indeed the positive-field state dominates the zero-field plus state by comparison with plus boundary conditions, and every limit is a zero-field Gibbs state dominated by the maximal plus state. In the plus state the numerator in (6) is the wired FK probability of $D$ and $0\leftrightarrow\infty$ jointly, since finite clusters have fair signs. The denominator is the positive percolation probability. A second diagonal approximation therefore gives
\[
 \lim_{K\downarrow K_c}
 \Phi_K^{\rm wired}(\,\cdot\mid 0\leftrightarrow\infty)=\Phi_\infty
\]
in dimensions three and four. This particular conclusion is also stated in [2, Theorem 1] for all $d\ge3$.

A vanishing field at a single site illustrates the role of the profile. For $h_n=t_n{\bf 1}_{\{0\}}$, expanding $e^{t_n\sigma_0}$ gives $m_n(u)/m_n(0)=\langle\sigma_0\sigma_u\rangle_{K_n,0}\to G(u)$. For a nearest neighbour this limit is strictly below one, since both values of a spin have positive conditional probabilities at finite coupling. In this case the physical FK law given the ghost connection is just the ordinary zero-field FK law, since the ghost edge is a pendant edge.

### 2.2. Microscopic periodic patterns

**Theorem 2.** Take even periodic cubes of side $L_n\ge4$ divisible by a fixed integer $p$. Let $h_n=t_n f_n$ with $t_n>0$ tending to zero and $f_n\ge0$ periodic with period $p$ in each coordinate and spatial average one. The pattern may change with $n$, including sites of zero field. Write $m_{\rm hom}(t)$ for the magnetization at field $t$ uniform on the same cube at the same coupling. Along every $K_n\to K_c$ and $L_n\to\infty$,
\[
 \max_x\left|
 \frac{m_n(x)}{m_{\rm hom}(t_n)}-1
 \right|
 = O_p\!\left(\sqrt{\frac{t_n}{m_{\rm hom}(t_n)}}\right)
 \longrightarrow0.
 \tag{7}
\]
Thus all conclusions of Theorem 1 hold, even with $m_{\rm hom}(t_n)$ as the normalizing magnetization in assertion 3. Here constants in $O_p$ may depend on the period and dimension.

**Proof.** Suppress $n$ and write $P(h)=|\Lambda|^{-1}\log Z(K,h)$, $\langle a,b\rangle=|\Lambda|^{-1}\sum_x a_x b_x$ and $\|a\|^2=\langle a,a\rangle$. A scalar field denotes a constant vector. Let $A$ denote the unnormalized positive graph Laplacian, $(Az)_x=\sum_{y\sim x}(z_x-z_y)$, and $A^\dagger$ its inverse on the space of mean-zero vectors, extended by zero on constants. For every real mean-zero vector $s$,
\[
 0\le P(t+s)-P(t)
 \le \frac{1}{2K}\langle s,A^\dagger s\rangle .
 \tag{8}
\]
The lower bound follows from the tangent at the uniform field, since its gradient is constant. We include the reflection argument for the upper bound, a form of Gaussian domination [6]. Consider
\[
 \mathcal Z(z)=\sum_{\sigma}
 \exp\left\{t\sum_x\sigma_x-\frac K2
  \sum_{xy\in E}\big[(\sigma_x-z_x)-(\sigma_y-z_y)\big]^2\right\}.
\]
Each unordered edge occurs once. A maximizer exists modulo constants, since on the mean-zero space the quadratic penalty tends to infinity as $\|z\|\to\infty$ for every configuration. Bisect the torus perpendicular to one coordinate along a pair of opposite bond planes. For each crossing bond the kernel $e^{-K(a-b)^2/2}$ is positive semidefinite, by expanding $e^{Kab}$ into powers after extracting the two one-variable factors. Their product is also positive semidefinite. Summing the weights on each half, identifying one half with the reflection of the other, and applying Cauchy–Schwarz thus gives
$\mathcal Z(z)^2\le \mathcal Z(z^{\rm left})\mathcal Z(z^{\rm right})$,
where the superscripts indicate mirroring the chosen half into the other half. Both mirrored arrays are consequently maximizers if $z$ is one. Among maximizers choose one with the most bonds with equal endpoint values. If unequal neighbours exist, take a cut through one such bond. On average over the two mirrored arrays the number of equal internal bonds is unchanged, and every crossing bond has become equal. This contradicts the choice of maximizer. Therefore a constant maximizes $\mathcal Z$. Expanding the square and putting $z=K^{-1}A^\dagger s$ in $\mathcal Z(z)\le\mathcal Z(0)$ proves (8).

On mean-zero $p$-periodic vectors the inverse Laplacian norm is bounded by a constant depending only on $p$ and $d$, by diagonalizing on the period cell. The case $p=1$ is immediate. Thus for $s=t(f-1)$ the right side in (8) is at most $C_p t^2$, since $0\le f\le p^d$ and $K$ stays bounded away from zero. For a unit mean-zero $p$-periodic vector $v$, convexity gives
\[
 \pm t\langle m(tf),v\rangle
 \le P(t+s\pm tv)-P(t+s)\le C_p t^2.
\]
Here $m(tf)$ is the vector of magnetizations and constants may increase between bounds. This vector is $p$-periodic by symmetry. Taking the supremum over $v$ bounds the norm of its mean-zero part by $C_p t$. Equivalence of norms on the fixed cell then gives $\max_x |m_x(tf)-\overline{m(tf)}|\le C_p t$ with the overline denoting the spatial mean. In particular, for $D_f(t)=P(tf)$,
\[
 \max_x |m_x(tf)-D_f'(t)|\le 2 C_p t,
 \qquad D_f'(t)=\langle f,m(tf)\rangle .
 \tag{9}
\]

The joint limit satisfies $m_{\rm hom}(t)/t\to\infty$. Indeed deleting the bonds leaving any fixed box containing the origin lowers its magnetization by ferromagnetic monotonicity. For this fixed box the ratio tends by finite-volume differentiability to the sum of its free critical two-point function with one endpoint at zero. These sums diverge as the boxes increase, by monotone convergence, $G^2\le G$ and the divergent bubble.

Finally, use the secants from $(1-\delta)t$ to $t$ and from $t$ to $(1+\delta)t$ to bound $D_f'(t)$ for $0<\delta<1$. Applying $0\le D_f(r)-P(r)\le C_p r^2$ at each endpoint and using convexity of $P(r)$ gives
\[
 m_{\rm hom}((1-\delta)t)-C_p t/\delta
 \le D_f'(t)\le
 m_{\rm hom}((1+\delta)t)+C_p t/\delta .
\]
The GHS inequality [5] gives concavity of $m_{\rm hom}(r)$ for $r\ge0$. With $m_{\rm hom}(0)=0$, the two endpoint magnetizations differ from $m_{\rm hom}(t)$ by at most $\delta m_{\rm hom}(t)$. Choose $\delta=\sqrt{t/m_{\rm hom}(t)}$ and combine with (9). This proves (7).

The same proof gives a pressure statement. By GHS,
$P(t)-P(0)=\int_0^t m_{\rm hom}(r)\,dr\ge t m_{\rm hom}(t)/2$.
Consequently $(P(tf)-P(0))/(P(t)-P(0))\to1$. This controls the effect of a fixed microscopic period. For growing periods the inverse Laplacian bound used above is no longer uniform.

## 3. What a finite change of bonds measures

Assume the equivalent assertions of Theorem 1. Replace the couplings on a fixed finite physical bond set $D$ by finite constants $K'_e\ge0$ and denote the perturbed magnetization by $m'_n$. Write $p_c=1-e^{-2K_c}$, $p'_e=1-e^{-2K'_e}$ and let $\Phi_c$ be the unconditioned critical FK law. Define
\[
 W(\omega)=
 \prod_{e\in D:\,\omega_e=1}\frac{p'_e}{p_c}
 \prod_{e\in D:\,\omega_e=0}\frac{1-p'_e}{1-p_c},
 \qquad
 V(\sigma)=
 \exp\left(\sum_{e=xy\in D}(K'_e-K_c)\sigma_x\sigma_y\right).
\]
Then
\[
 \lim_n \frac{m'_n(0)}{m_n(0)}
 =\frac{\Phi_\infty(W)}{\Phi_c(W)}
 =\frac{b(\sigma_0 V)}{\langle V\rangle_c}.
 \tag{10}
\]
Indeed, at finite $n$ the FK density changes by $W$ with $p_c$ replaced by $p_n=1-e^{-2K_n}$, divided by its unconditioned expectation. Apply it to the event $0\leftrightarrow g$ and divide by that event's original probability. The unconditioned physical law converges by critical spin uniqueness and independent opening given the spins. The denominator is positive, as closing the finitely many bonds has positive probability. The spin identity follows from the analogous density with $K_c$ replaced by $K_n$, using the finite expansion in odd monomials of the numerator and assertion 3.

For a single edge $e=xy$ increase the coupling by $v$, with $K_c+v>0$. The limiting ratio is
\[
 R_e(v)=\frac{\cosh v+b(\sigma_0\sigma_x\sigma_y)\sinh v}
                  {\cosh v+G(x-y)\sinh v}.
\]
This follows equally for a change from $K_n$ to $K_n+v$ by the same finite-dimensional argument. Differentiating the two explicit limiting expressions in (10) gives
\[
 0\le R'_e(0)=b(\sigma_0\sigma_x\sigma_y)-G(x-y)
   =\frac{2}{p_c}\big[\Phi_\infty(\omega_e)-\Phi_c(\omega_e)\big]
   \le G(x)+G(y).
\]
For the bounds, use the ferromagnetic correlation inequality and the four-spin pairing bound on $\langle\sigma_0\sigma_x\sigma_y\sigma_z\rangle_c/G(z)$, then send $|z|\to\infty$. In particular a bond incident to the root has
\[
 R_{0x}(v)=\frac{e^v}{\cosh v+G(x)\sinh v},
 \qquad \Phi_\infty(\omega_{0x})=p_c,
\]
using $\Phi_c(\omega_{0x})=p_c(1+G(x))/2$.

These identities concern fixed windows. Summing their derivatives over a growing system would require spatial estimates uniform in the approach to criticality. The argument gives neither that interchange nor the critical power law of the uniform magnetization.

## References and dependencies

1. R. Panis, [The incipient infinite cluster of the FK-Ising model in dimensions $d\ge3$ and the susceptibility of the high-dimensional Ising model](https://arxiv.org/abs/2406.15243), Theorems 1.1 and 3.1.
2. K. Hübner, [Two conditioning limits for the FK-Ising incipient infinite cluster](https://hexagonmath.org/pdf/2612.03932), December 2026 preprint. The separated-scale averaging argument in Section 1.2 is adapted from this work. No priority claim is made for the extensions here.
3. M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random currents and continuity of Ising model's spontaneous magnetization](https://arxiv.org/abs/1311.1937). Vanishing spontaneous magnetization implies uniqueness by monotone comparison. For decay, condition outside a large box around the origin and bound the absolute conditional mean by the plus-boundary mean there.
4. H. Duminil-Copin and R. Panis, [New lower bounds for the (near) critical Ising and $\varphi^4$ models' two-point functions](https://arxiv.org/abs/2404.05700), Theorem 1.8.
5. R. B. Griffiths, C. A. Hurst and S. Sherman, [Concavity of magnetization of an Ising ferromagnet in a positive external field](https://doi.org/10.1063/1.1665211), J. Math. Phys. 11, 790–795 (1970).
6. M. Biskup, [Reflection positivity and phase transitions in lattice spin models](https://arxiv.org/abs/math-ph/0610025), for background on Gaussian domination.
7. S. Friedli and Y. Velenik, *Statistical Mechanics of Lattice Systems*, Cambridge University Press (2017), Chapters 3 and 6, for the standard ferromagnetic inequalities, Lee–Yang theorem and Gibbs states.
8. G. Grimmett, *The Random-Cluster Model*, Springer (2006), for the Ising coupling, wired limits and cluster colouring.
