# From a one-arm bound to mixing of arbitrary spin assignments

The probability of pinning even one macroscopic face can be exponentially small in its area. Ordinary covariance estimates for bounded functions give little control of ratios involving this probability. Here we derive a conditional ratio estimate from the critical two-point function and the plus-shell magnetization. The proof uses positive fields on many scales simultaneously, then compares a pair of opposing fields with a pair of aligned ones.

This argument aims to shorten the chain of inputs for [the transfer spectrum](Spectrum.md) and [lateral screening](Screening.md). [Huang, Corollary 14.10](https://hexagonmath.org/pdf/2612.02399v2#page=78) gives sharper exponents in terms of the pair itself. We recover the powers below without using that corollary or assuming convergence to a continuum theory. We use the elementary ghost comparison of his Lemma 14.5, giving its argument below, and the separator of [Li, Mei and Xia, Sections 3.3–3.4](https://arxiv.org/pdf/2612.27027#page=8).

## Statement

On the zero-field full simple cubic lattice at $K_c$, let $G(x)$ be the pair at displacement $x$, $g(r)=G(r e_1)$ and $\pi(r)$ the magnetization at the origin under an all-positive shell at max-norm radius $r$. Assume
$$
 c(R/r)^{p_-}\le g(r)/g(R)\le C(R/r)^{p_+},
 \qquad 0<p_-\le p_+<2,\qquad \pi(r)^2\le C g(r).
 \tag{1}
$$
Only integer distances matter. We also use the classical reflection bounds $g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$, and convexity and monotonicity of $g$. In particular the plus and minus infinite-volume limits agree. [CapRate.md, Section 5](CapRate.md) describes sufficient inputs from recent preprints.

Consider any finite free subgraph with couplings between zero and $K_c$, arbitrary fields and any further spins fixed. For assignments on two disjoint sets $B,D$ let $p(b,d)$ be their joint mass, with marginals $p_B,p_D$. Omit already fixed sites. For every $0<\gamma<p_-/2$,
$$
 \left|\log\frac{p(b,d)}{p_B(b)p_D(d)}\right|
 \le
 \begin{cases}
 C_\gamma(s/R)^\gamma,
 & B\subset Q_s,\quad D\subset Q_{R-1}^c,\\
 C_\gamma(s/R)^\gamma(t/R)^\gamma,
 & B\subset Q_s(x),\quad D\subset Q_t(y),\quad \|x-y\|_\infty=R ,
 \end{cases} \tag{2}
$$
for $R\ge 8s$ or $R\ge8\max(s,t)$ respectively, $s,t\ge1$. Here $Q_s(x)$ is the closed cube of radius $s$ about $x$. The same bounds up to constants hold for absolute log cross ratios. At separation at least a fixed positive fraction of the smaller diameter a constant suffices. These statements extend to events by summation. For $p_->1$ the second bound has a summable power $2\gamma>1$ along a line of comparable patches.

## 1. Positive fields and a separating shell

For finitely supported nonnegative fields $f,k$ define in the full lattice
$$
 \Psi(f)=\log E_0 e^{f\cdot\sigma},\quad
 P(f,k)=\Psi(f+k)-\Psi(f)-\Psi(k),\qquad
 m_z(f)=\partial_{f_z}\Psi(f).
$$
Suppose $f$ lies inside $Q_s$, $k$ outside $Q_{R-1}$, and $4s\le l\le R/2$. With $S=\partial Q_l$, put $v=\max_{z\in S} m_z(f+k)$. Then
$$
 0\le P(f,k)\le C\,v^2/g(l)\le C'. \tag{3}
$$
Indeed $v\le\pi(\lfloor l/3\rfloor)\le C\sqrt{g(l)}$. In free exhaustion [the separator inequality (4)](SlabBounds.md) gives a field $b\ge0$ on $S$ with $P(f,k)\le v\sum b_z$ and $m_z(b)\le2v$ on its support. The full-lattice $v$ dominates the finite-volume means by Griffiths. Partition $S$ into a bounded number of patches of diameter at most $\epsilon l$. For sufficiently small fixed $\epsilon$, all zero-field pairs on each patch are at least $10 v^2$ and at least $c g(l)$ in sufficiently large volumes, by (1) and the axial lower bound. At active sites the covariance along $u b$, $0\le u\le1$, is at least half that zero-field pair by Griffiths and monotonicity. Integrate at one active site to obtain $\sum_{\rm patch} b_z\le C v/g(l)$. For bounded $l$ use singletons and $b_z\le\operatorname{arctanh}(2v)$ when $v\le1/4$. At larger $v$ and bounded $l$ cutting the bounded number of edges across $S$ suffices. This proves (3).

We need to make the first bound small, which requires more than its last inequality. We first record how to spread a large point mean to a little box.

## 2. A point mean cannot be large on an arbitrarily thin set

For $l\ge16s$, $\|z\|_\infty=l$ and $\|z-z'\|_\infty\le l/8$ we have
$$
 |m_z(f)-m_{z'}(f)|^2\le C g(l)\,\|z-z'\|_\infty/l. \tag{4}
$$
Choose the sign and coordinate so that $z_1=l$. Reflect at the site plane $x_1=\lfloor l/2\rfloor$, writing $\theta$ for reflection and $W=e^{f\cdot\sigma-\Psi(f)}$. Reflection Cauchy–Schwarz gives
$$
 |E_0[W(\sigma_z-\sigma_{z'})]|^2
 \le E_0[W\theta W]\,
 E_0[(\sigma_z-\sigma_{z'})(\sigma_{\theta z}-\sigma_{\theta z'})].
$$
The first factor is $\exp P(f,\theta f)\le C$ by (3) with a shell of radius $\lfloor l/4\rfloor$. Put $d=l-\lfloor l/2\rfloor$, $d'=z'_1-\lfloor l/2\rfloor$ and $b=\sum_{j=2,3}|z_j-z'_j|$. The second factor is at most $g(2d)+g(2d')-2g(d+d'+b)$. Each axial difference at radii comparable to $l$ is bounded in absolute value by $C g(l)/l$ per step, by convexity, comparing with a secant starting at half the smaller radius and using (1). This gives (4).

## 3. Testing all separated scales at once

Fix any $\delta>0$. Among the dyadic radii $l\ge32s$, only a bounded number depending on $\delta$ can satisfy
$$
 \max_{\partial Q_l}m_z(f)\ge\delta\sqrt{g(l)}. \tag{5}
$$
The bound is uniform in the strength and the support size of $f$. For any finite list of $k_0$ such radii, (4) gives cubes $B_l$ of radius $\lfloor c_\delta l\rfloor$ where the mean is at least $\delta\sqrt{g(l)}/2$. Take $c_\delta\le1/8$. Use the variables
$$
 Y_l=\frac{\sum_{x\in B_l}\sigma_x}{|B_l|\sqrt{g(l)}},\qquad Y=\sum_l Y_l .
$$
The zero-field variance of each is bounded by $C_\delta$ by the pair-sum bound from (1). For $l'<l$ in the list, the covariance is at most $C_\delta\sqrt{g(l)/g(l')}\le C'_\delta(l'/l)^{p_-/2}$ by separation. Therefore $\operatorname{Var}_0Y\le C''_\delta k_0$. For $\tau>0$ the nonnegative field defining $\tau Y$ lies outside $Q_{16s}$. Jensen under the tilt by $f$ and GHS at zero give
$$
 C\ \ge\ \log E_f e^{\tau Y}-\log E_0 e^{\tau Y}
 \ \ge\ \tfrac12\tau\delta k_0-\tfrac12\tau^2 C''_\delta k_0 .
$$
The first inequality is (3) on the single shell of radius $4s$. Fix $\tau$ small depending on $\delta$. This proves (5)'s counting assertion.

For any sufficiently large $R/s$ there is consequently a dyadic $l$ in $[32s,c_\delta' R]$ where (5) fails. Choose $c_\delta'$ so small that $\pi(\lfloor R/2\rfloor)\le\delta\sqrt{g(l)}$. By GHS on the separating shell, $m_z(f+k)\le m_z(f)+m_z(k)\le2\delta\sqrt{g(l)}$. Thus (3) yields
$$
 \lim_{A\to\infty}\ \sup_{R/s\ge A,\ f,k} P(f,k)=0. \tag{6}
$$
This is where the use of all scales changes the conclusion of the one-shell bound.

## 4. From aligned to opposing fields and arbitrary pins

Put $J=\Psi(f+k)-\Psi(f-k)\ge0$. The second Griffiths inequality applied to the nonnegative even-product expansions of the two hyperbolic cosines gives
$$
 e^{\Psi(f+k)}+e^{\Psi(f-k)}
 =2 E_0[\cosh(f\cdot\sigma)\cosh(k\cdot\sigma)]
 \ge 2e^{\Psi(f)+\Psi(k)}.
$$
Consequently $J\le \log[e^{P(f,k)}/(2-e^{P(f,k)})]$ for $P(f,k)<\log 2$. In particular $J\le C P(f,k)$ when the latter is small enough. This explains why a generic bounded interaction in (3) would not suffice.

For clarity, here is the ghost argument converting this to conditional odds. In a finite graph, all log cross ratios for assignments on two sets are bounded in absolute value by the all-plus versus all-minus log cross ratio in the same fields. Indeed the log probability ratio for any assignment on the first set against its minimum assignment increases with the second set by the FKG lattice condition. Its difference from the extreme ratio in the opposite order also increases. Bounding the two terms for arbitrary assignments by their opposite endpoint variations gives the assertion. Attach a spin to each set with coupling $H$ to every member. Marginalizing onto those two new spins gives weights proportional to $\exp(J_0 st+u s+v t)$, $J_0\ge0$. Cancel $u,v$ by fields on the two spins. Their covariance becomes $\tanh J_0$. By the [Ding–Song–Sun comparison](https://arxiv.org/pdf/2107.09243#page=2) this is at most the covariance with **all** fields removed. At zero field the latter increases upon enlarging the graph and restoring bonds by Griffiths. In the full graph the log cross ratio at zero field is $2J$ for $f,k$ the two nonnegative fields of strength $H$. Sending $H\to\infty$ gives the required domination for hard assignments. Previously imposed pins are limits of background fields. Uniform cross-ratio bounds give joint-to-product bounds by summing over the other two assignments.

Thus the supremum of all the first log ratios in (2) tends to zero with $s/R$. At fixed positive relative clearance cover the smaller set by a bounded number of patches with small enough relative diameter. Reveal each patch against the opposite set with all earlier pins retained. The log ratios sum, proving the bounded-ratio assertion.

## 5. Recovering the powers

Choose a fixed integer $A$ so large that the estimate just obtained at radius ratio $A$ makes the total variation distance between any two conditional laws on the inner cube at most $1/2$ as the outer assignment varies. Compare the laws from successive concentric shells of radii $s,As,A^2s,\ldots$. The Markov property gives a composition of stochastic kernels from outer to inner shells. Each contracts total variation by $1/2$ since any two rows are that close. Missing or pinned sites may be omitted. To obtain a relative bound for a rare assignment on $Q_s$, reserve the innermost step. Its conditional probabilities, divided by the marginal, are bounded by a constant. Their expectations under the two remaining shell laws thus differ by at most a constant times their total variation. This proves the first bound with some exponent $\gamma_0>0$, using bounded ratios at short separations.

Suppose the first bound holds with exponent $\gamma>0$. For $z\in\partial Q_l$ with $l\gg s$, condition on the shell of radius $\lfloor l/4\rfloor$ about $z$. The normalized positive tilt at $Q_s$ changes each shell probability by relative error $O((s/l)^\gamma)$, by summation over its assignments. The spin mean conditional on that shell is unchanged as a function of the shell, has absolute value at most $C\sqrt{g(l)}$, and averages to zero before tilting. Therefore
$$
 m_z(f)\le C(s/l)^\gamma\sqrt{g(l)},\qquad
 m_z(k)\le C(l/R)^\beta\sqrt{g(l)},\qquad \beta=p_-/2 .
$$
Use (3) and choose $l$ comparable to $s^{\gamma/(\gamma+\beta)}R^{\beta/(\gamma+\beta)}$. Section 4 then gives the first estimate with exponent $2\gamma\beta/(\gamma+\beta)$. Iteration from a smaller positive exponent tends to $\beta$, proving every claimed $\gamma<\beta$.

For the second bound insert a separating shell at distance about $R/2$ from the first centre. Given the shell the two assignments are independent. Their two conditional probabilities divided by their marginals have mean one and deviate from one by the two single-ended bounds. The joint ratio minus one is the covariance of these two functions. This multiplies the powers, and the bounded-ratio estimate converts the result to log ratios, proving (2).

The proof loses the endpoint exponent. It needs only $p_->0$ for mixing and for the spectrum estimates. The lateral summation in a slab needs $p_->1$.

