# The optimal error at a prescribed positive rank

How much of a weak correlation can be retained by a fixed number of hidden states? [Common.md](Common.md) locates the transition in the number of copies and gives the order of the rank. Here we derive the **whole limiting error curve** in the nonnegative problem, including the leading constant at which the error vanishes. This is a proposed mathematical result. It uses natural logarithms.

For example, at fixed transverse size $3\times3$ and $K=0.221654626$ take the distance $s$ and number of copies $k$ to infinity with $\sqrt k(\lambda_2/\lambda_1)^s\to1$. At zero field a budget $\log r\sim 0.6\sqrt k$ leaves a limiting total variation error $2\Phi(0.2)-1=0.158519\ldots$. With $h=0.1$ the same normalized budget gives **vanishing error**. Both fields have limiting error $2\Phi(1/2)-1$ at fixed rank. Matching the slow mode strength is important because changing the field also changes the gap. Section 5 gives finite arithmetic bounds.

## 1. One-copy geometry

Write $\pi$ for the stationary law, $\Pi=\pi\otimes\pi$, $J_s$ for the physical pair and
$$
 G=\sqrt{k}(dJ_s/d\Pi-1).
$$
Use $L^2(\Pi)$ with its probability weights. The kernels considered below are centred in each argument. With $f_\nu=d\nu/d\pi-1$ define the closed convex set
$$
 \mathcal B_c(\pi)=\overline{\left\{
 \sum_j a_j f_{\nu_j}\otimes f_{\eta_j}\ :\
 a_j\ge0,\quad\sum_j a_j[D(\nu_j\Vert\pi)+D(\eta_j\Vert\pi)]\le c
 \right\}} .
$$
All sums before closure are finite. Each $\nu_j,\eta_j$ is a probability on the single-layer alphabet. $D$ denotes relative entropy in nats. The closure includes limits of small perturbations with large coefficients. The set is compact for each fixed finite alphabet of full support by Pinsker's inequality and $2ab\le a^2+b^2$. It need not be centrally symmetric.

Let $e_k(r)$ be the least total variation error in approximating $J_s^{\otimes k}$ by a probability table of nonnegative rank at most $r$, grouping the $k$ copies on either side. Each of the $r$ products may have arbitrary dependence *within* a side. Put $\Psi(d)=2\Phi(d/2)-1$, with $\Phi$ the standard normal CDF. If $\log r/\sqrt k\to c\in[0,\infty)$, then
$$
 \boxed{\quad e_k(r)=\Psi\!\left(\operatorname{dist}_{L^2(\Pi)}
       (G,\mathcal B_c(\pi))\right)+o(1).\quad} \tag{1}
$$
Here $G,\pi$ may vary with $k$. Sufficient conditions are either of the following.

* Bounded alphabet size, $\min\pi$ bounded below and $\|G\|_\infty$ bounded. Positivity of the spectrum is unnecessary in this case.
* Arbitrary finite alphabets with $G$ a positive semidefinite kernel and $\sup_x G(x,x)$ uniformly bounded. The physical cylinder in the transition of [Common.md, (2) and (7)](Common.md) satisfies this by the transfer spectrum, including for growing sections under the bulk hypotheses there. At fixed width the spectral argument requires no critical input.

For a fixed limiting source direction $G$ on a fixed alphabet, the cost of asymptotically zero error is thus the least $c$ for which $G\in\mathcal B_c$. The metric comes from fluctuations of the likelihood. The cost comes from generating the correlation using one common label and two independent randomizations. [Yu and Tan](https://arxiv.org/abs/1709.02168) discuss the conventional fixed-source common information problem. In (1) the source approaches independence as the number of copies grows, and sublinear log ranks affect the limiting error.

## 2. Achievability from rare product components

First fix the alphabet and pass to any subsequence on which $\pi,G$ converge with positive limiting probabilities. The convex sets converge as well. Indeed for a nearby $\pi'$ put $\lambda=\min_x\pi'(x)/\pi(x)$. The stochastic map sending $\nu$ to $\lambda\nu+\pi'-\lambda\pi$ takes $\pi$ to $\pi'$ and does not increase relative entropy. It multiplies $f_\nu$ by $\lambda\pi/\pi'$, uniformly near one. Apply the same argument in reverse, using the uniform boundedness of the sets. The budget dependence is linear by homogeneity.

At $c>0$ approximate the limiting projection arbitrarily closely by a finite sum $V=\sum_j a_j f_{\nu_j}\otimes f_{\eta_j}$ with strict cost slack, shrinking toward zero first. Transport this fixed representation to each member of the subsequence as above. Write $p_j=a_j/\sqrt k$ for the rare label probabilities, $p_0=1-\sum_j p_j$. Label $j$ emits the product $\nu_j\otimes\eta_j$. For the background label use the product with marginals
$$
 \nu_0=(\pi-\sum_j p_j\nu_j)/p_0,\qquad
 \eta_0=(\pi-\sum_j p_j\eta_j)/p_0 .
$$
These are probabilities for large $k$. The output law $W$ has the correct marginals and density
$$
 1+V/\sqrt k+
 \frac{(\sum_j a_j f_{\nu_j})\otimes(\sum_j a_j f_{\eta_j})}{k p_0}
 \quad\text{relative to }\Pi .
$$
For some $\delta>0$ the information density $\iota=\log(dW_Z/dW)$ of the output given a random label $Z$ has mean at most $(c-\delta)/\sqrt{k}$ and second moment $O(1/\sqrt k)$. For the mean bound use $\mathbb E D(W_Z\Vert\Pi)-D(W\Vert\Pi)$ and the background cost $O(1/k)$. For the second moment use the boundedness of $x\log^2 x$ on bounded intervals with the continuous extension at zero, and the background log ratio $O(k^{-1/2})$.

Draw $r$ independent length-$k$ label words according to the product prior. Use the uniform mixture of their product output laws. Its expected TV distance to $W^{\otimes k}$ is at most
$$
 \Pr\left(\sum_i\iota_i>\log r-\delta\sqrt k/3\right)
 +\tfrac12\exp(-\delta\sqrt k/6)=o(1).
$$
Indeed truncate each density against $W^{\otimes k}$ at that log threshold by setting the excess region to zero. The expected discarded mass bounds the two bias terms after the factor $1/2$. The integrated variance of the retained average is at most the density cutoff divided by $r$. Apply Cauchy–Schwarz and Chebyshev. Each retained **word in the original mixture** generates independent left and right vectors. The truncation is used only to estimate its error.

Under $W^{\otimes k}$ the log likelihood of $J_s^{\otimes k}$ relative to it converges to $N(-d^2/2,d^2)$, where $d$ is the limiting norm of $G-V$. Indeed the single-copy density ratio minus one has mean zero, sup norm $O(k^{-1/2})$ and variance $(\|G-V\|^2+o(1))/k$. Taylor expansion and the bounded-increment central limit theorem give the claim, including the constant limit when $d=0$. Integrating $(1-e^x)_+$ gives $\Psi(d)$. Send the projection approximation error to zero. At $c=0$ use the independent law directly.

## 3. Converse allowing arbitrary dependence within each side

Let $Q=\sum_z w_z Q^X_z\otimes Q^Y_z$ have at most $r$ labels. Put $a=k^{1/4}$ and exclude from the test the set $B=\{dQ/d\Pi^{\otimes k}>e^a\}$. Its target probability is $o(1)$ by Cauchy–Schwarz, since its independent probability is at most $e^{-a}$ and the target density has second moment $(1+\|G\|^2/k)^k=O(1)$. Under $Q$, labels with $w_z<e^{-a}/r$ have total probability at most $e^{-a}$. On the remaining labels and outside $B$ the log density of the conditional product law against $\Pi^{\otimes k}$ is at most $\log r+2a$.

Given the label and the two histories, let $\nu_i,\eta_i$ be the conditional laws of the next left and right symbols. Their joint law is the product. Let $\ell_i$ denote the log density of the resulting pair against $\Pi$, and $D_i=D(\nu_i\Vert\pi)+D(\eta_i\Vert\pi)$. The previous log density is $\sum_i\ell_i$. With $\theta=k^{-1/8}$,
$$
 \Pr_Q\left\{\sum_i\ell_i<(1-C\theta)\sum_iD_i-a\right\}\le e^{-\theta a}.
$$
To prove this, for $0\le\theta\le1/2$ the conditional expectation of $e^{-\theta\ell_i}$ is at most $\exp[-\theta(1-C\theta)D_i]$. Taylor expand $x^{1-\theta}$ for the conditional density $x$. On $0\le x\le(\min\pi)^{-2}$ the second derivative $x^{1-\theta}\log^2x$ is bounded by $C(x\log x-x+1)$ uniformly, including the limits at zero and one. Iterate the conditional estimate and use Markov's inequality.

Consequently all but $o(1)$ of the $Q$ mass outside $B$ lies on paths of cost at most
$$
 b_k\sqrt k=(\log r+3a)/(1-C\theta),\qquad b_k\to c .
$$
Switch the generator to independent $\pi$ draws just **before** the first step that would exceed this predictable budget, for that and all later steps. Couple the two processes until the switch. For any test event $A$, $Q(A\setminus B)$ is at most the probability of $A$ under the switched process plus $o(1)$. There is no conditioning of the generator on a joint endpoint event.

Project $G$ onto $\mathcal B_{b_k}$. For a positive limiting distance $d$, let $F$ be the unit residual and $h_F$ the support function of this set at $F$. Then $\langle G,F\rangle=h_F+d_k$ with $d_k\to d$. In the switched process the sum of conditional means of $F(X_i,Y_i)/\sqrt k$ is at most $h_F$ on **every path**. Indeed it pairs $F$ against the sum of $f_{\nu_i}\otimes f_{\eta_i}/\sqrt{k}$, which belongs to the budget set by construction. The average conditional variance of $F$ differs from one by at most $C\sum_i\sqrt{D_i}/k=O(k^{-1/4})$ by Pinsker and boundedness of the unit score. Thus the sum after subtracting its predictable drift converges to a standard normal by the martingale central limit theorem. Equivalently one can expand the centred conditional characteristic functions to second order, whose errors from $1-z^2/(2k)$ have sum of expected absolute values $o(1)$ at each fixed real $z$.

Test $A=\{\sum_i F(X_i,Y_i)/\sqrt{k}>h_F+d_k/2\}$. Under the target, the mean is $h_F+d_k$, the variance tends to one and the centred statistic converges to a standard normal. Under the switched process its drift is bounded above by $h_F$. The probability difference on $A\setminus B$ is therefore at least $\Psi(d)-o(1)$. The zero-distance case needs no lower bound. This proves (1) for bounded alphabets.

## 4. Growing sections

If $G$ is positive semidefinite with diagonal at most $C$, its trace on $L^2(\pi)$ is at most $C$. Retain the first $m$ features in a Gram representation. The discarded Hilbert–Schmidt norm is at most $C/\sqrt m$ by ordering the eigenvalues. The retained feature vectors have norm at most $\sqrt C$. Quantize these vectors in a finite grid, then merge cells of mass below $\delta^2$ divided by the grid size into the largest cell. For any small fixed $\delta$ we can choose $m$ and the grid so that the conditional expectation $\bar G$ given the two cells satisfies $\|G-\bar G\|_2\le C'\delta$. Indeed the discarded features cost at most $\delta$, rounding the retained inner products costs $O(\delta)$ and the merged pairs have probability at most $2\delta^2$. All remaining cell masses are bounded below by a constant depending only on $\delta,C$.

The image of $\mathcal B_c$ under this conditional expectation is exactly the coarse budget set. Entropy contracts under grouping, and filling each cell according to its conditional $\pi$ law lifts every coarse construction at unchanged cost, including limits. Orthogonality then shows that the distance for the coarse problem equals the distance from the lifted $\bar G$ to the full budget set. This differs from the original distance by $O(\delta)$.

Grouping and independent filling on each side cannot increase nonnegative rank. The target and the filled coarse target have product TV distance $O(\delta)$ by Pinsker and the one-copy chi-squared bound $2\|G-\bar G\|^2/k$, since the coarse density is at least $1/2$ for large $k$. Apply the finite result at fixed $\delta$, then send $\delta$ to zero. This proves (1) without a lower bound on individual configuration probabilities.

## 5. What a magnetic field changes at fixed signal strength

At fixed finite width with positive coupling the first excitation is simple, by [strict monotonicity of the layer operator](../layers/Phi.md). Write $\phi=v_2/v_1$, oriented increasing and normalized in $L^2(\pi)$. If $\sqrt k(\lambda_2/\lambda_1)^s\to A>0$, the higher modes vanish after multiplying by $\sqrt k$ and $G\to A\phi\otimes\phi$. Define
$$
 C_*(\phi)=\inf\{c:\phi\otimes\phi\in\mathcal B_c\}.
$$
By (1) the least asymptotic log-rank coefficient for vanishing error is $A C_*(\phi)$. This concerns the coefficient of $\sqrt k$ in the log rank. There is no assertion about convergence rates at the threshold.

**Zero field.** Suppose $\mathbb E_\pi e^{u\phi}\le e^{u^2/2}$ for all real $u$. The entropy variational inequality gives $|\mathbb E_\nu\phi|^2\le 2D(\nu\Vert\pi)$. Consequently the support of $\mathcal B_c$ in direction $\phi\otimes\phi$ is at most $c$. Conversely using $\nu=\eta$ with density $1+t\phi$ and coefficient $1/t^2$ costs $2D(\nu\Vert\pi)/t^2\to1$. Closure and rescaling give $\phi\otimes\phi\in\mathcal B_1$. Hence
$$
 C_*=1,\qquad e_k(r)\to\Psi((A-c)_+).
$$
At the fixed decimal coupling above, symmetry and the [integer bounds on the slow mode](../layers/Phi.md) imply the hypothesis at zero field for $q=3,4,5$. They establish $\|\phi\|_\infty<\sqrt{3}$ at those widths. No extension of this norm bound to all sizes is required or assumed.

**A strict improvement at generic nonzero field.** Put $m_j=\mathbb E_\pi\phi^j$. For $1+t\phi>0$ and $t\ne0$, the same construction gives
$$
 C_*\le B(t)=\frac{2}{t^2}\mathbb E_\pi[(1+t\phi)\log(1+t\phi)]
 =1-\frac{m_3}{3}t+\frac{m_4}{6}t^2+O(t^3).
 \tag{2}
$$
If $m_3\ne0$, a perturbation in the direction of its sign strictly improves on the local quadratic cost. This mechanism applies to **every fixed finite connected ferromagnetic section** with strictly positive axial and in-plane edge couplings, for all real uniform fields except a finite set, as follows.

The simplicity and orientation of both eigenvectors give real analyticity in $h$ of $m_3$. As $h\to+\infty$ the transfer divided by its all-plus diagonal tends to the one-coordinate projector onto all plus. Thus $\pi(+)\to1$ and $b=\phi(+)=\max\phi\to0$ by centring and unit variance. The positive part of $\phi$ contributes at most $b^2$ to its second moment and at most $b^3$ to its third. The negative part has second moment tending to one on a set of probability at most $1-\pi(+)$, so its absolute third moment diverges by Hölder. Hence $m_3\to-\infty$. Spin reversal gives the opposite limit for negative fields. Analyticity now excludes accumulation of zeros on compact intervals. Moreover, taking $t=-1/b$ in (2) by continuity, Jensen under $\nu$ gives $D(\nu\Vert\pi)\le\log(1+t^2)$, so $C_*\to0$ as $|h|\to\infty$. This conclusion compares separately normalized weak signals. It does not hold the physical propagation distance fixed.

### Matching lower bound for a finite tilt

Set $Z=\log(1+t\phi)$, take expectations under $\pi$ and suppose
$$
 \mathbb E[(2+t\phi)Z]=0,\qquad
 D=\mathbb E[e^Z Z]=-\mathbb EZ>0,\qquad
 \mathbb E e^{uZ}\le e^{Du(u-1)}\quad(u\in\mathbb R). \tag{3}
$$
The first equation is the stationary condition for (2). Then $\psi=(Z+D)/\sqrt{2D}$ satisfies the unit Gaussian moment generating function bound. The entropy argument for $\psi$ gives
$$
 C_*\ge\langle\phi,\psi\rangle^2=2D/t^2=B(t).
$$
Thus this tilt is optimal even among arbitrary mixtures with different left and right factors, arbitrary correlations within each vector and arbitrary label weights. Optimizing (2) alone would only give an upper bound.

One way to prove (3) is a differential inequality. Write $F(u)=\mathbb E e^{uZ}-e^{Du(u-1)}$. Both 0 and 1 are double zeros by stationarity and normalization. It suffices to show
$$
 F^{(4)}-6D F''<0\qquad\text{on }\mathbb R. \tag{4}
$$
Indeed $g=F''$ has at least two zeros between 0 and 1 by Rolle. Between two zeros $g$ is strictly positive, since a nonpositive interior minimum would violate (4). Thus these are the only two zeros. They are simple, since zero slope there would give negative second derivative and contradict positivity on the inside. Hence $F$ is concave on the two outer intervals and convex on the middle interval. Its tangents at 0 and 1 vanish and the chord on the middle interval is nonpositive. This proves (3).

**Small-field consequence.** A sufficient condition for (4) is $Z^2<6D$ pointwise, since the Gaussian term contributes a nonnegative fourth derivative minus $6D$ times its second derivative. At any fixed zero-field section with $\|\phi\|_\infty<\sqrt3$, this condition persists for the small nonzero stationary tilt. Indeed the first equation of (3), divided by $t^3/6$, is $m_3-m_4t+O(t^2)=0$. The implicit function theorem gives $t=m_3/m_4+O(m_3^2)$ as $h\to0$, and $2D/t^2\to1$. For sufficiently small nonzero $h$, $m_3$ is nonzero by the preceding analyticity argument. Equations (2)–(4) therefore give the sharp expansion
$$
 \boxed{\displaystyle C_*(h)=1-\frac{m_3(h)^2}{6m_4(h)}
             +O(|m_3(h)|^3).} \tag{5}
$$
This depends on the shape of the normalized eigenfunction. The gap has already been removed by matching $A$.

The supremum bound in this small-field argument can be weakened to the strict zero-field Gaussian moment inequality away from zero and $m_4(0)<3$. For the same stationary tilt set $w=ut$ and compare
$$
 F_t(w)=\mathbb E e^{wZ/t}-\exp[(D/t^2)w(w-t)] .
$$
Its two double zeros are at $0,t$. It converges locally with four derivatives to the zero-field moment generating function minus $e^{w^2/2}$ by finite support. The fourth derivative is therefore strictly negative in a fixed neighbourhood of zero for small fields. Hermite interpolation at the two double zeros gives $F_t(w)=F_t^{(4)}(\xi)w^2(w-t)^2/24\le0$ there. On the remaining compact intervals use the strict limiting inequality, and for large $|w|$ use uniform boundedness of $Z/t$ against quadratic growth of the exponent on the right. This proves (5) also in the small- and large-coupling regimes of [Phi.md](../layers/Phi.md) at every fixed square side.

### A finite field at which the sharp coefficient can be enclosed

For $q=3$, $K=221654626/10^9$ and $h=1/10$ we obtain
$$
 \boxed{\quad 0.58021637<C_*<0.58021642.\quad} \tag{6}
$$
For the global inequality, put $m=D(2u-1)$ and let $z_i$ denote the values of $Z$. After dividing the left side of (4) by the positive Gaussian exponential, it is exactly
$$
 \sum_i a_i e^{-(m-z_i)^2/(4D)}-m^4-6D m^2,\qquad
 a_i=\pi_i z_i^2(z_i^2-6D)e^{(z_i+D)^2/(4D)} .
$$
The [integer interval computation](../layers/entropy.py) puts a root of the first equation of (3) in $[-1.47445739,-1.47445737]$ by opposite strict signs, with all densities positive throughout. Using this entire interval gives $0.6307023295<D<0.6307023604$. For $|m|\ge1.2$ replace the sum by $\sum_i\max(a_i,0)$ and use $|m|\ge1.2$ in the two negative terms. The upper bound is below $-1.19$. For the remaining interval, the program evaluates eight **whole intervals** of width $0.3$. The largest upper bound is below $-0.265$. Thus (4) holds everywhere, proving (6) by the dual argument. [Arithmetic output](../layers/entropy.txt) gives the individual bounds.

Run `OPENBLAS_NUM_THREADS=1 python entropy.py` from the layers directory with NumPy and SciPy. The floating point solver proposes two vectors and eigenvalues only. To detail the enclosures, let $S=10^{15}$. The matrix of rounded entries differs from $ST$ entrywise by at most one by the degree-80 Taylor remainder on $[-7,7]$. The proposed vectors have norms within $10/S$ of one and their normalized residuals against the rounded matrix divided by $S$ are below $5\cdot10^{-11}$. The exact residual increases by at most $512/S$. If $a,b$ are the integer parts of the two proposed eigenvalues, both exceed their respective floors by at least $0.01$ and $a>b+102$. Hence there are two distinct eigenvalues above the respective floors. Direct integer multiplication after increasing the rounded entries by one gives an upper bound
$$
 \operatorname{tr}T^4<a^4+b^4+(b-101)^4.
$$
Every other eigenvalue is below $b-101$. Thus the two proposed eigenpairs identify the leading two with separation from the remaining spectrum greater than 100. The sine of each eigenvector angle is bounded by the exact residual divided by 100. Multiplication by $\sqrt2$ and the normalization error leave each coordinate error below $10^{-12}$. This also fixes the sign via the all-plus entry.

All later operations round outwards on a grid of mesh $10^{-16}$. For the log on $[1,2]$ the first 17 odd terms of twice the inverse hyperbolic tangent at $(x-1)/(x+1)$ have remainder bounded by $18/(8\cdot35\cdot3^{35})$. Integer powers of two reduce all other arguments to this interval. For the exponential divide by 16, use degree 20 with remainder at most $3/21!$, and square four times. Both remainders fit in a single grid unit before the subsequent operations.

The limiting value in (6) is a property of a finite cylinder at the specified coupling and field. Equation (1) is more general, but does not evaluate its projection for a growing section from the gap alone. In particular no extrapolation of the finite-width coefficients to the three-dimensional critical bulk is implicit.

[LimitCost.md](LimitCost.md) passes the cost to a critical scaling cylinder with $q\to\infty$ under additional spin-field and spectral hypotheses. [Fourth.md](Fourth.md) obtains a strict fourth-moment deficit without assuming spin-field convergence.
