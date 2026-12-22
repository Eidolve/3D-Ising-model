# Critical periodic boxes, the whole transfer spectrum and the first gap

Take the simple cubic nearest-neighbour ferromagnet at $K_c$. For $n_i/q\to a_i>0$ and $h_q=t_q/s_q$, $t_q\to t\in\mathbb R$, use the bulk magnetic normalization of [Torus.md](Torus.md). Let $p(h)$ be the infinite-volume log partition sum per site. Define the residual **total** log partition sum
$$
 F_q(n,h)=\log Z^{\rm per}_{n_1,n_2,n_3}(h)-n_1n_2n_3p(h).
$$
This is a proposed consequence of the explicit full-space inputs in [Torus.md](Torus.md) and [Modes.md](Modes.md), including Huang's spin convergence and local screening results. They are hypotheses from a recent preprint. We give a second derivation of the normalizing constant using a separate magnetic input in Section 4. Neither route takes finite-size scaling on the torus as an axiom.

## 1. Limits

For a transverse section with periods $n_1,n_2$ let $\lambda_{i,q}$ be the decreasing eigenvalues of the symmetric axial transfer, counted with multiplicity. Then
$$
 \boxed{\begin{aligned}
 q\log(\lambda_{1,q}/\lambda_{i,q})&\longrightarrow
                         \omega_i(a_1,a_2;t) \quad\text{for each fixed }i,\\
 F_q(n,h_q)&\longrightarrow \mathcal F(a_1,a_2,a_3;t)\in(0,\infty).
 \end{aligned}} \tag{1}
$$
Write $S_{a,b}(u;t)=\sum_i e^{-u\omega_i(a,b;t)}$. The list begins at $\omega_1=0$, has a positive gap, and tends to infinity. The sum converges for every $u>0$. There is a real constant $P(a,b;t)$ with
$$
 \mathcal F(a,b,u;t)=uP(a,b;t)+\log S_{a,b}(u;t). \tag{2}
$$
All three choices of propagation axis give the same $\mathcal F$. These are statements about a flat torus. No identification of $\omega_i$ with scaling dimensions on a sphere is used. See [Schuler et al.](https://arxiv.org/abs/1603.03042) for finite-torus levels from quantum models, exact diagonalization, Monte Carlo and the epsilon expansion.

For the square cylinder, with the additional pin replacement input of [Simple.md](Simple.md),
$$
 \omega_2(1,1;t)<\omega_3(1,1;t).
$$
In particular the first positive limiting energy is simple. On every compact interval of scaled fields the first eigenfunction, oriented increasing, can be recovered to arbitrary accuracy from the conditional expectation of a distant layer magnetization, uniformly over initial configurations. The temperature is held at $K_c$ throughout. The result is silent about the rate at which a microscopic coupling error can approach zero.

## 2. From a spin law to all traces

Section 6 of [Torus.md](Torus.md) gives a limiting field on an infinite cylinder. The inference from the field to the spectrum has two steps. By [Modes.md, (1)](Modes.md) a whole-layer mode of bounded rescaled energy can be approximated in mean square by a finite choice of functions of spin smears in an arbitrarily short time interval around its layer. This rules out hidden modes at finite energy. In the limit take the intersection of the fields of all these intervals, called the section germ. Conditional translation on the germ has exactly the limiting spectral decomposition by [Modes.md, (5)](Modes.md). Completeness there follows by letting the translated distance decrease to zero. Thus every convergent subsequence gives the same ordered energies and multiplicities.

For clarity, the proof written for unit square sections in Modes.md extends as follows. Work in units of the same $q$. All unwrapped cube radii are chosen less than $\min(a_1,a_2)q/10$, and every covering number changes by a fixed factor on compact sets of positive aspects. The time-$q$ diagonal bound and the lower gap bound follow from [Spectrum.md, Section 2](Spectrum.md) at the smallest side or a smaller fixed fraction of $q$, and monotonicity of diagonal return densities. The eigenvalue counting lower bound needed for each fixed index follows by placing the separated pairs of squares in a fixed positive fraction of the shorter side, exactly as in Section 3 there. For the compactness proof use coordinates $a_j x_j/n_j$ in the transverse directions, with cell field multiplied by $n_1 n_2/(a_1 a_2 q^2)$ to keep the correct test integral. A local Euclidean chart then differs from a translated mesh-$1/q$ chart by a linear map tending to the identity and a translation tending to a fixed vector along subsequences. Pullbacks of fixed-degree kernels preserve relative compactness on slightly smaller boxes, by approximation by continuous functions and uniformly bounded Jacobians. The cell precisions have a factor tending to one, harmless in the choice of the observation radius. This proves the extensions to rectangles and to convergent $t_q$.

Alternatively, Section 4 below proves trace and energy convergence without the mode observability argument. That route does not identify the continuum eigenfunctions.

## 3. Normalization without knowing the bulk pressure

Write $n^{(j)}$ for the shape obtained by doubling the first $j$ periods of $n$. Set
$$
 D_{j,q}=2\log Z_{n^{(j-1)}}-\log Z_{n^{(j)}},\qquad
 H_q=4D_{1,q}+2D_{2,q}+D_{3,q}.
$$
All boxes use the same $h_q$. In direction $j$ put $L=n_j$, $S_L=\operatorname{tr}(T/\lambda_{1,q})^L$ for the current transverse rectangle. Exactly,
$$
 D_{j,q}=2\log S_L-\log S_{2L},\qquad
 H_q=8F_q(n,h_q)-F_q(2n,h_q).
 \tag{3}
$$
The first quantity is positive and lies between $\log S_L$ and $2\log S_L$. By the uniform upper bounds at arbitrary fields each $H_q$ is bounded by a shape-dependent constant, even after scaling all periods by the same integer. Therefore
$$
 F_q(n,h_q)=\sum_{l\ge0}8^{-l-1} H_q(2^l n,h_q). \tag{4}
$$
Here the notation on the right specifies the starting box and physical field for the three doublings. The remainder vanishes by the thermodynamic limit at fixed $q,h_q$ as the volume grows. The series tail after $m$ terms is at most $C_a8^{-m}$ uniformly in $q,h_q$.

For each fixed $l$ the traces in (3) converge by Section 2, either retaining $q$ as the reference scale or replacing $t$ by $2^{ly_h}t$ in units of $2^l q$. Passing through (4) proves the second part of (1). Its strict lower bound follows already from the first trace in (3). At zero field all rescaled doublings have the same limit, so $\mathcal F(a;0)=\lim H_q/7$. For a cube, the directly measured quantity is $(8\log Z_{q,q,q}-\log Z_{2q,2q,2q})/7$. The unknown pressure cancels identically.

To obtain (2), subtract the trace term at one fixed reference length, say $n_3=q$. This proves convergence of $q[\log\lambda_{1,q}-n_1 n_2 p(h_q)]$ to $P(a_1,a_2;t)$. It is independent of the axial length. The trace tends exponentially to one as $u\to\infty$, so $P$ is also the limiting slope of $\mathcal F$. Changing the unit of length gives
$$
 \mathcal F(ba_1,ba_2,ba_3;t)=\mathcal F(a_1,a_2,a_3;b^{y_h}t).
$$
Sequential convergence for every approaching set of parameters implies continuity by diagonal selection. For any fixed transverse shape, (2) gives real analyticity in $u>0$ and strictly positive second derivative, the thermal variance of the limiting transfer energies. In particular the universal shape is not exactly affine on any finite interval.

## 4. A second route using a magnetic field

This section needs the torus spin result, the elementary transfer bounds of [Spectrum.md](Spectrum.md), and the homogeneous positive-field estimate [Goel, Theorem 1.2, (1.2)](https://hexagonmath.org/pdf/2612.03270v2#page=3). It requires neither the proof of Modes.md nor a continuum spectrum. For a fixed shape let
$$
 G_a(t)=\log\mathbb E\exp[t\Phi_a(1)],\qquad
 B_n(h)=2\log Z_n(h)-\log Z_{n_1,n_2,2n_3}(h).
$$
For $a'=(a_1,a_2,2a_3)$, the torus spin law gives
$$
 B_n(t_q/s_q)-B_n(T/s_q)\ \longrightarrow\
 2[G_a(t)-G_a(T)]-[G_{a'}(t)-G_{a'}(T)] .
$$
Only the additive constant is missing. We claim $\lim_{T\to\infty}\limsup_q B_n(T/s_q)=0$.

To see this put $s_\ell=s_q/T$, so for each fixed large $T$, $q/\ell\to T^{1/y_h}$. Cut the cylinder of length $n_3$ open at its ends and give the end layers their full in-plane weights. The joint endpoint density is the transfer power up to row and column factors. Denote normalized indicators of the two end assignments by $F,G$, each chosen to be all plus or all minus on its own end. Both are monotone in one direction. Reveal the middle layer in $O_a((q/\ell)^2)$ patches of radius at most $\ell$. Under any initial segment of the reveal the conditional mean of $G$ is bounded by a fixed constant. Indeed it is between its expectations for the two extreme entire middle layers, both bounded by the endpoint-to-middle probability ratios of Spectrum.md, Section 2, with arbitrary fields.

The expected absolute martingale increment of $F$ for a patch is at most its unconditional range under plus versus minus pins on the patch, by the FKG range inequality in [Screening.md](Screening.md). Around each patch fits an unwrapped homogeneous cube of radius $c_a q$. Conditional on the shell, the patch probabilities coincide with those for the homogeneous full-space system given the same shell assignment. The assumed mixing bound compares every such probability to its homogeneous marginal within $\exp(\pm C_a e^{-c_a q/\ell})$. Hence the range of the normalized $F$ under the two pins is $O_a(e^{-c_a q/\ell})$ by Bayes, even if the end event is rare. After the whole middle plane is revealed the ends are conditionally independent. Summing products of the martingale increments gives
$$
 |\mathbb E[FG]-1|\le C_a(q/\ell)^2 e^{-c_a q/\ell}.
$$
For all four extreme signs this controls their log cross ratio. Ferromagnetic log-supermodularity bounds every endpoint log cross ratio by twice the extreme range, by comparing each end to its all-minus assignment. Row normalization of the Perron transform gives $\log S_{n_3}$ at most the maximum absolute log cross ratio. This proves the claim by (3).

It follows that the limiting $B$ is obtained by sending $T\to\infty$ in the field difference above. Formula (4) again determines the residual. Even the entire trace can be read off from these pressure-free quantities. With the aspect $u$ varying in the third direction and $B(u)=\lim B_n(t_q/s_q)$,
$$
 \log S_{a_1,a_2}(u;t)=\sum_{j\ge0}2^{-j-1} B(2^ju).
$$
This identity follows by iterating (3) and using the large-length trace bound. Convergence of the ordered spectral list follows from subsequential compactness, uniform trace tails and uniqueness of a discrete Laplace transform. For example, subtract the vacuum and read off the lowest remaining exponent and its multiplicity at infinite length, then repeat.

With the additional bulk equation of state of Goel's Theorem 1.3 the two independent normalizations imply the check
$$
 \mathcal F(a;t)=\mathcal F(a;0)+G_a(t)
 -a_1a_2a_3\,\frac{M}{1+p_*}|t|^{1+p_*},\qquad p_*=\frac{\Delta}{3-\Delta}.
$$
The field expansion of the finite-shape term $G_a$ at zero is even analytic. The fractional term here comes entirely from subtracting the infinite-space pressure.

For the thin-film limit, signed seams and the absolute coefficient in the eigenvalue count, see [FilmSpectrum.md](FilmSpectrum.md).
