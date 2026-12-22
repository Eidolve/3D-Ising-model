# The three-dimensional Ising model

[中文研究导读](README.zh-CN.md) · [Pressure intervals](pressure/pressure.csv) · [Exact coefficients](series/order25.csv) · [Boundary experiments](layers/README.md)

We study the simple cubic nearest-neighbour ferromagnet. Spins take values $\sigma_i=\pm 1$, the interaction $K\ge0$ and uniform field $h$ are dimensionless, and each bond is counted once.

$$
p(K,h)=\lim_{\Lambda\uparrow\mathbb Z^3}
\frac{1}{|\Lambda|}\log\sum_\sigma
\exp\left(K\sum_{\langle i,j\rangle}\sigma_i\sigma_j+h\sum_i\sigma_i\right).
$$

The physical free energy per site is $-k_BT p$. The right field derivative at zero is the spontaneous magnetization. All logarithms are natural unless a base is shown.

These are **AI-assisted research drafts and reproducible computations**. The arguments below are proposed for independent mathematical scrutiny. They have not been peer reviewed or formally verified. The exact critical coupling, exact exponents and an analytic solution of the full equation of state remain open in this project.

## The bulk zero-free region and a field on one line

On any finite ferromagnetic Ising graph with zero-field pair matrix $G$, set $F_{ij}=\sqrt{G_{ij}}$ entry by entry. For complex site fields $z$ put $D=\operatorname{diag}(|z_i|)$. The [imaginary-field calculation](theory/RootFlow.md) gives
$$
 \rho(D^{1/2}F D^{1/2})<1\ \Longrightarrow\ Z(z)\ne0,\qquad
 \alpha\ge\left(\sum_x\sqrt{G(x)}\right)^{-1}\gtrsim(\chi L^3)^{-1/2}.
$$
The second result concerns the uniform field on the disordered cubic lattice, with $L=\max(1,\lceil\xi\rceil)$ from the zero-field exponential length. It removes the logarithm from our lower bound without a critical arm hypothesis. The one-site shift gives a quadratic nonnegative for every real shift parameter, which bounds its linear coefficient, the three-point response.

[The critical line calculation](theory/Line.md) keeps every three-dimensional bond and puts the field on $n$ consecutive sites. Assuming the stated two-point powers and bounded interaction of separated positive fields, the first zero satisfies $a_{1,n}\asymp1/(n\sqrt{g(n)})$, with $g(n)=G(ne_1)$. The susceptibility per unit length is finite. The line sum, standardized by its variance, tends to a Gaussian. Its fourth and higher even cumulants retain a different scale. Under additional bulk correlation limits, removing the quadratic term gives an entire function whose zeros and large-field asymptotics determine the singular line pressure. The proof controls collisions on the line by splitting a closest pair at every step of the cumulant expansion.

[Periodic cubes of sides 8 through 96](layers/Line.md) give a finite-geometry comparison. For a winding line from side 16 to 96 the first angle times the line standard deviation increases by $20.12\pm1.24$ percent. Replacing the variance by the covariance of the two halves gives $4.30\pm0.22$ percent. The remaining drift and the effect of opening the line are measured separately.


## Singular behaviour at the Lee–Yang edge

Let $\alpha$ be the Taylor radius of the bulk pressure in $h$ at zero, and $\alpha_n$ the first positive imaginary field zero in a free cube of side $n$. Fix $0<K<K_c$, write $h=iy$, and let $\Delta=1-(y/\alpha)^2\downarrow0$. The [edge response argument](theory/EdgeResponse.md) gives
$$
 c_K\Delta^{-1/2}\le p''(iy)\le C_K\Delta^{-5/4},
 \qquad c_K\Delta^{-1/10}\le \xi_2(iy)\le C_K\Delta^{-1/2},
 \qquad 0\le\alpha_n/\alpha-1\le C_K(\log n/n)^2
$$
for large $n$ in the last estimate. Here $\xi_2$ is the second-moment length of the truncated pair. If the density just above the edge has a power $\sigma$, the resulting bounds are $-1/4\le\sigma\le1/2$. The fixed-temperature proof needs no critical scaling assumption. It uses positive spectral weights for individual sites and a local imaginary-field shift that bounds spatial variation of the response.

[Movement of the edge with temperature](theory/LeeYang.md) is a different limit. Given the real critical plus-shell estimate $\pi_c(r)^2\lesssim g_c(r)$, we get $\alpha\asymp(\chi\xi^3)^{-1/2}$ on approach from the disordered side, with simultaneous bounds on all response orders. The note distinguishes external inputs, a [proposed plane argument for the bubble bound](theory/Bubble.md), and conclusions independent of that input.

At [high temperature](series/Edge/Matching.md), $\alpha(K)=\pi/2-\rho\sqrt K+O(K^{3/2})$, with $4.366929443726\le\rho\le4.387809575289$ for the adjacency norm of the self-avoiding walk tree. [Explicit finite-coupling enclosures](series/Edge/README.md) give $0.007771953881\le\tan\alpha\le0.074702579195$ and $12.445230250\le\chi\le28.315120294$ at $\tanh K=0.2$. The widening intervals near criticality expose the limits of finite moments and bounded walk memory.

## A reversed sheet, the periodic film and the cost of transfer

At zero field put $A=Z_{\rm A}(q,q,s)/Z_{\rm P}(q,q,s)$ for the antiperiodic to periodic ratio in the short direction and $B=Z_{\rm P}(q,q,2s)/Z_{\rm P}(q,q,s)^2$. We use $A,B$ locally in this section.

**Finite graphs.** A [comparison of signed bonds with a double cover](theory/Seam.md) gives $A\le B$ by counting the allowed sheet assignments for each current. Edge-disjoint frustrated cycles strengthen the inequality. For all $K>0$ and $s\ge3$, the infinite-area pressures obey
$$
 s(p-p_s^{\rm A})\ \ge\
 s(p_s^{\rm P}-p)-2s(p_{2s}^{\rm P}-p)
 +\log\frac{1+\tanh^{2s}K}{1-\tanh^{2s}K}>0 .
$$
This fixes the sign of the antiperiodic excess free energy at each thickness. The proof uses no critical inputs. The straight-cycle term is sharp for decoupled columns. The [direct spin sum](layers/seam.py) also gives an example where multiplying the penalties of overlapping cycles fails.

**Critical scaling, conditional argument.** [Local measurements on the torus](theory/Torus.md) and [observability of bounded-energy modes](theory/Modes.md) use the full-space convergence and screening results stated in [Huang's recent Hexagon preprint](https://hexagonmath.org/pdf/2612.02399v2) as hypotheses. They lead to [limits for periodic log partition sums and every fixed transfer level](theory/Shape.md). In the joint limit $s\to\infty$, $q/s\to\infty$ at $K_c$, define $\theta=\lim s^3(p_s^{\rm P}-p)>0$. The [film and spectrum calculation](theory/FilmSpectrum.md) gives, for fixed relative Frobenius error $0<\epsilon<1$,
$$
 \log D_\epsilon(T^s)\sim-\tfrac37\log B\sim
 \tfrac34\theta(q/s)^2,\qquad
 \lim s^3(p-p_s^{\rm A})\ge\tfrac34\theta .
$$
$D_\epsilon$ is ordinary matrix rank. The numerical value of $\theta$ is not fixed by this argument.

**Finite measurements.** At $K=0.221654626$, [lateral doubling](layers/Winding/README.md) reconstructs $B=(1.19\pm0.28)\times10^{-30}$ at $(q,s)=(128,8)$. [Signed joining](layers/Twist/README.md) gives $A=(5.75\pm0.63)\times10^{-10}$ at $(128,16)$. Errors here are sampling standard errors. [Two purities at the same width](layers/RankNote.md) give exact rank inequalities but leave exponentially different ranks possible for general spectra. This separates the information in two measurements from the additional information in the scaling law.

**A different limit on long cylinders.** For fixed connected transverse geometry $2\log(B/A)/(1-A)^2\to1$ as $s\to\infty$. If all transverse couplings vanish first the limit is $1/q^2$. At couplings $u/s$ the [exact crossover](theory/Loops.md) is the probability of a simultaneous meeting of two independent closed walks on the section. The proof uses the strict [even-sector inequality](theory/Orientation.md) for fixed couplings and a two-particle calculation for the crossover.

## At equal correlation strength, field changes the cost of a positive mixture

[The optimal error at a prescribed positive rank](theory/Budget.md) reduces the many-copy problem to a weighted Euclidean projection on single-copy kernels, with the sum of two relative entropies as cost. At a fixed cross-section take $\sqrt{k}(\lambda_2/\lambda_1)^s\to1$ and $\log r/\sqrt{k}\to c$. Here $r$ counts products of probability laws, each of which may couple all $k$ copies within either side. The coupling is fixed at $K=0.221654626$.

| Section | Field | Least $c$ for vanishing TV | Limiting TV at $c=0.6$ |
|---|---:|---:|---:|
| Sides 3, 4 and 5 | 0 | 1 | 0.158519… |
| Side 3 | 0.1 | Between 0.58021637 and 0.58021642 | 0 |

[Slow-mode enclosures](layers/Phi.md) yield the whole zero-field curve $2\Phi_{\rm N}((1-c)_+/2)-1$ at these widths. At positive field the upper construction uses rare, strongly biased conditional laws. [Integer interval calculations](layers/entropy.py) establish an accompanying dual bound over all real tilt parameters. The fixed-width coefficients do not require bulk scaling assumptions. At the exact critical coupling with field scaled to width, [first-mode isolation](theory/Simple.md) and [transport of the cost](theory/LimitCost.md) give a conditional limiting coefficient. Its value remains open. A [strict fourth-moment deficit](theory/Fourth.md) controls small tilts at zero field.

[Which information survives?](theory/Orientation.md) At zero field, retaining each layer up to a translation preserves the full limiting curve at fixed width. Forgetting the overall sign on just one side in each copy removes the signal. For shared random flips, the mean squared overlap of two independent sign patterns determines whether any signal remains.

## How much of a layer survives propagation?

For a square periodic section of side $q$, let $T$ be the symmetric transfer, $v$ its positive unit Perron vector, $A=T/\lambda_1$, and $S_j=\operatorname{tr} A^j$. Two entire layers at distance $s$ in the infinite cylinder have joint law $J_s(x,y)=v_x A^s(x,y)v_y$.

The [earlier calculation](theory/extensions/Periodic.md) treated the zero-field spectrum and Euclidean rank. [A multiscale positive-field argument](theory/Odds.md) now derives the required conditional probability ratios from the pair and plus-shell bounds alone. [Spectrum.md](theory/Spectrum.md) extends the result to a bounded critical field window. With $1\le s\le q$ and relative tolerance $\epsilon\le1/2$ on **every entry**, the least ordinary rank and least nonnegative rank both satisfy
$$
 \log(1+r)\asymp
 \min\left\{q^2,\ (q/s)^2+[(q/s)\log(1/\epsilon)]^{2/3}\right\}.
$$
[Positive quadrature](theory/Relative.md) preserves low-mode moments while using the full physical kernels in the factors. [Periodic sampling](theory/Quadrature.md) and [conditional evaluation](theory/KernelEvaluation.md) give a construction without transfer eigenvectors. The complexity estimate depends on spatial constants. [Cosine rotation](theory/Positive.md) gives an exact positive factorization of every optimal Euclidean truncation at sufficiently long distance.

**The answer changes for jointly encoded copies at long distance.** Write $\rho=(\lambda_2/\lambda_1)^s$. When $\rho\to0$ and $k(S_{2s}-1)\to w\in(0,\infty)$, the optimal total variation error of any fixed rank for $J_s^{\otimes k}$ tends to $2\Phi_{\rm N}(\sqrt w/2)-1$. To beat this by a fixed margin at fixed positive tolerance, the ordinary rank is polynomial in $k$ and nonnegative rank is $\exp(\Theta(\sqrt k))$. Both outputs must be probability tables. See [the transition and proof](theory/Common.md) and [the shorter-distance regime](theory/Channel.md). A fixed finite reversible transfer already exhibits the transition. The lattice bounds make it uniform as the section grows.

[Width five](layers/Power5.md) exposes the difference between Euclidean and trace errors. Keeping two modes of the fifth power costs under 1% in relative Frobenius norm under the stated statistical model yet loses about 1.82% of the trace. At width four [370 weighted configurations](theory/PeriodicSample.md) achieve 0.215% maximum relative error over all $2^{32}$ endpoint pairs, after orbit preprocessing and normalization. [Convolution of the exact finite-cylinder likelihood](layers/README.md) measures the crossover from independence. The numerical coupling is fixed at $0.221654626$.

## Which bulk mass do finite boxes measure?

For fixed $K,h>0$, the [periodic pressure error](theory/PeriodicMass.md) and [three film errors](theory/FilmMass.md) have the same logarithmic decay rate as the connected axial spin pair. The fixed-field argument needs no recent critical preprints. The joint weak-field limit uses additional magnetic inputs. [Screening](theory/Screening.md) and [the mixed force](theory/Mixed.md) address the crossover. Under stronger scaling hypotheses we obtain limiting forces for [aligned](theory/Aligned.md) and [opposite walls](theory/Opposite.md), [profiles on spheres and planes](theory/Boundary.md), and [bounds linking the amplitudes](theory/Profiles.md).

For [Goel's Question 9.3](https://hexagonmath.org/pdf/2612.03270v2#page=18), assuming the stated scaling and mixing inputs, [both pointwise signs occur](theory/Signs.md) for every connected order from four onwards at fixed positive field. [Amplitude inequalities](theory/Ratios.md) and [converging mass brackets](theory/Mass.md) address the two ratios. The latter require continuum observables including a supremum over local field strength. No numerical evaluation of those ratios is inferred.

## When does a slab reproduce the bulk field response?

At $K_c$ let $R=[h\,m(h)]^{-1/3}$ for $h>0$, and let $\bar m_q$ be the magnetization per spin averaged over a free slab of thickness $q$. Under the [bulk two-point and plus-shell estimates](theory/FreeGap.md), we obtain
$$
 1-\bar m_q(h)/m(h)\asymp \min(1,R/q).
$$
The [same relative error](theory/Surface.md) holds for the free slab's pressure change from zero field. For the difference of two thicknesses the relative magnetic error is at most $C(R/q)^3[1+\log(q/R)]$ when $q\ge R$. The proof uses the complex field dependence to control a derivative. [Actual cuboids](pressure/field_boxes.csv) show both the cancellation and its limits. [Independent monotone chains](theory/Reversal.md) locate a locally unique reversal of the free mixed magnetic error in $0.0286<h<0.0291$ under the stated statistical and arithmetic model.

* [From bulk pairs to films](theory/FreeGap.md). Under those hypotheses the lateral inverse correlation length is of order $1/q$. For both matching caps the magnitude of the discrete critical Casimir force is of order $q^{-3}$ throughout $0\le h\le A/(q^3\sqrt{g(q)})$ for any fixed $A$, where $g$ is the critical axial pair. [The input estimates](theory/CapRate.md) separate the roles of recent preprints. A weaker $O(q^{-7/3})$ pressure bound needs fewer inputs.
* [From field coefficients to length](theory/Dilation.md). A strict inequality at one fixed ratio of orders, uniform at large order, is equivalent to a spatial bubble bound and to a [length estimate for two replicas](theory/Overlap.md). All 325 finite slopes from the order-25 table satisfy the analogous inequality even at a provably subcritical coupling. The distinction between finite and uniform estimates matters.

## Pinning down the critical coupling

At $a=\tfrac12\log(1703471429734/2^{40})$, the [punctured lattice calculation](theory/Shell.md) replaces the even part of [Hübner's argument](https://hexagonmath.org/pdf/2612.04854v1) and gives $\chi(a)\le282100+1785838g(a)$ conditional on his odd calculation and arithmetic model. Here $g(a)$ denotes a nearest-neighbour correlation at coupling $a$. The [plaquette calculation](theory/ResponseBound.md) gives $(282100+1785838g)\,d(-1/\chi)/dK\le6\cdot428000$ on even tori of side at least ten for $K\ge a$. Together these give **$K_c>0.2189014294079652$ under that input**. The full upstream lower program reproduced $0.2189014059427234$ before the substitution. The gain is about $2.35\times10^{-8}$.

A different [two-sided bound from the high-field coefficients](theory/Envelope.md) gives width $O(n^{-2/5})$ from $2n-1$ moments using a recent finite-graph inequality. The explicit threshold is far too large at order 25. [Separated scales](theory/Intrinsic.md) remove the need for a supplied $K_c$ when reading critical response laws. The [two-level window](theory/Window.md) gives a faster conditional scaling prediction under stronger assumptions.

[Why the earlier threshold drifts](theory/Susceptibility.md). At $1/3<s<1$, every solution of $R_n(K_n)=n^{-s}$ eventually has $\chi(K_n)\sim n^{1-s}$. Even substituting the true bulk susceptibility into the original target $\chi=\sqrt{24}$ [moves the answer upward by at most 0.000541](series/Gap.md). The [weighted moment ratio](theory/Weighted.md) instead characterizes regular variation of the magnetization at fixed coupling. [Consecutive moments](theory/Crossing.md) and [thermal continuation](series/Thermal.md) give numerical estimates with no proved extrapolation error.

## 1. Representing a layer

For the standard symmetric transfer $T_L$ between periodic $L\times L$ spin layers, put

$$
p_x=L^{-2}\log\frac{x^*T_Lx}{x^*x},\qquad
p_{\mathrm{cyl}}=L^{-2}\log\lambda_{\max}(T_L).
$$

The error below is the loss from $p_{\mathrm{cyl}}$ to the best trial $p_x$ at maximum virtual dimension $D$. Take $L\to\infty$ first, then increase $D$. Statements for the square grid give bounds on the limsup. Constants may depend on the fixed temperature and field.

| Geometry of the trial vector | Parameters | Pressure loss in the proposed derivations |
|---|---|---|
| Open matrix product state, arbitrary spin order | $0<K<\infty$, any finite $h$ | $\Theta((1+\log D)^{-1})$ |
| Two-dimensional square PEPS | $K=K_c$, $h=0$ | $O((1+\log D)^{-2})$ |
| Two-dimensional square PEPS | Any other fixed finite $(K,h)$ | $O(D^{-a})$ for some $a>0$ |

At each fixed positive coupling and finite field the square-network upper bound eventually beats the best chain lower bound at the same $D$. This separates **representational accuracy**. Evaluating a two-dimensional network may cost more. The statements give neither a contraction time bound nor the exact optimal PEPS rate.

* [Chain theorem](theory/Layer.md) — the optimized open-chain pressure has a thermodynamic limit. The [lower bound](theory/Product.md) uses an entropy maximum over spin pairs and shows that each matched crossing bond incurs a mutual information cost. The same obstruction applies to trees of bounded degree.
* [Matching upper bound](theory/Hierarchical.md) — fix progressively finer separators in deeper layers and propagate the chosen assignments toward the physical layer. The proof at $K_c$ uses the classical infrared bound and covariance comparison. For $K>K_c$ an [aligned hierarchy](theory/OrderedChain.md) uses exponential decay in the pure phase.
* [Free slabs](theory/Free.md) — the overlap with the Perron vector controls the tail of the surface free energy. A difference of consecutive slab log partition functions converges with error $O(q^{-2})$ or better at criticality.
* [Mixed caps](theory/SlabBounds.md) — only one plus cap reverses the direction of the bound. This yields a computable interval using finite cuboids. Under explicitly stated pair, boundary and free-slab estimates, the specific free trial has [loss of order $q^{-3}$](theory/FreeLower.md), so the optimized critical PEPS loss is at most $O((\log D)^{-3})$ under these assumptions.
* [Nonzero field](theory/Field.md) and [ordered phase](theory/Ordered.md) — coefficient locality and the Lee–Yang circle theorem handle every nonzero field. Aligned planes and truncated correlations handle the ordered zero-field regime. Taking the larger of the free and aligned trial quotients avoids knowing $K_c$ beforehand.
* [Boundary selection](theory/Spatial.md) — the reflected covariance also bounds the cost of choosing a single bottom configuration. A local choice uses two candidates per spin. The numerical comparison includes free, aligned, greedy and exhaustive choices.

## 2. Computing pressure directly

[Exact activity expansion](series/README.md). Fixing the occupation marginal separately at every site cancels supports with articulation points. A second application to the rooted derivatives reduces the local inverse calculation to small cuboids. A diagonal transfer for the largest boxes and Taylor constraints at zero coupling give [25 high-field orders](series/order25.csv). The first 477 entries reproduce the 23-order table. A separate rooted algorithm matches the first 15 orders. Compact low-temperature sets complete the pressure, magnetization and susceptibility series through order 30 in $e^{-4K}$. [Thermal completion](series/Completion.md) combines the 25 magnetic orders with published zero-field data through order 27 in $\tanh K$. These are three different expansions.

[From moments to observables](theory/Pressure.md). The first $2n-1$ cosine moments of the Lee–Yang zeros yield a Gauss approximation with

$$
0\le p_n(K,h)-p(K,h)\le \frac{1}{n(e^{4n|h|}+1)}.
$$

[Geometric bounds](theory/Transverse.md) narrow the interval near zero field. At the fixed decimal $K=0.221654626$ the numerical intersections include

| $h$ | Lower pressure | Upper pressure |
|---:|---:|---:|
| 0 | 0.777464073686 | 0.780633222820 |
| 0.1 | 0.842917903362 | 0.843132562993 |
| 0.2 | 0.923991523812 | 0.923993481228 |
| 0.5 | 1.193685157125 | 1.193685157128 |

The decimal coupling is taken from a [Monte Carlo estimate](https://arxiv.org/abs/1806.03558), with no assertion that it equals $K_c$. Two additional moments narrow 31 of 42 pressure intervals and 36 of 42 magnetization intervals. The zero-field pressure interval here stays fixed. The intervals use arithmetic assumptions specified in the calculation notes. [Four free boxes](theory/Boxes.md) give a separate approximation with controlled surface cancellation.

## 3. Can the same coefficients locate the transition?

[A positive polynomial sequence](theory/Phase.md) turns the first $n-1$ cosine moments into
$$
 R_n(K)=1+2\sum_{j=1}^{n-1}(1-j/n)^2 c_j(K).
$$
In the high-temperature phase $nR_n$ converges to the susceptibility. At criticality $R_n$ vanishes while $nR_n$ diverges. In the ordered phase $R_n$ converges to the spontaneous magnetization. As a consequence every sequence of solutions of $R_n(K)=1/\sqrt n$ converges to $K_c$. This uses classical results about the transition. It supplies no finite-order error bar for $K_c$. In fact the [order-23 crossing](series/phase.csv) at $n=24$ is about $0.15719$, far from the Monte Carlo estimate. The growth rate of the exact polynomials at large order remains the key unknown for this approach.

## 4. Reproduce the calculations

Python 3.10 or later and a GNU C++17 compiler are sufficient. The calculation used Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

```sh
python -m pip install -r requirements.txt
(cd series && python zero_field.py && python phase.py && python gap.py && python susceptibility.py)
(cd series && python complete.py && python thermal.py && python crossing.py && python forecast.py)
(cd theory && python response_bound.py && python square_bound.py)
(cd pressure && python pressure.py && python strip.py && python tilted.py && python summarize.py)
(cd layers && OPENBLAS_NUM_THREADS=1 python greedy.py)
python geometry/parity.py
```

The quick run reads the included zero-field transverse table and exhaustive boundary table. To regenerate them and the exact expansion use the instructions in [series](series/README.md), [pressure](pressure/README.md) and [layers](layers/README.md). The data include 42 pressure and magnetization intervals, two small complete transfer spectra summarized in [slab.txt](layers/slab.txt), and eight matched-dimension boundary comparisons.

## 5. Separate questions

These supplementary drafts do not enter the results in Sections 1–3.

| Question | What the note uses |
|---|---|
| [Can we count random-current colourings and recover cluster information?](theory/extensions/Geometry.md) | A partial boundary over the two-element field, conditional cluster signs, and a separate conditional application of recent tensor preprints |
| [How many transfer levels survive propagation?](theory/extensions/Periodic.md) | Finite-volume trace and pressure inequalities, followed by explicitly conditional critical estimates |
| [Which local odd responses select an incipient cluster?](theory/extensions/Response.md) | Fixed observation windows, random currents, and an averaging argument |
| [What does a magnetic line endpoint measure?](theory/extensions/Endpoint.md) | Stated hypotheses on axial scaling and distinct-point limits, plus a fourth-cumulant hypothesis for the abundance of limiting zeros |

The rank of a fixed-current allocation, the rank of a transfer through a slab and the bond dimension used inside a layer refer to different tensors. The main pressure proofs do not assume a solution of the three-dimensional conformal field theory.
