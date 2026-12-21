# The three-dimensional Ising model

[中文研究导读](README.zh-CN.md) · [Pressure intervals](pressure/pressure.csv) · [Exact coefficients](series/order23.csv) · [Boundary experiments](layers/README.md)

How does the geometry used to represent a layer change the accuracy of its predicted free energy? We study the simple cubic nearest-neighbour ferromagnet. Spins take values $\sigma_i=\pm 1$, the interaction $K\ge0$ and uniform field $h$ are dimensionless, and each bond is counted once.

$$
p(K,h)=\lim_{\Lambda\uparrow\mathbb Z^3}
\frac{1}{|\Lambda|}\log\sum_\sigma
\exp\left(K\sum_{\langle i,j\rangle}\sigma_i\sigma_j+h\sum_i\sigma_i\right).
$$

The physical free energy per site is $-k_BT p$. The right field derivative at zero is the spontaneous magnetization. All logarithms are natural unless a base is shown.

These are **AI-assisted research drafts and reproducible computations**. The arguments below are proposed for independent mathematical scrutiny. They have not been peer reviewed or formally verified. The exact critical coupling, exact exponents and an analytic solution of the full equation of state remain open in this project.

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
* [Nonzero field](theory/Field.md) and [ordered phase](theory/Ordered.md) — coefficient locality and the Lee–Yang circle theorem handle every nonzero field. Aligned planes and truncated correlations handle the ordered zero-field regime. Taking the larger of the free and aligned trial quotients avoids knowing $K_c$ beforehand.
* [Boundary selection](theory/Spatial.md) — the reflected covariance also bounds the cost of choosing a single bottom configuration. A local choice uses two candidates per spin. The numerical comparison includes free, aligned, greedy and exhaustive choices.

## 2. Computing pressure directly

[Exact activity expansion](series/README.md). Fixing the occupation marginal separately at every site cancels supports with articulation points. A second application to the rooted derivatives reduces the local inverse calculation to small cuboids. The resulting table has 477 nonzero integer entries through order 23. A deletion recursion agrees on all 187 entries through order 15. Regrouping reproduces the three zero-field series of [Guttmann and Enting, Table 2](https://arxiv.org/pdf/hep-lat/9212032#page=21) through order 25. No highest-order claim is made.

[From moments to observables](theory/Pressure.md). The first $2n-1$ cosine moments of the Lee–Yang zeros yield a Gauss approximation with

$$
0\le p_n(K,h)-p(K,h)\le \frac{1}{n(e^{4n|h|}+1)}.
$$

[Geometric bounds](theory/Transverse.md) narrow the interval near zero field. At the fixed decimal $K=0.221654626$ the numerical intersections include

| $h$ | Lower pressure | Upper pressure |
|---:|---:|---:|
| 0 | 0.777464073686 | 0.780633222820 |
| 0.1 | 0.842817350445 | 0.843132562993 |
| 0.2 | 0.923990112400 | 0.923994836837 |
| 0.5 | 1.193685157123 | 1.193685157129 |

The decimal coupling is taken from a [Monte Carlo estimate](https://arxiv.org/abs/1806.03558), with no assertion that it equals $K_c$. The intervals use arithmetic assumptions specified in the calculation notes. [Four free boxes](theory/Boxes.md) give a separate approximation with controlled surface cancellation.

## 3. Can the same coefficients locate the transition?

[A positive polynomial sequence](theory/Phase.md) turns the first $n-1$ cosine moments into
$$
 R_n(K)=1+2\sum_{j=1}^{n-1}(1-j/n)^2 c_j(K).
$$
In the high-temperature phase $nR_n$ converges to the susceptibility. At criticality $R_n$ vanishes while $nR_n$ diverges. In the ordered phase $R_n$ converges to the spontaneous magnetization. As a consequence every sequence of solutions of $R_n(K)=1/\sqrt n$ converges to $K_c$. This uses classical results about the transition. It supplies no finite-order error bar for $K_c$. In fact the [last available crossing](series/phase.csv) at $n=24$ is about $0.15719$, far from the Monte Carlo estimate. The growth rate of the exact polynomials at large order remains the key unknown for this approach.

## 4. Reproduce the calculations

Python 3.10 or later and a GNU C++17 compiler are sufficient. The calculation used Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0.

```sh
python -m pip install -r requirements.txt
(cd series && python zero_field.py && python phase.py)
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
