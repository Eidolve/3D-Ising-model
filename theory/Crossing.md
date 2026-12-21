# What consecutive Lee–Yang moments reveal about criticality

[Moment tables and predictions](../series/crossing.csv) · [Implementation](../series/crossing.py) · [Positive means](Phase.md)

This is a finite-series inference and a conditional asymptotic argument. The numerical estimates below have no certified error bar. No critical coupling or exponent is supplied to the equations.

## The missing cancellation

Let $c_j$ be the cosine moments in [Pressure.md](Pressure.md), $c_0=1$, and put
$$
 S_n=1+2\sum_{j=1}^n c_j,\qquad
 q_n=\frac{-2n c_n}{S_{n-1}+c_n}.
$$
A threshold $R_n=n^{-1/2}$ in [Phase.md](Phase.md) enforces an arbitrary decay rate. If $R_n(K_c)\sim A n^{-a}$ with $a<1/2$, this threshold is smaller than the critical value by a factor tending to zero. This explains a potential systematic displacement at finite order.

Instead compare the last coefficient with the partial sum that must cancel at the transition. For any $q_n$ with nonzero denominator,
$$
 S_n/S_{n-1}=(2n-q_n)/(2n+q_n),\qquad
 c_n=-q_n S_{n-1}/(2n+q_n)
$$
whenever the displayed ratios exist. The factor $2n$ and the midpoint of the two sums fix the normalization. For the circle density proportional to $|\sin(\theta/2)|^a$, $0<a<1$, **every** $q_n$ equals $a$. Indeed integration of the derivative of $\cos((n-1/2)\theta)\sin^{a+1}(\theta/2)$ from $0$ to $2\pi$ gives
$$
 (n+a/2)c_n=(n-1-a/2)c_{n-1}.
$$
Starting with $c_0=1$ gives $(2n+a)c_n=-a S_{n-1}$ by induction. This model density motivates the statistic. The actual Ising density need not equal it.

**A sufficient condition for criticality.** If for a fixed $K$ the sequence $q_n$ is eventually defined and converges to some $a\in(0,1)$ then $K=K_c$ and the logarithmic magnetic exponent $1/\delta$ exists and equals $a$. Indeed the ratios above are eventually positive and
$$
 \log |S_n/S_{n-1}|=-q_n/n+O(n^{-3}).
$$
Hence $|S_n|=n^{-a+o(1)}$. Let $b_k=\int |1+e^{i\theta}+\cdots+e^{i(k-1)\theta}|^2d\nu_K$. Then $b_k=\sum_{j=0}^{k-1}S_j$ by summing the cosines. Its nonnegativity rules out an eventually negative sign of $S_n$, since $a<1$. Summing twice now gives $R_n=(2\sum_{k=1}^n b_k-b_n)/n^2=n^{-a+o(1)}$. Apply [Phase.md](Phase.md), Sections 1–2. There is no assumption on the existence of a density in this implication.

One sufficient hypothesis for convergence in the opposite direction is $c_j\sim-C j^{-1-a}$ with $C>0$, $0<a<1$ at criticality. Absolute summability and vanishing spontaneous magnetization imply $S_\infty=0$, so $S_n\sim(2C/a)n^{-a}$. The same conclusion $q_n\to a$ follows. A positive-field asymptotic by itself gives no such coefficient regularity. For instance a positive probability density proportional to $|\sin(\theta/2)|^a(1+\epsilon\,\mathbf1_{|\theta|>\pi/2})$ on $[-\pi,\pi]$ has the same small-field exponent. Integration by parts at the jump produces alternating terms of order $1/j$ on odd indices, larger than $j^{-1-a}$. This example concerns the analytic inference from positive measures alone.

A [weighted ratio](Weighted.md) removes the sensitivity to isolated Fourier coefficients. For $0<a<1$ its convergence to $a$ is equivalent to regular variation of $m(h)$ with index $a$.

## Finite crossings and a correction term

The simplest estimate solves $q_n(K)=q_{n-1}(K)$. After clearing denominators, factoring out endpoint roots in $X=e^{-4K}$, and applying Descartes' rule on dyadic subintervals of $(0,1)$, the implementation finds one root of the resulting polynomial for each order shown. The tabulated $q$ values at those roots are ordinary high-precision evaluations. These roots need not be bounds on $K_c$.

A second estimate models the leading drift by solving
$$
 q_j(K)=a+b j^{-w},\qquad j=n-3d,n-2d,n-d,n
$$
for $K,a,b,w$. The solver starts from the two-order root and $w=1$. Only solutions with $w>0$ and $0<a<1$ are reported. The solver can miss other branches. Taking $d=2$ keeps the parity fixed. Additional spacings are shown because these data have alternating corrections. A good fit to four equations in four unknowns supplies no independent evidence.

**Conditional cancellation of the leading drift.** To see what large-order input would suffice, take orders $j_i/n\to t_i>0$ with four distinct limits. Assume for some $w,p>0$, $bD\ne0$, uniformly for bounded $u$,
$$
 q_{j_i}(K_c+u n^{-w-p})=a+n^{-w}
 \left[b(j_i/n)^{-w}+D u(j_i/n)^p+o(1)\right].
$$
Assume continuity there. The two-order crossing then generally has a nonzero leading displacement on this scale. For the four-order equations parametrize the fitted curve as $a+n^{-w}(A+B(j_i/n)^{-W})$. Multiply residuals by $n^w$. The limiting equations have the root $(u,A,B,W)=(0,0,b,w)$ with nonsingular Jacobian. Its columns are nonzero multiples of $t^p,1,t^{-w},t^{-w}\log t$. Multiplying a putative linear relation by $t^w$ and writing $v=\log t$ gives a linear combination of two distinct positive-rate exponentials and an affine function. Four distinct zeros force two zeros of the second derivative by Rolle's theorem, impossible for a nonzero combination of those exponentials. Thus the limiting root persists under uniform perturbation on a sufficiently small ball, by local topological degree. There is a branch with $K-K_c=o(n^{-w-p})$ and fitted magnetic power $a+o(n^{-w})$.

This theorem does not establish the displayed expansion for the cubic lattice. It concerns separated fractions of the order. A fixed spacing as $n\to\infty$ would additionally require control of finite differences of the remainder. The experiment below neither uses nor proves a convergence theorem for fixed spacing.

## Comparisons using the same data

| Lattice | Last order | Two-order $K$ | Two-order $q$ | Four-order $K$, $d=2$ | Four-order $a$ |
|---|---:|---:|---:|---:|---:|
| cubic | 12 | 0.22262368 | 0.18311868 | — | — |
| cubic | 18 | 0.22223615 | 0.18762868 | 0.22167552 | 0.20482207 |
| cubic | 22 | 0.22211542 | 0.18938683 | 0.22167518 | 0.20511628 |
| cubic | 23 | 0.22209254 | 0.18975012 | 0.22167942 | 0.20476770 |
| cubic | 24 | 0.22207185 | 0.19008858 | 0.22167728 | 0.20495128 |
| cubic | 25 | 0.22205294 | 0.19040670 | 0.22167798 | 0.20488253 |
| square | 23 | 0.44072355 | 0.06648115 | — | — |
| square | 25 | 0.44073409 | 0.06645491 | — | — |

The cubic comparison value $0.221654626$ is a [Monte Carlo estimate](https://arxiv.org/abs/1806.03558). With the same 23 moments the earlier threshold crossing is $0.15719137$. At order 23 the four-order cubic fits with $d=2,3,4$ respectively give $0.22167942,0.22168042,0.22172784$. The shift under changing the spacing exceeds the error of the first estimate relative to the Monte Carlo value. The fitted correction at spacing two is $w=0.52505$. It is a drift parameter in coefficient order.

For a separate lattice with known exact answers, the square-lattice critical coupling is $\log(1+\sqrt2)/2=0.44068679\ldots$ and the [magnetic exponent is $1/15$](https://arxiv.org/abs/1205.6612). The two-order rule works well there, with visible parity dependence. At order 23, the same four-order solver gave a negative correction exponent on this lattice. Thus the correction does not work uniformly. In the table a dash at square order 25 indicates only the two-order calculation was requested there.

**Predicting the next omitted coefficient.** At each cutoff $n$ the fitted coupling is held fixed and the predicted $q_{n+1}$ is converted back to $c_{n+1}$ by the exact recurrence. At this same coupling, compare holding $q$ constant, extrapolating $\log(-c_j)$ by a cubic in $\log j$ at the last four consecutive orders, or applying the same cubic to $q_j$. The median relative errors for the eight cubic lattice cutoffs $15,\ldots,22$ were

| Rule | Median relative error |
|---|---:|
| Constant $q$ | $1.10\times10^{-3}$ |
| Cubic in $\log j$ for $\log(-c_j)$ | $7.96\times10^{-6}$ |
| Cubic in $\log j$ for $q_j$ | $7.87\times10^{-6}$ |
| Four-order fit, spacing two | $1.43\times10^{-6}$ |

The four-order result was better for all eight cutoffs at this spacing. At $n=18,d=4$ it was worse than both cubic extrapolations. These are retrospective truncations of one table, evaluated at the fitted coupling. They measure local predictability there, not error in the physical critical parameters. At the order-23 fitted coupling $K=0.22167941647158066$, the [prediction recorded before the higher orders](https://github.com/Eidolve/3D-Ising-model/blob/0e92a324997965a5fa139ae9a042d3a0d9c4b878/series/crossing.csv) was $c_{24}\approx-0.00210182015259$. The independent order-25 calculation gives $-0.00210182016610$ there. This is a relative error of $6.43\times10^{-9}$.

## Why accurate prediction does not locate the transition

Hold each candidate $K$ fixed. Use only $q_{19},q_{21},q_{23}$ to solve for $a,b,w$. Predict $c_{24}$ and $c_{25}$ recursively, using the predicted $c_{24}$ to form the next partial sum. The third row reproduces the original spacing-two fit, including its choice of $K$ using $q_{17}$. The other rows isolate the effect of varying $K$ and refitting the three drift parameters. Only the first prediction in the third row was recorded before the two new orders were computed. Run [forecast.py](../series/forecast.py) to reproduce this comparison.

| $K$ | $w$ | $a$ | Signed relative error at 24 | At 25 |
|---:|---:|---:|---:|---:|
| 0.221600000 | 0.34347 | 0.21297 | −1.06e−6 | −3.08e−6 |
| 0.221654626 | 0.46197 | 0.20689 | −3.71e−7 | −1.02e−6 |
| 0.22167941647 | 0.52505 | 0.20477 | −6.43e−9 | +6.66e−8 |
| 0.221750000 | 0.74902 | 0.20012 | +1.28e−6 | +3.89e−6 |

The fitted coupling gives smaller errors than the Monte Carlo reference for **both** new orders. Nearby changes in $K$ are largely absorbed by the fitted correction exponent, which changes from 0.34 to 0.75. These predictions reward local regularity of the sequence. They cannot distinguish this effective drift from a true asymptotic scaling law without control of the omitted terms.

## Reproduce

In the series directory run

~~~sh
python generate.py 25 2 square
python crossing.py
python forecast.py
~~~

For the square lattice the [cuboid algorithm](../series/README.md) fixes one transverse width to one, counts the two planar orientations of nonsquare rectangles, and replaces the six cubic weights by the four coefficients of $(1-x)^3$. The span, mirror and local inversion arguments restrict to two dimensions. A set of $m$ sites has at most $2m-\lceil2\sqrt m\rceil$ internal edges by counting occupied rows and columns. The cosine moments now use $X^{2j-k}$ instead of $X^{3j-k}$. [square25.csv](../series/square25.csv) contains the resulting 25 orders. The cubic calculation uses [order25.csv](../series/order25.csv).
