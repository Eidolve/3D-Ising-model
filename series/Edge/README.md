# The cubic Lee–Yang edge from walk geometry and bulk moments

Write $v=\tanh K$ here and let $\alpha$ be the first positive imaginary-field singularity of the bulk pressure, in units of the dimensionless field $h$. For the simple cubic ferromagnet the following intervals bound **$\tan\alpha$**. The left endpoint uses paths excluding cycles through length 14. The right endpoint uses the first 25 exact angular moments.

| $v$ | Lower | Upper | $\chi$ enclosure |
|---:|---:|---:|---:|
| .025 | 1.234995785666 | 1.251639581692 | [1.171416250, 1.171416251] |
| .100 | .316621215932 | .338568277111 | [2.189442936, 2.189443325] |
| .150 | .111845509438 | .149708177291 | [4.355773247, 4.377188659] |
| .200 | .007771953881 | .074702579195 | [12.445230250, 28.315120294] |
| .210 | .000218074099 | .069544646369 | See [response.csv](response.csv) |
| .211030 | .000000010964 | .069129429586 | See [response.csv](response.csv) |

The lower bound alone applies to every finite free subgraph, with arbitrary real field shifts. It is monotone as a guaranteed bound in the following sense. A witness at $v_0$ works unchanged for $0\le v\le v_0$. The last line gives a positive strip up to $K=\operatorname{atanh}(.211030)$. Its width near that endpoint is too small to resolve a critical exponent.

The [uniform high-temperature limit](Matching.md) uses this same walk graph and the hard-dimer coefficients. For singular behaviour at fixed coupling, see [EdgeResponse](../../theory/EdgeResponse.md).

## Lower edge via the geometry of a deleted path

Let $R_i$ be the ratio of partition sums pinned at $+$ and $-$ at site $i$. As in the [degree bound](../Gap.md), deleting $i$ and telescoping the neighbor fields between their two shifted values gives
$$
R_i=e^{2h_i}\prod_{j\sim i} F(R_j'),\qquad
F(z)=\frac{e^{2K}z+1}{z+e^{2K}}.
$$
Each primed ratio uses the smaller graph, with the other neighbors shifted by real $\pm K$. The bound $|\arg z|\le 2u<\pi$ implies $|\arg F(z)|\le 2f(u)$ where $f(u)=\arctan(v\tan u)$. For fixed phase the maximum occurs at $|z|=1$, since the argument is that of
$$
e^{2K}(|z|+|z|^{-1})+(e^{4K}+1)\cos(\arg z)+i(e^{4K}-1)\sin(\arg z).
$$

Every path in the recursion is self-avoiding. To retain the geometry at bounded cost, forbid repeats at separation at most $m$, an even integer. For each walk store its longest suffix $w$ with
$$
|w|+\|\operatorname{displacement}(w)\|_1\le m.
$$
This score cannot decrease upon extension at either end. Once a suffix exceeds the budget it can never return to its beginning within $m$ steps counted from that beginning. Thus appending a direction, rejecting zero-displacement suffixes within budget and trimming by the score implements exactly this finite-memory rule. Identify states under signed permutations of the axes and keep directions with multiplicity. This use of finite-memory walks is related to [Pönitz and Tittmann](https://doi.org/10.37236/1499). The nonempty states have at most five outgoing directions. The empty state $\varnothing$ has six.

Assign $0<u_w<\pi/2$ to nonempty states and demand
$$
\phi+\sum_{w\to w'} f(u_{w'})\le u_w,\qquad
\phi+\sum_{\varnothing\to w'} f(u_{w'})<\pi/2.
$$
These inequalities imply nonvanishing whenever $|\operatorname{Im}h_i|<\phi$. Induct on the number of remaining sites, simultaneously for nonvanishing and the ratio bound $|\arg R_i|<2u_w$ with any nonempty history ending at $i$ whose earlier vertices are absent. Pinned sums and intermediate denominators are nonzero by the smaller-graph induction. Every actual child is an allowed direction and has the extended history, so the inequalities bound the phase of the product, even if some allowed directions are absent. The empty history yields $R_i\ne-1$, proving nonvanishing. The empty graph starts the induction.

Free boxes have the same bulk angular law as periodic boxes by local stabilization away from the boundary. Their common exclusion interval therefore survives the limit. Equivalently one can use the finite-volume characterization in [Jiang and Newman](https://arxiv.org/abs/2210.03602). The $m=2$ case recovers the degree-six construction of [Peters and Regts](https://arxiv.org/abs/1810.01699).

**A limitation of the argument.** Let $A$ count the nonempty transitions. Since $f(u)\ge vu$, positive $\phi$ requires $v\rho(A)<1$ by the weighted maximum norm with weights $u_w$. Conversely when this holds, $u=\varepsilon(I-vA)^{-1}\mathbf1$ works for $\phi=\varepsilon/2$ and sufficiently small $\varepsilon>0$ by Taylor expansion. In particular every such automaton has $\rho(A)\ge\mu_{\rm SAW}$, the cubic connective constant, because it contains every genuine self-avoiding walk. Even unbounded cycle memory cannot pass $1/\mu_{\rm SAW}$ using this sum of absolute phase bounds. The proof chooses $|R|=1$ independently for each child and loses the information in the real field shifts.

## Upper edge and sharp inverse-moment bounds

Let $t=\sin^2(\theta/2)$ for a Lee–Yang zero $e^{i\theta}$ in $e^{-2h}$. The [pressure formula](../../theory/Pressure.md) gives $M_k=\int t^k\,d\mu$ from [order25.csv](../order25.csv) using $c_j=\sum_l C_{jl}[(1-v)/(1+v)]^{2(3j-l)}$. If $a_*=\inf\operatorname{supp}\mu>0$, the Taylor series of $\int (t-y)^{-1}\,d\mu$ has nonnegative coefficients and radius $a_*$ by the root test. It has a singularity at $y=a_*$ by Pringsheim's theorem. The substitution $y=-\sinh^2 h$ gives $\alpha=\arcsin\sqrt{a_*}$ when $a_*<1$. The field derivative prefactor is nonzero at that point. Thus a strip of half-width $\phi$ implies $a_*\ge a=\sin^2\phi$.

For $n=5,9,13$ take $H_r=(M_{i+j+r})_{0\le i,j<n}$. Integration against squared polynomials gives
$$
\tan^2\alpha\le \min_{q\ne0}
\frac{q^\top H_1 q}{q^\top(H_0-H_1)q}.
$$
Equality among laws matching the same $2n-1$ degrees is attained by the $n$-node Gauss rule. The minimizing polynomial vanishes on all nodes except the smallest. In contrast, any left support endpoint strictly below $a_*$ is compatible with these moments using the Lobatto rule with that endpoint and 1. These alternative measures need not be physical Ising laws.

For $p$ the dimensionless pressure, differentiate at zero to obtain
$$
\chi=p''(0)=\int t^{-1}d\mu,\qquad
-\tfrac12\chi_4=-\tfrac12p^{(4)}(0)=\int (3t^{-2}-2t^{-1})d\mu .
$$
Both integrands have positive derivative of order 26 on $[a,1]$. Hermite interpolation gives simultaneous lower bounds from the 13-node Gauss rule and upper bounds from the Lobatto rule with endpoints $a,1$ and 12 interior nodes. The remainder has a square factor in the former and an additional $(t-a)(t-1)$ in the latter. The positive rules are exact through degree 25, so these are joint extrema for the given information. To compute them rationally use the polynomial $Q$ vanishing at the quadrature nodes. In the Gauss case it is orthogonal of degree 13. In the Lobatto case it is $(t-a)(t-1)$ times the degree-12 orthogonal polynomial for $(t-a)(1-t)d\mu$. The identities $\int Q(t)t^{-j}\,d\mu_{\rm rule}=0$ for $j=1,2$ determine the two inverse moments successively.

## Recovering the root response that the support bound discards

The root row actually bounds $u_0=\phi+6 f(u_1)<\pi/2$, where state 1 is a single step. At homogeneous $h=i y$, $0<y<\phi$, spin reversal and conjugation give $|R_i|=1$. The magnetization $(R_i-1)/(R_i+1)$ has modulus at most $\tan u_0$. Apply the finite-volume pressure identity and take the bulk limit at fixed $y$, then increase $y$ to $\phi$. By monotone convergence,
$$
\int\frac{d\mu(t)}{t-a}\le R=\frac{\tan u_0}{\sin\phi\cos\phi},\qquad a=\sin^2\phi.
$$
This excludes an atom at $a$ and limits mass immediately above it. In particular the Lobatto measure saturating the earlier upper bound cannot generally saturate this constraint.

Encode the inequality by $d\nu=d\mu/(t-a)+(R-\int d\mu/(t-a))\,d\delta_a$. Then $\nu_0=R$ and $\nu_{j+1}=M_j+a\nu_j$ through degree 26. For $P(0)=Q(0)=1$, $Q'(0)=-(3+2a)/(6a)$, use
$$
\chi\le\int\frac{t-a+a(1-t)P^2}{t}\,d\nu,\qquad
-\tfrac12\chi_4\le\int\frac{(3-2t)(t-a)+3a Q^2}{t^2}\,d\nu.
$$
The numerators vanish to the required orders at 0. The resulting polynomials have degree at most 26 for $\deg P\le13,\deg Q\le14$. The bounds follow by the nonnegative square terms. Minimizing the right sides gives orthogonality against degrees 0 through 12 for $P$ under $(1-t)d\nu$ and $Q$ under $d\nu$. This follows by varying $P$ by $t B$ and $Q$ by $t^2 B$ for all $\deg B\le12$. [response.py](response.py) evaluates both by rational arithmetic. At $v=.200$ the upper bound on $-\chi_4/2$ falls from $13703387.523382079$ to $344459.921528673$. At $v=.100$ the support-only fourth-derivative bound is tighter, so keep the smaller upper bound.

A separate estimate uses the same walks at infinitesimal field. For positive integer weights $z$ on nonempty states let $d=\min_i(z_i-v(Az)_i)>0$. For any $\delta>0$, $u_i=(1+\delta)y z_i/d$ satisfies the sector inequalities with input $y$ for all sufficiently small $y>0$, by $f(u)=vu+O(u^3)$. Pass first to the bulk, then send $y\downarrow0$ and $\delta\downarrow0$ in the root bound. This gives
$$
\chi\le1+6v z_1/d .
$$
[edge.cpp](edge.cpp) constructs the integer weights by normalizing the proposed linear recurrence at state 1 and verifies the minimum residual over every state. [response.csv](response.csv) gives the resulting susceptibility upper bound, the value of $R$, and both polynomial upper bounds, rounded upward. For example at $v=.210$ the linear estimate gives $\chi\le316.147882718$, substantially below the support-only bound. Neither this estimate nor the extra resolvent inequality assumes that the angular measure outside the gap has a density.

## Computation

Run `sh run.sh` here with g++ supporting unsigned 128-bit integers, Python 3 and mpmath. [edge.cpp](edge.cpp) proposes sectors by floating-point iteration, fixing a reference angle and solving for a common field. Only integer inequalities determine acceptance. With $S=10^{12}$, each trial specifies $H=S\tan\phi$ and $A_w=S\tan u_w$ as integers. For each row start $z=H$. For each child set $b=\lceil v A_{w'}\rceil$, require $zb<S^2$ and update
$$
z\leftarrow\left\lceil \frac{(z+b)S^2}{S^2-zb}\right\rceil .
$$
This rounds the tangent addition formula upward and keeps the sum below $\pi/2$. Require $z\le A_w$ for a nonempty row. The limits $z\le100S$ and $b\le10S$ keep even the rounded numerator below $2^{128}$. [sectors.csv](sectors.csv) lists successful rows as cycle cutoff, state count, $10^6v$, $H$, $A_1$, and $10^9$ times the linear susceptibility upper bound (rounded up). The cutoff-14 graph has 759774 states including the empty state.

[support.py](support.py) encloses each extremal upper tangent between adjacent multiples of $1/S$ by exact signs of the leading principal minors of $S^2H_1-y^2(H_0-H_1)$ at consecutive integers $y$. The eigenvalue approximation only proposes these integers. In [edge.csv](edge.csv) the first two columns give $10^6v$ and a display value of $K$. All remaining columns are scaled by $S$, first four lower bounds and then three upper bounds. A zero lower bound indicates no positive result reported at that cutoff. [inverse.py](inverse.py) uses exact rational elimination and rounds outward at $10^{-9}$ in [inverse.csv](inverse.csv).
