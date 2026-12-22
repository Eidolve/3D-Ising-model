# Locating the transition with positive polynomials of the high-field coefficients

Can fixed lattice coefficients be used to distinguish a divergent zero-field response from spontaneous order? A weighted sum of them has both limits. The construction below uses known properties of the transition. It does not supply an exact evaluation of the critical coupling or the magnetic exponent.

The [two-scale calculation](Intrinsic.md) uses the distance between two subcritical roots to recover thermal laws. A separate [effective interval](Envelope.md) controls the change of coupling in magnetic measurements, with an explicit but large constant. The [finite-order counterexample](Dilation.md) shows why a short table cannot replace a uniform bound.

## A polynomial sequence

Let $X=e^{-4K}$ and let $c_j(K)$ be the cosine moments of the thermodynamic Lee–Yang angle measure in [Pressure.md](Pressure.md). In terms of the [integer coefficients](../series/order25.csv), $c_j=\sum_l C_{jl}X^{3j-l}$. Define
$$
 R_n(K)=1+2\sum_{j=1}^{n-1}(1-j/n)^2c_j(K),\qquad P_n(X)=n^2R_n(K).
$$
Thus $P_n$ has integer coefficients and degree at most $3(n-1)$. All statements at general $n$ refer to the infinite sequence of stabilized lattice coefficients, available in principle by the finite deletion recurrence. The computed table stops at $n=26$.

For the simple cubic ferromagnet, write $m_+(K)=\lim_{h\downarrow0}m(K,h)$, and where this vanishes write $\chi(K)=\lim_{h\downarrow0}m(K,h)/h$ in the extended reals. Then

| Regime | Behaviour of the same polynomials |
|---|---|
| $K<K_c$ | $nR_n\to\chi(K)<\infty$ |
| $K=K_c$ | $R_n\to0$ and $nR_n\to\infty$ |
| $K>K_c$ | $R_n\to m_+(K)>0$ |

In particular $K_c$ is the unique coupling with the middle behaviour. For each $n\ge2$ take **any** root $X_n\in(0,1)$ of
$$
 P_n(X_n)^2=n^3 .
$$
Such roots exist and $-\tfrac14\log X_n\to K_c$. This convergence does not assume an exponent or uniqueness of a root at finite $n$. More generally the same conclusion holds for $R_n=n^{-s}$ for any fixed $0<s<1$. Choosing $s=1/2$ gives the integer polynomial equation above.

At the true critical point the following limits are equivalent, with the same value whenever either exists:
$$
 \boxed{\displaystyle
 \lim_{h\downarrow0}\frac{\log m(K_c,h)}{\log h}
 =\lim_{n\to\infty}\frac{-\log R_n(K_c)}{\log n}.}
$$
This is a linear combination of the high-field data before taking the logarithm. In contrast to Gaussian quadrature it requires no moment matrix or root calculation to evaluate $R_n$ at a specified $K$.

## 1. Positivity and the magnetic scale

For an angle $\theta$ let $t=\sin^2(\theta/2)$ and
$$
 b_k(\theta)=|1+e^{i\theta}+\cdots+e^{i(k-1)\theta}|^2,
 \qquad B_n=\int \sum_{k=1}^n b_k(\theta)\,d\nu_K(\theta),
$$
where $\nu_K$ is the angle law, $B_0=0$. Expanding the squares gives $P_n=B_n+B_{n-1}$ since $2\sum_{k=j+1}^n(k-j)-(n-j)=(n-j)^2$. In particular $R_n>0$, even though the input coefficients need not be positive.

The kernel of $R_n$ is
$$
 H_n(\theta)=\frac{2\sum_{k=1}^n b_k(\theta)-b_n(\theta)}{n^2}
 =\frac{1-\sin(n\theta)\cot(\theta/2)/(2n)}{nt}.
$$
At $t=0$ use its continuous extension. Uniformly in $n,\theta$,
$$
 H_n(\theta)\asymp\frac{n}{1+n^2t}.
$$
If $n\sqrt t\ge1$ the subtracted term has absolute value at most $1/2$. Otherwise take $|\theta|\le\pi$ and $u=|\theta|/2\le\arcsin(1/n)$. For $1\le k\le n$, $ku\le\pi/2$ and $4k^2/\pi^2\le b_k\le k^2$ by the sine bounds. Summing gives the other case.

By the Lee–Yang formula in [Pressure.md](Pressure.md) the kernel of $m(K,1/n)$ is $\sinh(1/n)\cosh(1/n)/(t+\sinh^2(1/n))$, comparable to the same function. Hence
$$
 R_n(K)\asymp m(K,1/n)
 \tag{1}
$$
with absolute constants independent of $K$. Taking logarithms proves the claimed equality of exponents along $h=1/n$. Monotonicity of magnetization in $h$ fills the gaps between successive terms of this sequence, proving both directions.

## 2. Exact limits and normalization

For $t>0$, $n H_n\to1/t$ and $0\le n H_n\le 2/t$ by $|\sin(n\theta)|\le n|\sin\theta|$. At $t=0$ the limit is infinite. Dominated convergence in the integrable case and Fatou's lemma otherwise show
$$
 \lim_{n\to\infty} n R_n(K)=\int t^{-1}\,d\nu_K=\lim_{h\downarrow0}\frac{m(K,h)}h.
$$
The final equality follows by monotone convergence of $1/(t+\sinh^2 h)$ and $\sinh h\cosh h/h\to1$.

For the stronger limit in the ordered phase, the same geometric sum gives for $z=e^{-2h}$,
$$
 \sum_{k\ge1}(B_k-B_{k-1})z^k
 =\frac{z}{(1-z)^2}\left(1+2\sum_{j\ge1}c_jz^j\right)
 =\frac{z}{(1-z)^2}m(K,h).
$$
The coefficients on the left are nonnegative. If $m_+>0$, Karamata's Tauberian theorem [1] at $z=e^{-s}$ gives $B_n\sim m_+ n^2/2$. Thus $R_n\to m_+$. When $m_+=0$ the same limit follows already from (1). More generally, for $0\le\alpha\le1$, $C>0$ and slowly varying $\ell$, the theorem gives
$$
 m(K,h)\sim C h^\alpha\ell(1/h)
 \quad\Longrightarrow\quad
 R_n(K)\sim\frac{2^{1-\alpha}C}{\Gamma(3-\alpha)}n^{-\alpha}\ell(n).
$$

For clarity the equilibrium inputs are as follows. The susceptibility below $K_c$ is finite and the critical sum of two-point functions is infinite by [2, Theorem 2.1 and Proposition 2.2]. The spontaneous magnetization vanishes at $K_c$ by [3], so the plus and free zero-field states agree there and below by monotone coupling. For a finite free box the slope at zero of the central spin mean is its sum of pair correlations, and GHS bounds the positive-field secant by that slope. Field and coupling monotonicity bound the finite-box mean from above by the infinite-volume mean. Taking increasing boxes for the upper bound, and taking the field down to zero first in any fixed box for the lower bound, identifies the limiting infinite-volume secant with the full correlation sum, including when it diverges. These facts give the three regimes in the table.

## 3. Why every crossing approaches the same point

At $K=0$ the distribution of zero angles is concentrated at $\pi$ (all zeros of the partition polynomial coincide there), so $R_n=1/n$. As $K\to\infty$ each fixed $c_j\to0$, hence $R_n\to1$ at fixed $n$. Continuity gives a crossing. For every $K_-<K_c<K_+$, Griffiths monotonicity in $K$, GHS, and (1) imply
$$
 \sup_{0\le K\le K_-} R_n(K)\le C\chi(K_-)/n,
 \qquad
 \inf_{K\ge K_+} R_n(K)\ge c m_+(K_+)>0 .
$$
For large $n$ every crossing with $n^{-s}$ therefore lies in $(K_-,K_+)$. The argument needs no monotonicity of the polynomials. A sequence converging to $K_c$ without a computable two-sided rate is not a finite-size enclosure of $K_c$.

## 4. A finite lower bound from each crossing

One direction can be made effective. For $x=n^2t$ we have the explicit kernel bound
$$
 H_n(\theta)\ge \frac{2n}{3(1+x)}.
$$
Indeed $1-\cos(j\theta)\le 2j^2t$ gives $b_k\ge k^2-(k^4-k^2)t/3$ by expanding the square. In $2\sum_{k=1}^n b_k-b_n$ all weights are positive. Summing the power polynomials gives
$$
 H_n\ge \frac{2n^2+1}{3n}-\frac{2(n^4-1)t}{15n}
 \ge n(2/3-2x/15).
$$
This suffices when $0\le x\le4$. For $x\ge4$ the trigonometric formula gives $H_n\ge 3n/(4x)$.

At $h=\operatorname{arsinh}(1/n)$ the magnetic kernel is $n\sqrt{1+n^{-2}}/(1+x)$. Therefore
$$
 m_+(K)\le\tfrac32\sqrt{1+n^{-2}}\ R_n(K).
$$
The mean-field lower bound of [2, Theorem 2.1] is $m_+(K)^2\ge 1-(K_c/K)^2$ when $K>K_c$. Combining, every crossing $K_n$ at $s=1/2$ obeys
$$
 \boxed{\displaystyle K_c\ \ge\ L_n=K_n\sqrt{\max\{0,1-\tfrac9{4n}(1+n^{-2})\}}.}
$$
The inequality is automatic if $K_n\le K_c$. Since $K_n\to K_c$, the running maxima of $L_n$ converge to $K_c$ from below. A lower bound can be rounded using the upper endpoint of the bracket in $X$. The finite estimates here are weak. For example, summing the paths of a high-temperature expansion gives the elementary $K_c\ge\operatorname{arctanh}(1/5)$, already better than $L_{24}$. Indeed the sum of two-point correlations on a free box is bounded by the sum of self-avoiding path weights using the path extraction in the high-temperature expansion. There are at most $6\cdot 5^{j-1}$ paths of length $j$. Finite susceptibility for $\tanh K<1/5$ follows, excluding spontaneous magnetization there by GHS. The convergent sequence does not establish a new numerical record.

## 5. What order 25 resolves

[phase.py](../series/phase.py) computes the polynomial sums directly from the table. For each $2\le n\le26$ it counts roots of $P_n^2-n^3$ in $(0,1)$ using Descartes' rule after mapping $X=y/(1+y)$ and subdividing dyadically until each interval has zero or one variation. Splitting roots are counted separately. The same procedure applied to $P_n'$ finds no interior roots for those orders. There is exactly one crossing at each computed order. The [data](../series/phase.csv) include integer numerators and a common denominator for the two endpoints of each bracket in $X$. The conversion to $K$ and the samples are numerical.

| $n$ | Crossing $K_n$ | $R_n$ at fixed $K=0.221654626$ |
|---:|---:|---:|
| 3 | 0.069993804 | 0.929591034 |
| 6 | 0.106412553 | 0.854018856 |
| 12 | 0.135202818 | 0.770239732 |
| 24 | 0.157191367 | 0.686236381 |
| 26 | 0.159330412 | 0.676745769 |

The printed lower bounds use decimal approximations of the formula in Section 4. The displacement of the order-23 crossing from the Monte Carlo estimate is about $0.0645$. For $1/3<s<1$ the [susceptibility bound](Susceptibility.md) now shows that every root lies on the high-temperature side for large enough $n$ and identifies the moving response it targets. For $n=24$, [support and moment bounds](../series/Gap.md) place the true susceptibility between $4.8500$ and $5.0947$. The [finite graph counterexample](Monotonicity.md) limits arguments based on ferromagnetic monotonicity. A [weighted moment ratio](Weighted.md) instead characterizes regular variation at fixed coupling.

## References

1. [Karamata's Tauberian theorem, Theorem 2.8](https://users.cms.caltech.edu/~adamw/papers/book-2020-03.pdf#page=52), applied to the Laplace–Stieltjes transform of $B_{\lfloor x\rfloor}$.
2. H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://arxiv.org/abs/1502.03050).
3. M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random Currents and Continuity of Ising Model's Spontaneous Magnetization](https://arxiv.org/abs/1311.1937).
