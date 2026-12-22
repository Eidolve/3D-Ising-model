# What two measured purities say about finite transfer rank

Fix a periodic $q\times q$ cross section and the symmetric transfer $T$ at zero field and $K=0.221654626$. For $0<\epsilon<1$ let $D_\epsilon$ be the smallest rank of a matrix approximating $T^s$ to relative Frobenius error at most $\epsilon$. The ordinary singular-value problem makes no restrictions on signs, tensor factorizations or efficiency of constructing the approximation. Write $B_s=Z(q,q,2s)/Z(q,q,s)^2$.

## A finite-dimensional inequality

Let $x_i$ be the decreasing singular values of $T^s/\|T^s\|_F$. As $T$ is positive definite, the two measured ratios give
$$
 W=\sum_i x_i=B_s^{-1/2},\qquad
 H=\left(\sum_i x_i^4\right)^{-1/2}=B_{2s}^{-1/2}.
$$
The squared residual at rank $d$ is $\sum_{i>d}x_i^2$. Cauchy–Schwarz on the retained modes gives $1-\epsilon^2\le\sqrt{D_\epsilon}/H$. A bound using both ratios on the other side is
$$
 \boxed{(1-\epsilon^2)^2H^2\le D_\epsilon\le
 \left\lceil\min\left\{\frac{W^2}{4\epsilon^2},
 3WH+\frac{(W-H)^2}{4\epsilon^2}\right\}\right\rceil .}
$$
To prove the upper bound suppose rank $d$ fails. Put $t=x_{d+1}>0$, $y_i=(x_i-t)_+$. For the first $d$ terms $x_i=t+y_i$, and for the rest $x_i\ge x_i^2/t$. Hence
$$
 W>dt+\epsilon^2/t+\sum_i y_i.
$$
Dropping $\sum_i y_i$ and applying the arithmetic-geometric mean inequality gives the first upper bound. For the second, Hölder gives
$$
 \sum_i y_i\ge
 H\left(\sum_i y_i^2\right)^{3/2}\ge H(1-2tW)_+^{3/2}\ge H(1-3tW).
$$
Here $\sum_i y_i^4\le H^{-2}$ and $y_i^2\ge x_i^2-2t x_i$. Thus for $d>3WH$ one must have $W-H>2\epsilon\sqrt{d-3WH}$. The second upper bound follows. This improvement uses the fourth moment to account for the mass above the truncation level.

## How much information is missing from the two ratios?

For arbitrary positive spectra both endpoints are asymptotically attainable at **the same pair** $(W,H)$, if $H\to\infty$, $W/H\to\infty$ and $0<\epsilon<1/\sqrt 2$ is fixed. In sufficiently large common dimension one spectrum has $D_\epsilon\sim (1-\epsilon^2)^2 H^2$ and another has $D_\epsilon\sim W^2/(4\epsilon^2)$. These examples concern the information in the moments alone. They need not be local Ising transfers.

To allow noninteger effective sizes $z\ge1$, form a probability vector $v(z)$ with $k=\lfloor z\rfloor$ entries $(1-t)/k$ and one entry $t$, where $0\le t\le1/(k+1)$ solves
$$
 (1-t)^2/k+t^2=1/z.
$$
This choice exists by monotonicity. With zero padding the vector is continuous through integer $z$. Its largest entry is at most $1/k$ and the sum of its square roots is asymptotic to $\sqrt z$.

Use two blocks for squared singular values,
$$
 p^0=((1-b)v(m),b v(n)),\qquad
 m=\frac{(1-b)^2}{H^{-2}-b^2/n}.
$$
This imposes $\sum_i(p^0_i)^2=H^{-2}$ exactly. For any fixed $0<b<1$, vary $n$ from $W^2/(2b)$ to $2W^2/b$. Then $m\sim (1-b)^2 H^2$ uniformly. The continuous sum $\sum_i\sqrt{p^0_i}$ ranges from below to above $W$, since the first block contributes $O(H)=o(W)$ and the second contributes $(1+o(1))\sqrt{bn}$. Any crossing has $n\sim W^2/b$.

With $b=\epsilon^2$ the first block suffices at rank $\lceil m\rceil$, attaining the lower bound asymptotically. With $b=2\epsilon^2$, even keeping the entire first block leaves at least $\epsilon^2$ to recover from the second. As each entry there has mass at most $b/\lfloor n\rfloor$, one needs at least $\lfloor n\rfloor/2\sim W^2/(4\epsilon^2)$ modes.

For strict positivity in a common dimension $N\ge 4W^2/\epsilon^2+2H^2$, pad to $N$ and use $p=(1-\tau)p^0+\tau\mathbf 1/N$, $\tau=N^{-2}$. In the formula for $m$ replace $H^{-2}$ by $(H^{-2}-(2\tau-\tau^2)/N)/(1-\tau)^2$. This preserves the target purity. The change in the sum of square roots from smoothing is at most $\sqrt{2N\tau}=o(1)$, so the same crossing argument imposes $W$ exactly. Use $b=\epsilon^2-\sqrt\tau$ in the first construction to absorb the extra mass outside the first block. In the second construction the uniform component supplies at most $\tau$ of the required mass. Both rank equivalents persist.

## Measured endpoints

[Paired estimates](Winding/rank.csv) use $s=8$, $\epsilon=0.1$ for the following rows. Logs are natural and upper endpoints are shown before integer rounding. Parentheses denote one sampling standard error in the last digits.

| $q$ | $-\log B_s$ | $-\log B_{2s}$ | Log lower | Log upper from $W$ | Log upper from $W,H$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.45290(100) | 0.15048(96) | 0.13038(96) | 3.67177(100) | 1.57501(184) |
| 16 | 1.11040(195) | 0.45139(251) | 0.43128(251) | 4.32928(195) | 2.52818(391) |
| 32 | 4.1704(138) | 1.09573(407) | 1.07563(407) | 7.3893(138) | 6.9463(174) |
| 64 | 17.172(57) | 4.109(34) | 4.089(34) | 20.391(57) | 20.389(57) |
| 128 | 68.907(229) | 16.950(147) | 16.930(147) | 72.126(229) | 72.126(229) |

At $q=8$ the estimated continuous upper endpoint decreases from 39.32 to 4.83. At $q=128$, $H/W$ is about $5.2\times10^{-12}$ and the refinement has negligible effect. The estimated ratios there are $B_s=(1.186\pm0.275)\times10^{-30}$ and $B_{2s}=(4.353\pm0.644)\times10^{-8}$. The corresponding continuous endpoints are about $2.25\times10^7$ and $2.11\times10^{31}$, with log separation $55.196\pm0.314$. These are estimates of the endpoints of an exact inequality. They leave substantial uncertainty about the rank even with perfect ratio measurements. The inequality uses no scaling limit or assumption of criticality.

## Reproduction

[rank.py](Winding/rank.py) applies the [lateral recurrence](Winding/README.md) starting at direct observations for $q/s\le2$. Each ratio is rebuilt at its own thickness, retaining all shared observations when deleting the same chain index across every geometry. Both log-width errors include this dependence. Uncertainties from the 24-chain jackknife exclude initialization and nonlinear estimation bias.

The extra [three boxes](Winding/rank_counts.csv) supply $C(32,32)$ and $C(64,32)$ together with the earlier data. The additional runs discarded 192 paired sweeps per chain, retained 28,320 paired sweeps in total, and processed 11,840,520,192 single-copy sites including burn-in in about 75 seconds on eight threads. From the Winding directory run `python rank.py` to reproduce the table. With the winding executable present, `OMP_NUM_THREADS=8 python rank.py --simulate` regenerates the extra counts first.
