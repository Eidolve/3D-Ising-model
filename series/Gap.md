# The actual zero-field susceptibility at a polynomial crossing

The [crossing](../theory/Phase.md) $R_n(K_n)=n^{-1/2}$ gives $nR_n(K_n)=\sqrt n$ exactly. This does not by itself identify the physical zero-field susceptibility $\chi(K_n)$. In particular pointwise convergence of $nR_n(K)$ at fixed $K$ would not justify changing $K$ with $n$. Here are direct bounds for the infinite lattice using the exact integer coefficients through order 23.

| $n$ | $K_n$ (rounded) | $\sqrt n$ (rounded) | Enclosure of $\chi(K_n)$ |
|---:|---:|---:|---:|
| 6 | 0.10641255 | 2.44949 | [2.3382697721, 2.3382798130] |
| 12 | 0.13520282 | 3.46410 | [3.3711036990, 3.3760553254] |
| 18 | 0.14883851 | 4.24264 | [4.1806416500, 4.2395911480] |
| 24 | 0.15719137 | 4.89898 | [4.8500009838, 5.0946390005] |

At the first three crossings the actual susceptibility is strictly lower than $\sqrt n$. At $n=24$ the bounds certify agreement to within $4.0\%$ relative to $\sqrt{24}$, without determining the sign of the discrepancy. A crossing far below the transition has selected a moderate finite response. No critical exponent or numerical estimate of $K_c$ enters the calculation.

## A nonzero gap in the angle distribution

Here is a sufficient condition using the bounded-degree argument of [Peters and Regts, Theorem A](https://arxiv.org/pdf/1810.01699#page=2). We give the details to use only rational arithmetic in the application. Take $v=\tanh K\le w<1/5$. Choose $0<s\le1$ such that
$$
 u=\arctan s,\qquad \psi=\arctan(ws),\qquad \phi=u-5\psi>0 .
$$
Then the zero distribution in $t=\sin^2(\theta/2)$ is supported on $[a,1]$ with $a=\sin^2\phi$.

To see this, give each site a possibly different complex field $h_i$ with $|\operatorname{Im}h_i|<\phi$. Let $R_i$ denote the ratio of partition weights with that site fixed plus and fixed minus. Delete it and telescope the changes of neighbouring fields from $h_j-K$ to $h_j+K$, one neighbour at a time. This gives
$$
 R_i=e^{2h_i}\prod_{j\sim i}\frac{e^{2K}R_j'+1}{R_j'+e^{2K}},
$$
where the ratio at $j$ uses the smaller graph with the other neighbours at their current shifted fields and $h_j$ unchanged. All shifts are real.

Induct on the graph size to prove nonvanishing for maximum degree six and $|\arg R_i|<2u$ at vertices of degree at most five. Each $j$ in the product has lost one edge. The fractional linear map shown sends $|\arg R|\le 2u$ to $|\arg F(R)|\le 2\arctan(vs)$, with the maximum at modulus one. For $R=r e^{i\alpha}$ the angle of the ratio is the angle of
$$
 e^{2K}(r+r^{-1})+(e^{4K}+1)\cos\alpha+i(e^{4K}-1)\sin\alpha .
$$
At $r=1$ the tangent of the half angle is $v\tan(\alpha/2)$. Thus the product gives the required bound at degree five or below. At degree six, $|\arg R_i|<2(u+\psi)<\pi$, so $R_i\ne-1$. Both pinned weights are nonzero by induction on the smaller graph. This proves the claim, starting from the empty graph. For the homogeneous field the angle of $e^{-2h}$ excludes $|\theta|<2\phi$ from the finite-volume zeros, and the common closed support survives weak limits on cubic tori.

For rational $X=e^{-4K}$ use a lower rational approximation to $\sqrt X$ to upper-bound $v=(1-\sqrt X)/(1+\sqrt X)$ by $w$. Pick $s$ near the maximum of $\phi$ using $s^2=(1-5w)/(w(5-w))$ clipped at one and rounding $s$ down. The program checks positivity for the actual choice by computing $\tan(5\psi)$ and $\tan\phi$ rationally. Since $5\psi<1<\pi/2$, the sign of the tangent is unambiguous. This gives the exact rational $a=\tan^2\phi/(1+\tan^2\phi)$.

## Extremal inverse moments

Let $\mu$ be the distribution of $t$, with [known moments](../theory/Pressure.md) $m_0,\ldots,m_{2d-1}$. Its inverse first moment is $\chi$. Define $b_0=\chi$ and $b_j=m_{j-1}$ for $1\le j\le2d$. Integration of squares against $d\mu/t$ and $(t-a)(1-t)d\mu/t$ gives
$$
 [b_{i+j}]_{i,j=0}^{d}\succeq0,\qquad
 [(1+a)b_{i+j+1}-b_{i+j+2}-a b_{i+j}]_{i,j=0}^{d-1}\succeq0 .
$$
The unknown appears in a single diagonal entry in each matrix with coefficients $1$ and $-a$. Eliminating the indices other than zero by Schur complements therefore gives a lower bound and an upper bound respectively. For the tables the eliminated blocks are positive definite.

At a fixed $X$ these bounds are sharp among probability measures with the specified support constraint and moments. The $d$-node Gauss rule matches the moments and makes the first matrix singular, using the polynomial vanishing at all its nodes. The Lobatto rule with endpoints $a,1$ and $d-1$ interior nodes matches them and makes the second matrix singular, using the polynomial vanishing at the interior nodes. Thus further improvement needs more information about the Ising measure, a larger exclusion interval or higher moments.

## Computation

Run `python gap.py` in this directory with [phase.csv](phase.csv) and [order25.csv](order25.csv). Each rational root bracket from the crossing calculation is rounded out to a grid of spacing $10^{-9}$ in $X$. By Griffiths monotonicity of $\chi$ in $K$, use the larger $X$ for the lower bound and the smaller $X$ for the upper bound. Each rational endpoint has its own support bound. The bound computed at the smaller $X$ also holds throughout the interval by keeping the same $(w,s)$. The code scales the moments by a common denominator and uses fraction-free elimination. All final decimal susceptibility endpoints are rounded outward by rational arithmetic.

[gap.csv](gap.csv) compares using only the moments that defined each crossing with using all 23. For example, at $K_{18}$ the first 17 orders give $[4.1415121540,4.4066062204]$. The next six orders resolve the sign of $\chi(K_{18})-\sqrt{18}$. The exclusion argument requires $5\tanh K<1$ and gives no estimate at the critical point.

## Replacing the crossing observable

The two new moments narrow the $K_{24}$ interval to $[4.8634034278,5.0264381761]$ and give $[5.0657703724,5.3040361670]$ at $K_{26}=0.1593304119\ldots$. The table above retains just the first 23 moments for a comparison at equal information.

The same script evaluates two additional rational arguments using 23 moments. At $X=0.536625$ the upper bound on $\chi$ is $4.8989115772$, strictly below $\sqrt{24}$. At $X=0.532098$ its lower bound is $4.8990044442$, strictly above. Thus the unique solution to $\chi(K_*)=\sqrt{24}$ satisfies
$$
 -\tfrac14\log(0.536625)<K_*<-\tfrac14\log(0.532098).
$$
The interval is approximately $(0.1556139381,0.1577318991)$. The maximum possible upward shift from $K_{24}$ is less than $0.000541$. This tightens the [tree-bound estimate](../theory/Susceptibility.md) using exactly the same 23 moments.
