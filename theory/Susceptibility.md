# Why the square-root crossing misses the critical window

Use the infinite-volume, nearest-neighbour, uniform, ferromagnetic model on the simple cubic lattice. Let $R_n$ be the polynomial in [Phase.md](Phase.md), $\chi=\sum_x\langle\sigma_0\sigma_x\rangle$ at $K<K_c$, and $m(K,h)=\partial_h p(K,h)$ for positive field. All susceptibilities here refer to the dimensionless field $h$.

**Result.** For any fixed $1/3<s<1$, every solution of $R_n(K_n)=n^{-s}$ is eventually on the high-temperature side and
$$
 \chi(K_n)=n^{1-s}\bigl[1+O(n^{(1-3s)/2})\bigr],\qquad
 K_c-K_n\ \ge\ \frac{1-o(1)}{6 n^{1-s}}.
 \tag{1}
$$
If $\chi(K)=(K_c-K)^{-\gamma+o(1)}$ for some $0<\gamma<\infty$, then $K_c-K_n=n^{-(1-s)/\gamma+o(1)}$. The two statements in (1) do not require an exponent or scaling ansatz. At $s=1/2$ the construction selects a susceptibility close to $\sqrt n$, which accounts for the slow convergence.

**Order 23.** At the computed crossing $K_{24}=0.1571913665\ldots$, the infinite-volume susceptibility satisfies
$$
 4.850000 <\chi(K_{24})<5.219610.
$$
Replace the entire finite-order estimate $24 R_{24}$ with the true susceptibility and solve $\chi(K_*)=\sqrt{24}$ instead. Then
$$
 -\frac14\log(0.5391)< K_*<-\frac14\log(0.532)
 \quad\text{or approximately}\quad
 0.15446355<K_*<0.15777795.
$$
This replacement can increase the crossing by less than $0.000587$. For comparison, the gap to the [Monte Carlo estimate](https://arxiv.org/abs/1806.03558) is about $0.06446$. Even the path bound $K_c\ge\operatorname{arctanh}(1/5)>0.2027$ suffices to demonstrate the discrepancy without simulation. The control experiment isolates the bias from targeting such a small susceptibility. A more accurate evaluation of that same target cannot remove it.

## 1. A second inverse moment controls the error

Write $I_j=\int t^{-j}\,d\mu_K(t)$ using $t=\sin^2(\theta/2)$ as in [Pressure.md](Pressure.md). At $K<K_c$,
$$
 I_1=\chi,\qquad I_2\le\frac{\chi^4+2\chi}{3}.
 \tag{2}
$$
For the second assertion take a finite free box $\Lambda$ and its normalized zero measure. Expanding the log kernel at field zero gives
$$
 \partial_h^4 p_\Lambda(K,0)=4I_{1,\Lambda}-6I_{2,\Lambda}.
$$
The classical tree diagram inequality [1] bounds the absolute connected four-spin function at $x_1,\dots,x_4$ by $2\sum_u\prod_i G_\Lambda(x_i,u)$. This holds in finite volume by the same random-current switching and union bound. If two arguments coincide, the cumulant equals minus twice the product of the two correlations to the repeated site, covered by that site's term. Summing and dividing by $|\Lambda|$ gives $\lvert\partial_h^4p_\Lambda\rvert\le 2\chi^4$, since every finite free correlation sum is bounded by its infinite-volume counterpart. Also $I_{1,\Lambda}\le\chi$. The free-box measures converge weakly to the same law as the periodic measures. Indeed every fixed coefficient in the normalized log partition polynomial is a sum of local contributions of fixed radius, and only a vanishing fraction meet the boundary. Truncate $t^{-2}$ from above and then increase the truncation level to obtain (2).

By the explicit kernel in [Phase.md](Phase.md) and Cauchy–Schwarz,
$$
 \left|nR_n-\chi\right|
 \le\frac1{2n}\int t^{-3/2}d\mu_K
 \le\frac{\chi}{2n}\sqrt{\frac{\chi^3+2}{3}}.
 \tag{3}
$$
A preliminary upper bound on $\chi$ is essential. A very large $\chi$ would make (3) vacuous.

## 2. Excluding the large-susceptibility branch

For $x=\sinh^2h$ define
$$
 J(K,x)=\frac{m(K,h)}{\sinh h\cosh h}=\int\frac{d\mu_K}{t+x}.
$$
This is increasing in $K$ by Griffiths' inequality at positive field. Under $t^{-1}d\mu_K/\chi$, Jensen's inequality applied to $v\mapsto(1+xv)^{-1}$ and (2) give
$$
 J(K,x)\ge\frac{\chi}{1+x(\chi^3+2)/3}\qquad(K<K_c).
$$
The explicit positive kernel bound in Section 4 of [Phase.md](Phase.md) yields $nR_n(K)\ge (2/3)J(K,n^{-2})$ for all $K$.

Put $Y=n^{1-s}$. Take $K_0<K_c$ with $\chi(K_0)=2Y$. Existence follows from continuity and divergence of the subcritical susceptibility [2]. For clarity, continuity on compact subcritical intervals follows from the derivative bound below. Divergence as $K\uparrow K_c$ follows by comparison with each fixed finite free box and the divergent critical free sum by [2,3]. If $K_n\ge K_0$ then
$$
 Y=n R_n(K_n)\ge \frac{4Y/3}{1+((2Y)^3+2)/(3n^2)}>Y
$$
for all sufficiently large $n$ because $s>1/3$. Hence $\chi(K_n)<2Y$ and (3) gives the first statement of (1). This step needs no monotonicity of $R_n$ in $K$.

For finite free boxes differentiate the sum of correlations from the origin with respect to $K$. For a bond $uv$, the derivative contribution at $x$ is the covariance of $\sigma_0\sigma_x$ with $\sigma_u\sigma_v$. The four-point Lebowitz inequality bounds it by $G(0,u)G(x,v)+G(0,v)G(x,u)$. Summing over $x$ and bonds gives a derivative between zero and $6\chi(K)^2$. Integrating over a compact subcritical interval and increasing the volume proves local Lipschitz continuity and $\chi'\le6\chi^2$ almost everywhere. Strict increase follows already from the derivative contribution $1-G(0,x)^2$ of a nearest-neighbour bond $0x$ to its own correlation, bounded below on compact intervals by finite energy. Integration of the reciprocal to $K_c$ gives
$$
 K_c-K\ge 1/(6\chi(K)).
$$
This proves (1) and yields the conditional drift exponent by taking logarithms.

## 3. Inverse bounds using 23 integer coefficient polynomials

For each of the rational $X=e^{-4K}$ used below, $X>169/324$, so $\tanh K<5/31$ and the elementary path estimate gives
$$
 1\le\chi\le1+\frac{6\tanh K}{1-5\tanh K}<6.
$$
The estimate follows by extracting one self-avoiding path from the two-source high-temperature expansion in a free box and summing at most $6\cdot5^{j-1}$ paths of length $j$. The remaining even subgraphs have weight at most the denominator.

Set $C_i=\cos(i\theta)$ for $0\le i\le11$. With $c_i=\mathbb E C_i$, let $G_{ij}=\mathbb E C_i C_j$ and $H_{ij}=\mathbb E t C_i C_j$. The cosine product identity evaluates both matrices from $c_0,\ldots,c_{23}$. In particular $\mathbb E(C_i/t)=\chi-2b_i$ with $b_i=i+2\sum_{j=1}^{i-1}(i-j)c_j$, since $(1-C_i)/t=2|\sum_{k=0}^{i-1} e^{ik\theta}|^2$.

For any real vectors $u,v$ of length 12, expand the two nonnegative integrals of $t(1/t-u\cdot C)^2$ and $(1/t-v\cdot C)^2$. We obtain
$$
 \begin{aligned}
 \chi&\ge 2u\cdot c-u^\mathsf{T} H u,\\
 0&\ge f_v(\chi)=2v\cdot(\chi\mathbf 1-2b)-v^\mathsf{T}Gv-(\chi^4+2\chi)/3 .
 \end{aligned}
$$
The second inequality also uses (2). To prove $\chi<U$ it suffices to make $f_v(U)>0$ and $f_v(6)>0$, since $f_v$ is concave. The [program](../series/susceptibility.py) proposes rational vectors by approximately solving $Hu=c$ and $Gv=U\mathbf1-2b$. It evaluates the displayed inequalities and both endpoint signs by exact rational arithmetic. No conditioning assumption on a numerical inverse enters the bounds.

| $X$ | Lower $\chi$ | Upper $\chi$ |
|---|---:|---:|
| 0.5391 | 4.610000 | 4.890000 |
| Both dyadic endpoints enclosing the crossing | 4.850000 | 5.219610 |
| 0.532 | 4.900000 | 5.310000 |

The crossing is the unique root in $(0,1)$ at this order by [phase.py](../series/phase.py). The dyadic endpoints in the calculation enclose it by opposite exact polynomial signs. Monotonicity of $\chi$ gives the result at the crossing and brackets the exact target $\sqrt{24}$ using $4.89^2<24<4.90^2$. Run `python susceptibility.py` from the series directory.

## References

1. M. Aizenman and H. Duminil-Copin, [Marginal triviality of the scaling limits of critical 4D Ising and $\phi^4_4$ models](https://arxiv.org/pdf/1912.07973), classical tree diagram bound (1.22) and Section 2. The classical inequality used above holds in every dimension.
2. H. Duminil-Copin and V. Tassion, [A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model](https://arxiv.org/pdf/1502.03050), Theorem 2.1 and Proposition 2.2.
3. M. Aizenman, H. Duminil-Copin and V. Sidoravicius, [Random currents and continuity of Ising model's spontaneous magnetization](https://arxiv.org/abs/1311.1937).
