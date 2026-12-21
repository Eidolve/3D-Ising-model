# A four-box approximation to the bulk pressure

For $F(a,b,c)=\log Z$ on a free cuboid and $a<b$, form

$$
 R_{a,b}=\frac{F(b,b,b)-3F(a,b,b)+3F(a,a,b)-F(a,a,a)}{(b-a)^3}.
$$

This mixed difference annihilates terms proportional to surface area, total edge length and the number of corners. To control the rest, use the finite-cross-section inequality in [Free.md](Free.md). It holds for rectangles too, since the proof only uses the number of sites of the section and that the doubled slab is a free subgraph of the cubic lattice.

For $h=0$, let $m\ge1$ and $a\ge 2m+1$. Define

$$
 E=\frac{2K\sqrt{G_K(2m)G_K(2m+2)}}{b-a},\qquad
 u=\frac b{b-a},\quad v=\frac a{b-a}.
$$

For any other two side lengths, subtracting $F$ at lengths $a$ and $b$, and dividing by $(b-a)$ times the transverse area, underestimates the infinite-length result by an amount in $[0,E]$. Indeed the sum of the $b-a$ errors is bounded by the entire nonnegative tail in (2) and (4) of Free.md. The same estimate holds with either or both transverse sides sent to infinity by taking limits. The pair estimate itself holds at every finite $K>0$. In the ordered phase its right-hand side need not decay faster than $1/(b-a)$.

Apply this fact in the three coordinate directions. On pressure per site the difference in each direction is the operation $D=u\,\mathrm{eval}_{b}-v\,\mathrm{eval}_{a}$. Write $I$ for the infinite-side limit in that direction. Expand the discrepancy as
$$
 I_1 I_2 I_3-D_1 D_2 D_3
 =(I_1-D_1)I_2 I_3 + D_1(I_2-D_2)I_3 + D_1 D_2(I_3-D_3).
$$
All individual $I-D$ discrepancies are in $[0,E]$. Summing positive and negative weights separately gives
$$
 \boxed{R_{a,b}-(v+2uv)E\le p\le R_{a,b}+(1+u+u^2+v^2)E.}
$$

For $b=2a$ the two error multipliers are 5 and 8. At $K\le K_c$ take $m=\lfloor(a-1)/2\rfloor$ and use the classical bound $G_K(r)\le C/r$ to obtain $|R_{a,2a}-p|=O(a^{-2})$. For a fixed nonzero field use [Field.md](Field.md) on each increment in the telescoping sum instead. The same multipliers then apply with the maximum of its one-step bounds over $a\le q<b$. These statements do not require extrapolating a measured exponent.

An upper bound on each $G_K(r)$ can be obtained by wiring the outer shell of a finite box containing both points in its interior. In the zero-field FK representation, any exterior connections induce a boundary partition dominated by full wiring. The wired pair equals the two-spin expectation with a plus shell. Alternatively, $G_K(r)\le1$ gives a much looser numerical interval. The signed estimate $R_{a,b}$ alone has no one-sided guarantee in this argument.

## The ordered side using plus faces

There is a modification that restores exponential accuracy at fixed $K>K_c,h=0$. Compute the same combination $R^+_{a,b}$, fixing all exterior neighbours to plus on every face. Count all bonds within the cuboid and every edge from an interior site to an exterior neighbour, omitting terms involving exterior spins alone. In any of the three directions the partition function of a length-$q$ box with transverse area $N$ then equals
$$
 Z_q^+=\frac{(T^{q+1})_{++}}{d(+)^2},
$$
with plus lateral fields in $T$ as in [Ordered.md](Ordered.md). Here $+$ denotes an entire aligned layer. The powers include the two exterior planes, and the denominator removes both outer half weights.

Let $v$ be the positive unit Perron vector, $\lambda$ its eigenvalue and
$$
 g_k=\log\frac{(T^k)_{++}}{\lambda^k v_+^2}.
$$
This is nonnegative and nonincreasing by the spectral decomposition. By telescoping the two plane events exactly as in [Ordered.md](Ordered.md), for any $k\ge1$,
$$
 0\le g_k/N\le\sum_{u\in\mathbb Z^2}
 \operatorname{Cov}_{K,0}^{+}(\sigma_0,\sigma_{(u,k)}).
$$
Hence the directional discrepancy is $(g_{a+1}-g_{b+1})/[N(b-a)]$. The same signed bound displayed above holds for $R^+_{a,b}$ with
$$
 E^+=\frac{1}{b-a}\sum_{u\in\mathbb Z^2}
 \operatorname{Cov}_{K,0}^{+}(\sigma_0,\sigma_{(u,a+1)}).
$$
This decays exponentially for fixed $K>K_c$ by [Duminil-Copin, Goswami and Raoufi](https://arxiv.org/abs/1808.00439). No numerical prefactor or uniform decay as $K$ approaches $K_c$ is inferred.

## Work as a function of the target error

A positive layer transfer computes each of the four cuboids with at most $2^{b^2}$ states and $O(b^3 2^{b^2})$ arithmetic operations. For $b=2a$ the free-boundary estimate at criticality therefore gives additive pressure error $\varepsilon$ with $\exp(O(1/\varepsilon))$ arithmetic operations. Away from the critical point, using free faces at $h\ne0$ or $K<K_c$, and plus faces in the ordered zero-field phase, gives $\exp(O(\log^2(1/\varepsilon)))$ at fixed parameters. These are sufficient costs for direct box transfers given the applicable regime and constants. They do not address bit complexity or optimal general algorithms.

[A second construction](SlabBounds.md) replaces the error prefactor by choosing boundary conditions individually for each signed term. It yields a direct interval from finite cuboids.

## Numerical comparison

The zero-field [program](../pressure/boxes.cpp) computes both choices with the same layer transfer. Global spin reversal halves the number of stored entries for free faces. For plus faces the program keeps both orientations and includes every exterior bond.

At $a=4,b=5$, [the computed estimates](../pressure/boxes.csv) are as follows. The last column is a separate calculation from [pressure.csv](../pressure/pressure.csv).

| $K$ | Free difference | Plus difference | Independent pressure interval |
|---:|---:|---:|---:|
| 0.12 | 0.715378839 | 0.714876807 | [0.715378811490, 0.715379136884] |
| 0.221654626 | 0.777579805 | 0.774748019 | [0.777464073686, 0.780633222820] |
| 0.32 | 0.993507120 | 0.986241432 | [0.985640686261, 0.986243950303] |
| 0.5 | 1.502606535 | 1.502603388 | [1.502555203063, 1.502603388524] |

For $K=0.12$ the free estimate is inside the interval while the plus estimate falls below it. For $K=0.32$ the plus estimate is inside and the free one overshoots by more than $0.0072$. This reversal holds even allowing the full uncertainty of the independent intervals. The small boxes illustrate finite-size sensitivity. No signed estimate by itself is used to tighten the pressure table.
