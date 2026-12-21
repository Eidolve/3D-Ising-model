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

The zero-field [program](../pressure/boxes.cpp) computes the four small free cuboids by a positive transfer with global spin reversal. In [boxes.csv](../pressure/boxes.csv), $K=0.221654626$ is fixed. For $a=4,b=5$ the raw five-cube pressure is about 0.757733, while the mixed increment is about 0.777580. This is an illustration at small sizes, without a numerical estimate of the asymptotic constant. The mixed increment was not used to tighten [pressure.csv](../pressure/pressure.csv).
