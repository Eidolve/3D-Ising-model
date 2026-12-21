# A finite region of the cubic lattice where the positive mean decreases

For the full translation-invariant cubic lattice, the [computed means](Phase.md) $R_n$ increase with $K$ through $n=26$. Can this monotonicity follow from an inequality valid on every finite ferromagnet? The following construction rules this out even for connected induced subgraphs of $\mathbb Z^3$, with one common nearest-neighbour coupling and free boundaries. It leaves the full lattice question open.

## Two blocks and a thin path

Take two cubes of side $L$, each containing $m=L^3$ spins. Join facing corners by a straight path of $D=L^2$ lattice edges with $D-1$ extra sites. For example use $[1,L]^3$ and its translate by $(L-1+D,0,0)$, with the path along the line $y=z=1$. Put the same dimensionless coupling $K$ on every edge. Set
$$
 e^{-2K}=u/L^2,\qquad r=\tanh u,\qquad n=\lfloor 7m/2\rfloor,
$$
for fixed $u>0$ and sufficiently large $L$.

In zero field the two corner spins have correlation $(\tanh K)^D\to e^{-2u}$. Summing over either cube with just its corner fixed gives a factor independent of that corner, by spin reversal. Any spin inside a cube has correlation with its corner at least $(\tanh K)^{3L}$ by deleting all bonds except a shortest path and applying Griffiths monotonicity. This tends to one. Therefore the sum of spins in each cube divided by $m$ differs from the corner in $L^1$ by $o(1)$. The extra path contributes at most $D/m=o(1)$ in these units.

Write $M_L(h)$ for the magnetization per site of the whole graph in a uniform field $h$. At $h=s/(2m)$, $s>0$, the change of measure from zero field is proportional to the exponential of a uniformly bounded random variable. Thus the limiting magnetization is that of two spins with zero-field correlation $e^{-2u}$ in a field $s/2$:
$$
 M_L(s/(2m))\longrightarrow M(e^{-s}),\qquad M(y)=\frac{1-y^2}{1+2ry+y^2}.
$$
Indeed the ratio of the weight of an opposite pair to that of an aligned pair in zero field is $(1-e^{-2u})/(1+e^{-2u})=r$.

## Transferring the limit to a polynomial of growing degree

The preceding positive-field limit does not automatically imply convergence of individual moments. Instead let $b_k$ be the integral of $|1+e^{i\theta}+\cdots+e^{i(k-1)\theta}|^2$ against the graph's normalized Lee–Yang angle measure. Define the positive measure $\mu_L=m^{-2}\sum_{k\ge1} b_k\delta_{k/m}$. By the exact geometric-sum identity of [Phase.md](Phase.md), with $z=e^{-s/m}$,
$$
 \int e^{-sx}\,d\mu_L(x)
 =\frac{z}{m^2(1-z)^2} M_L(s/(2m))\longrightarrow s^{-2}M(e^{-s}).
$$
Write $M(y)=\sum_{j\ge0} d_j y^j$. The two poles are simple and on the unit circle, so $d_j$ are bounded for fixed $r\in(0,1)$. The limiting transform is that of $g(x)\,dx$ for $g(x)=\sum_{j\ge0}d_j(x-j)_+$. To justify passage to cumulative masses, weight the measures by $e^{-x}$ and push them to $[0,1]$ by $t=e^{-x}$. Their polynomial moments converge, including the masses. The candidate limit is a finite signed measure there, and uniform polynomial approximation gives weak convergence and positivity of the limit. Since $g(x)\,dx$ has no atoms, unweighting on each bounded interval gives $\mu_L([0,a_L])\to\int_0^a g(x)\,dx$ whenever $a_L\to a>0$.

Using $n^2R_n=\sum_{k=1}^n b_k+\sum_{k=1}^{n-1} b_k$ now yields for $n/m\to a$
$$
 R_n\longrightarrow\sum_{j<a}d_j(1-j/a)^2.
$$
At $a=7/2$, $d_0=1$, $d_1=-2r$, $d_2=4r^2-2$ and $d_3=6r-8r^3$. Hence
$$
 R_n\longrightarrow F(r)=\frac{31-44r+36r^2-8r^3}{49}.
$$
On $[0.90,0.95]$ the derivative $(-44+72r-24r^2)/49$ is strictly positive. Choose $u_1=\operatorname{arctanh}(0.90)$ and $u_2=\operatorname{arctanh}(0.95)$. For the same graph and the same order $n$, $K(u_1)>K(u_2)$ while $R_n(K(u_1))<R_n(K(u_2))$ for all sufficiently large $L$. This is a strict reversal for ordinary finite ferromagnets. In contrast, the magnetization at every real positive field is nondecreasing with coupling.
