# Bounds linking the wall, the magnetic response and the critical force

Use the lattice, scaling inputs and notation of [Aligned.md](Aligned.md). For the pair density use the positive-field local convergence of [Goel, Proposition 8.1](https://hexagonmath.org/pdf/2612.03270v2), and for the upper bound use the separator argument in [SlabBounds.md, (4)](SlabBounds.md). Put
$$
 a=2\Delta,\quad p=\Delta/(3-\Delta),\quad
 C_0(x)=c_\sigma |x|^{-a},\quad X=A_+/\sqrt{c_\sigma},\quad
 I=\frac{p}{M(c_\sigma/M^2)^{3/a}} .
$$
Here $A_+$ is the mean at unit distance from a single positive wall, $M$ the homogeneous mean density at unit scaled field and $\Theta(0)$ the positive magnitude of the critical Casimir force amplitude for two positive walls. We find
$$
 \boxed{\displaystyle
 X^2\ \ge\ 2^{-a}\sup_{u\ge0}\left\{2(1+u)^{-\Delta}-(1+4u)^{-\Delta}\right\} ,
 }\tag{1}
$$
$$
 \boxed{\displaystyle
 \frac{4p^2}{(1+p)I}\,X^{3/\Delta}
 \ \le\ \Theta(0)\
 \le\ D_a X^{2/\Delta},\qquad
 D_a=\frac{64(2-a)}{\pi a}16^{(2-a)/a}.
 }\tag{2}
$$
In particular $X\le [D_a(1+p) I/(4p^2)]^\Delta$. The upper bound $I_+$ from [Ratios.md, (2)](Ratios.md) removes the unknown $I$ with the additional one-bubble input. The powers of $X$ in (2) differ because the lower bound uses a field in a volume while the upper bound uses a field on a plane. These estimates need only the half-space result, without the spherical profile or conformal map.

## A bounded conditional magnetization

At scaled field $t>0$, GHS and Griffiths give
$C_{t/s_R}^{\rm lat}(z)\le G(z)\le C_{t/s_R}^{\rm lat}(z)+m(t/s_R)^2$.
These inequalities hold also in the scaling limit, first on separated nonnegative tests, then pointwise by continuity. Taking $t\downarrow0$ after local convergence of the positive-field density gives $b_R^2G(z)\to c_\sigma |x|^{-a}$ whenever $z/R\to x\ne0$.

At zero field condition on every spin on the plane of height zero. The two halves are conditionally independent reflections of each other. This follows by finite exhaustion, since remote boundary changes have effect at most twice a critical plus-shell mean by the signed-field comparison. Write $Y_i$ for the conditional means at height $R$, at three collinear sites with consecutive horizontal gaps $\lfloor2\sqrt u\,R\rfloor$. Each satisfies $|Y_i|\le m_+(R)$, the mean against a positive wall. Also $\mathbb E Y_iY_j$ equals the spin pair between site $i$ and the reflection of $j$. On the cube $[-1,1]^3$ one has $xy+yz-zx\le1$ by checking its vertices. Apply this to $Y_i/m_+(R)$, take expectations and rescale. Since $b_R m_+(R)\to A_+$ this proves (1). The maximum occurs at $u=(v-1)/(4-v)$, $v=2^{1/(1+\Delta)}$. The three sites strictly improve the one-site bound at $u=0$.

## Two planes

Take an infinite vertical cylinder with periodic transverse section of $N=n^2$ sites, at zero field. Use the events $E_0,E_{2R}$ of all-positive spins on planes of heights $0,2R$, respectively. Write
$$
 J_{n,R}=\frac1N\log\frac{P(E_0,E_{2R})}{P(E_0)P(E_{2R})}.
$$
Then $\lim_{n\to\infty}J_{n,R}=W_{2R-1}(0)$ of [Aligned.md, (9)](Aligned.md) and
$$
 \lim_{R\to\infty} R^2\lim_{n\to\infty} J_{n,R}=\Theta(0)/8. \tag{3}
$$
Indeed, the proof of (9) works directly on the cylinder. Insert two other positive planes beyond the observed planes at distance $d+1$. By GHS and a plus shell, the cost per site is $O(\pi(\lfloor d/2\rfloor))$ for $n>4d$. At fixed $d,R$ cut the periodic seams at cost $O((d+R)/n)$ per site, then take $n\to\infty$ and $d\to\infty$. Use (11) there for the last equality.

## Lower bound from a nonuniform field

Let $S$ denote the spin configuration on the plane of height $R$, and $f=P(E_0\mid S)/P(E_0)$. The Markov property makes $f$ the density of the law on the entire half-cylinder $j\ge R$ conditioned on $E_0$ relative to its unconditioned law. By reflection and conditional independence,
$$
 e^{N J_{n,R}}=\mathbb E f^2=\mathbb E[f\mid E_0].
$$
Thus $N J_{n,R}\ge \mathbb E[\log f\mid E_0]$. Add fields $h_j\ge0$ on finitely many entire planes at heights $j>R$ and let $H$ be their total spin coupling. Jensen applied to $e^H/f$ under the conditioned law gives
$$
 J_{n,R}\ \ge\ \frac1N\left(\mathbb E[H\mid E_0]-\log\mathbb E e^H\right)
 \ \ge\ \sum_j h_j\,m_{+,n}(j)-\sum_j [P_n(h_j)-P_n(0)] .
$$
Here $m_{+,n}$ is the one-wall mean in the cylinder and $P_n$ the homogeneous pressure per site. For the denominator bound let $T$ be the symmetric zero-field layer transfer, $D(h)$ the diagonal weight of the field on one layer. The moment is the matrix element between unit Perron vectors of the ordered product of $T^{1/2}D(h_j)T^{1/2}/\lambda(0)$ including all intervening layers. The norm of each factor is $\lambda(h_j)/\lambda(0)$ since its numerator has the same spectrum as $D(h_j)^{1/2}TD(h_j)^{1/2}$. This proves the bound.

First take $n\to\infty$, using convergence of the pressures and the local shell comparison for the means. Set $h_j=t(j/R)/s_R$ with $t$ bounded, piecewise continuous and supported on a bounded subinterval of $[1,\infty)$. Multiply by $R^2$ and pass to (3). The half-space and homogeneous pressure limits give
$$
 \Theta(0)/8\ge\int_1^\infty
 \left(A_+ z^{-\Delta}t(z)-\frac{M}{1+p}t(z)^{1+p}\right)\,dz .
$$
Use $t(z)=(A_+z^{-\Delta}/M)^{1/p}$ up to an increasing cutoff and zero beyond. The maximum integrand is $p A_+^{1+1/p}M^{-1/p} z^{-3}/(1+p)$.
Since $A_+^{1+1/p} M^{-1/p}=p X^{3/\Delta}/I$, this yields the lower bound in (2).

## Upper bound from a field on the separating plane

Apply [SlabBounds.md, (4)](SlabBounds.md) with the two pin fields on planes $0,2R$ and the separator at $R$. Work first on a finite cylinder with free ends far from the two planes and finite fields tending to positive infinity. Transverse translation invariance and uniqueness of the minimizing field make its value $k$ constant on the separator. Let $v$ be the mean at the middle in the presence of both pin fields. Then the interaction per site is at most $kv$ and the mean $m_S(k)$ with only the middle field satisfies $m_S(k)\le2v$. For $0\le t\le k$ the derivative of $m_S(t)$ is a sum of covariances over that plane. By FKG and Griffiths it is at least
$$
 \sum_{z\in S} \left[G_{\rm cyl}(z)-4v^2\right]_+
$$
where $G_{\rm cyl}$ is the zero-field pair and the origin is on the separator. Hence the interaction multiplied by this sum is at most $2v^2$. The statement survives infinite pin strength and exhaustion of the ends at fixed $n,R$.

Restrict the sum to a disk of radius $BR$ and take $n\to\infty$. GHS bounds the two-wall mean by twice the one-wall mean. With $J_R=\lim_n J_{n,R}$ we obtain
$$
 J_R\sum_{z\in\mathbb Z^2,\ |z|\le BR}
       [G(z,0)-16 m_+(R)^2]_+ \ \le\ 8m_+(R)^2.
$$
Multiply by $b_R^2$ and use (3), the zero-field pair limit on annuli, then $B\to\infty$. This gives
$$
 \frac{\Theta(0)}{8}\int_{\mathbb R^2} (|x|^{-a}-16 X^2)_+\,dx\le 8 X^2 .
$$
The integral equals $\pi a(16X^2)^{-(2-a)/a}/(2-a)$, proving the upper bound in (2).
