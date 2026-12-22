# A plane argument for the bubble up to the exponential correlation length

Here is a proposed lattice proof for the simple cubic nearest-neighbour ferromagnet, at zero field. Write $G$ for its free pair, $g(r)=G(re_1)$, $Q_R=[-R,R]^3$, $X_R=\sum_{Q_R}G$, and $1/\xi=-\lim_n n^{-1}\log g(n)$. Put

$$
 B_R=\sum_{Q_R} G(x)^2,\qquad M_R=R^3g(R)^2 .
$$

The claim is $B_R\asymp M_R$ uniformly for $K_c/2\le K\le K_c$ and integer $1\le R\le\xi$. In particular $g(r)/g(R)\le C(R/r)^{3/2-\epsilon}$ throughout this range, for some $\epsilon>0$.

[Huang, Chapters 3–5](https://hexagonmath.org/pdf/2612.02399v2#page=19) gives the critical conclusion via a spherical prediction identity and rotation invariance. We use his finite current and prediction arguments, spelled out below. We replace the limiting sphere by one lattice plane at low transverse frequencies. A short recurrence with a bounded separator takes care of the mass scale. None of the exponents, convergence claims or continuum symmetries of that preprint are inputs.

## 1. A bound on each projected variance

Use $G(f,h)$ for the covariance of linear spin sums, and $J=-\kappa_4/2$ for minus half their joint fourth cumulant. At fixed finite graph $D$ let $G_{-T}$ be the free pair after deleting sites $T$, extended by zero. For $f\ge0$,

$$
 0\le G(f,f)-G_{-T}(f,f)\le p_T(f)^2,\quad
 p_T(f)=\sup_{0\ne b\ge0,\ \mathrm{supp}\ b\subset T}
 \frac{G(f,b)}{\sqrt{G(b,b)}}. \tag{1}
$$

Use zero for an empty supremum. For the upper bound minimize $V=G(f-b,f-b)$ over that cone as the couplings $q$ touching $T$ vary between zero and their given values. At the unique minimizer $w=f-b$ one has $(Gw)_i\le0$ on $T$ and equality on the support of $b$. By [Ding–Song–Sun](https://arxiv.org/pdf/2107.09243#page=2), the covariance of sites $i,j$ in field $tw$ has a maximum at zero. Its second derivative is $-2J(w,w,i,j)\le0$. Consequently $\partial_{q_{ij}}V\le2(Gw)_i(Gw)_j$, by differentiating at the minimizer. Strict positive definiteness on a compact rectangle gives continuity and boundedness of the minimizer, justifying this derivative by the two variational inequalities. At a maximum of $V-\delta\sum q$, every positive bond must have both factors nonzero. All sites with $b_i>0$ are then isolated and $w_i=0$ there. Hence $w\ge0$, forcing $Gw$ to vanish on $T$ and every variable bond to have zero strength. Send $\delta\downarrow0$ and minimize along each predictor ray to get (1). The lower bound is Griffiths. The estimate passes to infinite volume for finite $T$ by exhaustion, and to a plane by increasing finite subsets. For $K<K_c$ the latter cut indeed separates into the free half-spaces. For instance their exterior truncation error for fixed tests is bounded by summable pair tails via Griffiths and the Lebowitz four-point inequality applied to removed bonds.

Use the classical axial comparisons $g(\|x\|_1)\le G(x)\le g(\|x\|_\infty)$ and the sliding infrared estimate $X_L/X_r\le C(L/r)^2$ for $L\ge r$, from [Aizenman–Duminil-Copin, §5](https://arxiv.org/pdf/1912.07973#page=23). Take $T=\partial Q_R$ and $f=\delta_0+\delta_{2Re_1}$. The loss in (1) is at least $2g(2R)$ and $G(f,b)\le2g(R)\sum b$. For dyadic $j\le H\le R$ partition $T$ into at most $C(R/j)^2$ patches of $\ell^1$ diameter at most $j$. Thus $\sum_{\|z-y\|_1\le j}b_z b_y\ge c(j/R)^2(\sum b)^2$. Multiply by $g(j)-g(2j)$, using $g(j)$ at the largest scale, and sum. Telescoping gives

$$
 G(b,b)\ge c R^{-2}P_H(\sum b)^2,\qquad
 P_H=\sum_{j\le H\ \mathrm{dyadic}} j^2 g(j).
$$

It follows that $g(2R)\le C R^2g(R)^2/P_H$. For fixed $H$, $Y_R=4CR^2g(R)/P_H$ obeys $Y_{2R}\le Y_R^2$. Taking $2^n$-th roots at radius $2^nR$ proves $Y_R\ge e^{-R/\xi}$. In particular $P_R\lesssim R^2g(R)$ for $R\le\xi$, and $P_{R/2}\le(1-c)P_R$ at dyadic radii. Summing the pair on dyadic shells gives $X_R\lesssim R P_R$, and the inner third cube supplies the reverse $X_R\gtrsim R^3g(R)$. In total, for some $a>0$,

$$
 X_R\asymp R^3g(R),\quad
 g(r)\lesssim (R/r)^{2-a}g(R)\ (1\le r\le R\le\xi),\qquad
 g(L)\lesssim (R/L)g(R)\ (L\ge R,\ R\le\xi).
 \tag{2}
$$

For the last bound use $g(L)\lesssim X_L/L^3$ and the sliding infrared estimate. The same estimates hold with constants depending on a fixed multiplier of $\xi$.

## 2. Selecting scales with slow outward growth

It suffices to treat $K<K_c$. Free correlations increase to the critical ones by finite-volume monotonicity and continuity, and $\xi\to\infty$ by the diverging critical susceptibility and $g(n)\le e^{-n/\xi}$.

Suppose $D_R=B_R/M_R$ is unbounded. By (2) we may take dyadic radii. Choose terminal radii $S$ with $D_S\to\infty$. On each dyadic chain let $r$ be the last radius before $S$ with $D_r\le\sqrt{D_S}$. Since $D_{2s}\le C(1+D_s)$, $S/r\to\infty$. Fix $0<b<1$ and choose $R$ maximizing $M_u/u^b$ on that chain from $r$ to $S$. Then

$$
 D_R\le (r/R)^b D_r + C_b,
$$

by summing the shell bounds $B_{2s}-B_s\le CM_{2s}$. Thus $R/r$ stays bounded, and $D_R\to\infty$ including the possibility $R=r$ by the adjacent bound. Consequently $R\to\infty$, $S/R\to\infty$ and

$$
 g(uR)\le C u^{-(3-b)/2}g(R)\qquad (1\le u\le S/R). \tag{3}
$$

In what follows first take this sequence, then let the transverse width multiplier $L$ increase.

## 3. Two finite current consequences

Write $N=R^3$, $X=R^3g(R)$, and $Y=1_{Q_{AR}}$ with fixed $A\ge1$. The following are the current ingredients behind Huang's Theorem 4.1 and Proposition 5.2. We give details of the adaptation below.

1. $J(Y,Y,Y,Y)=o((NX)^2)$ on the selected sequence.
2. For bounded nonnegative $f$ supported in $Q_{AR}$, and a bounded predictor $b_0$ supported there at distance at least $cR$ from the complement of a deleted set $T$,

$$
 G_{-T}(f,f)\le G(f-b_0,f-b_0)+o(NX).
 \tag{4}
$$

The constants may depend on $A,c$ and the coefficient bounds. This order of limits will allow a thin but macroscopic normal averaging interval.

### Current identities

On a finite graph the current of boundary $ab$ has edge counts $n_e$ of weight $\prod K_e^{n_e}/n_e!$ and odd sites $\{a\}\triangle\{b\}$. A vacuum has empty boundary. In a current of boundary $ab$ plus a vacuum denote the component of $a$ by $C_{ab}$, including the mark when $a=b$. The switching rule follows by labelling copies of each edge and swapping colours on a path chosen from the union. It gives

$$
 G(a,b)\Pr(i\in C_{ab})=G(a,i)G(i,b),\quad
 J(a,b,i,l)=G(a,b)\,E[G(i,l)-G_{-C_{ab}}(i,l)].
 \tag{5}
$$

For the second identity, the Wick sum minus the four-point function counts twice the all-connected mass in currents with boundaries $ab,il$. On a miss of $C_{ab}$ by the other pair, replacing one exterior vacuum by the $il$ current multiplies its weight by $G_{-C_{ab}}(i,l)$. All identities use marked labels even at coinciding sites.

Let $C_l=C_{ll}$ and $\Delta_l=G-G_{-C_l}$. Then $E\Delta_l(a,b)=G(a,l)G(b,l)$ by exposing $C_l$ and using (5). Exposing the same component with a visit to $i$ gives
$$
 E[G_{-C_l}(a,i)G_{-C_l}(i,b)]
 =G(a,b)\Pr(i\in C_{ab},\ l\notin C_{ab}).
$$
On the other hand switching $i,l$ on a connection in the sum gives
$$
 G(a,b)\{\Pr(i,l\in C_{ab})+E[G_{-C_{ab}}(i,l)^2]\}
 =G(i,l)\langle\sigma_a\sigma_b\sigma_i\sigma_l\rangle .
$$
Here a connection outside the marked component has the two-vacuum probability on its complement. Expand the square using (5) to obtain
$$
 G(a,b)\Pr(i,l\in C_{ab})
 =G(i,l)[G(a,i)G(b,l)+G(a,l)G(b,i)]
 -G(a,b) E[(G(i,l)-G_{-C_{ab}}(i,l))^2].
 \tag{6}
$$
Comparing the two expansions yields $E[\Delta_l(i,a)\Delta_l(i,b)]\le G(i,l)J(a,b,i,l)$, since the squared loss in (6) is bounded by $G(i,l)$ times that loss. Sum against $Y_aY_b$, then use the triangle inequality in $L^2$ over $i$ and Cauchy–Schwarz, to get
$$
 E[\Delta_l(Y,Y)^2]\le G(l,Y)J(l,Y,Y,Y). \tag{7}
$$

We also use monotonicity of $J$ in every bond, proved by Camia–Jiang–Newman with a subsequent [correction](https://arxiv.org/abs/2611.09151). To specify exactly what is used, let $m_H(v;h)$ be the spin mean and $Z_H(h)$ the partition function normalized to one at zero field. For an unoriented bond $uv$, the derivative with respect to $h_a$ of the pair expectation at field $h$ equals
$$
 \sum_{(u,v)}G(u,a) E\big[m_{D'}(v;h)(Z_{D'}(h)/Z_D(h))^2\big],
 \qquad D'=D-C_{ua},
$$
where the sum takes both orientations. To verify the identity, write $s=(\sigma+\sigma')/2$, $t=(\sigma-\sigma')/2$ for independent replicas. The covariance insertion is half the product of the two differences, hence $\sum_{(u,v)} 2t_ut_a s_v$. Expand the interaction $2K_{ij}(s_i s_j+t_i t_j)$ on each bond. At each site exactly one of $s,t$ is nonzero. Thus the $t$-component containing $u$ also contains $a$ by parity and feels no field. If it has $m$ bond copies and $k$ vertices, the multiplicative factor relative to the ordinary current weight is $2^{1+m-k}$ from the insertion, the bonds and the single-site probabilities. This equals the number of assignments of bond copies to two currents of boundaries $ua,\varnothing$, since the colours off a spanning tree are free and the tree colours then forced by parity. Outside the marked component there are two independent spin copies in field $h$, giving the ratio and the mean displayed above. Differentiate three more times at zero. The third derivative of $m_{D'}$ is $-2J_{D'}$ and the second derivative of the squared ratio is $2(G_{D'}-G_D)$. Thus $\partial_{K_{uv}} J_D$ is a sum with nonnegative weights of terms $J_{D'}$ and $G_{D'}(v,i)(G_D-G_{D'})(j,k)$ and permutations. This proves the monotonicity.

### Restoring bonds and controlling exits

For two graphs on common sites with bond strengths $0\le K^{(0)}\le K^{(1)}$, denoted by $D_0,D_1$, identical off $T$, let $m_{ij}$ be the probability that the component of $u$ in independent vacua on $D_i,D_j$ misses $T$. For $u\notin T$ it is a sum over possible components $C$ of common nonnegative internal counts times $z_i(C)z_j(C)$, with $z_i(C)$ the ratio of vacuum partition sums after and before deleting $C$. By Griffiths $z_1\le z_0$. Hence $m_{11}\le m_{10}\le\sqrt{m_{00}m_{11}}$. In particular, a hit on two full copies costs at most twice the hit probability on one reduced and one full copy.

For any graph obtained by weakening or deleting bonds of the cubic lattice at $K$ we have
$$
 \Pr(C_l\text{ reaches distance }s)\le 12g(2s). \tag{8}
$$
Here distance is max norm. For one of the six boundary planes keep the first side with its actual strengths up to the plane, assigning in-plane bonds to the other side. Fill the second side to full strength. The hit probability increases by the miss comparison with $T$ the second side including the plane. Take the second vacuum just on the first side, paying a factor two. Write the full graph as this half plus its reflection and extra bonds on the far side. Fold the mirrored bonds. Conditional on extra counts and labelled totals, equiprobable colours are $X$ (half vacuum), $Y$ (first side of full vacuum), $Z$ (reflection of its second side), since all three strengths agree. $X$ is even and $Y$ is even off the plane. At fixed totals the other parities are then automatic when compatible with the extra counts. Parallel copies used to split a strengthened bond into its original and extra parts give the same total law by the binomial theorem.

On a hit of the plane in $X+Y$, take the first reached plane vertex $p$ in a fixed order. Switch $X,Y$ along a prescribed path from $l$ to $p$. Now $X$ connects $l,p$ by parity. Freeze $X$ and all edges incident to the union of components of earlier plane vertices in the new $X+Y$. In the remaining edges, interchange $Y,Z$ on a prescribed set that removes the only off-plane source $l$ of $Y$. Such a set exists since the remaining $Y$ itself solves these parity equations off the plane. Take the lexicographically first solution determined by the remaining graph alone, with plane parities unconstrained. The earlier components cannot change, and $l$ still reaches $p$ via $X$. Switch $X,Y$ once more on the prescribed path rule. This map is injective since $p$ and the frozen components are recoverable by reversing the steps. $X$ is again even and the full current has acquired the two sources $l$ and its reflection. Thus the mixed hit probability is at most the corresponding full pair, giving (8).

All uses below can be made at fixed $K<K_c$ in free exhaustion. For clarity, source components are tight there by the one-visit bound (5), the exponential tail and the fact that one current is contained in the union with a vacuum. Fixed finite component weights converge by the exterior partition ratios, obtained by interpolating finitely many deleted bonds.

### Bounding the fourth cumulant

Normalize $U=Y/|Q_{AR}|$ and write $h(v)=G(v,U)$, $w(v)=C_A g(R)/(1+\|v\|_\infty/R)$. From (2), $G(U,U)\asymp_A g(R)$ and $h(z)\le w(v)$ if $\|z-v\|_\infty\le R$. The envelope remains valid across the exponential tail.

For finite $T$ and $\lambda\ge0$ on $T$, let $Z_v$ count $\lambda$-mass in $C_v\cap(v+Q_R)$ in two vacua. Then
$$
 B_R G(U,\lambda)\le\sum_v w(v)E Z_v,\qquad
 \sum_v E Z_v^2\le 2 B_R G(\lambda,\lambda).
$$
The first follows from (5), the second from (6) at $a=b=v$ and Cauchy–Schwarz in $v$ on the two radius-$R$ factors. Cauchy–Schwarz on the hit event and (1) yield
$$
 G(U,U)-G_{-T}(U,U)\le \frac{2}{B_R}\sum_v w(v)^2\Pr(C_v\cap T\ne\varnothing).
$$
Choose endpoints $x,y$ with probabilities $U_xU_yG(x,y)/G(U,U)$ and let $T$ be the marked component in a **single** $xy$ current. Given $T$ its exterior is a vacuum. Thus the expected hit probability above is at most $2h(v)^2/G(U,U)$ by the miss comparison and (5), including $v\in T$. In fact, after adjoining one independent full vacuum, the remaining two currents outside the marked component consist of a vacuum restricted to the complement and a full vacuum. A hit in this pair means that $v$ belongs to the augmented marked component. The expected loss on the left is at least $2J(U,U,U,U)/(3G(U,U))$. Indeed, for four labels in a single four-source current, the events that the component of label one contains just labels one and $j$, $j=2,3,4$, are disjoint. Their unnormalized weights divided by the vacuum partition sum equal $G(1,j)E[G_{-T}(k,l)]$ for complementary labels $k,l$. Subtract their sum from the Wick sum and average. Hence
$$
 J(U,U,U,U)\lesssim B_R^{-1}\sum_v w(v)^4
 \lesssim_A R^3g(R)^4/B_R=o(g(R)^2),
$$
which proves the first consequence.

### Proving (4)

In finite exhaustion minimize $G_{-B}(f-tb_0,f-tb_0)$ over subsets $B\subset T$ as $0\le t\le1$ varies. At zero the minimum is the fully deleted variance. At one it is at most the undeleted residual variance. At a minimizing graph write $A_0=G_{-B}$ and $u=f-tb_0$. For $l$ in the predictor support,
$$
 (A_0u)_l^2=E\Delta_l(u,u)\le C E[\Delta_l(Y,Y)1_{C_l\not\subset T}].
$$
Indeed erasing a component wholly inside $T$ cannot reduce the minimum. By (7), (8), (2) and monotonicity, the right side is
$$
 \lesssim_{A,c} [X J(l,Y,Y,Y) g(R)]^{1/2}=o(X^2).
$$
Translate all four marks by every vector of $Q_R$ and use nonnegativity to bound $NJ(l,Y,Y,Y)$ by the fourth quantity for a cube with $A$ increased by two. The derivative of the minimum of these finitely many quadratics is therefore $o(NX)$ wherever it exists. Integration and exhaustion prove (4).

## 4. A broad patch on the exact separating plane

Let $L\ge4$ be fixed, $W=LR$, $P=R^2g(R)$, $H=W^2P$. Choose a smooth nonnegative compactly supported $\phi$ on $\mathbb R^2$, equal to one on the unit square. For integers $t\ge0$, let $F_t$ be the linear spin sum on $x_1=tR$ with weights $\phi(z/W)$ on the transverse coordinate $z$. Use both signs of $t$ by reflection. Set

$$
 k_t=G(F_t,F_0)/H,\qquad d_t=k_0-k_t,
 \qquad e_t=\|\Pi(F_t-F_0)\|_2^2/H,
$$

where $\Pi$ projects onto the closed linear span of plane spins at zero. Let $k^{\mathrm{cut}}_t=G_{-\{x_1=0\}}(F_t,F_t)/H$ for $t\ge1$. Application of (1) to $F_t+F_{-t}$, using unrestricted projection as an upper bound for positive prediction, gives

$$
 2k_0+2k_{2t}-2k^{\mathrm{cut}}_t\le4(k_0-2d_t+e_t).
 \tag{9}
$$

Both projections agree by reflection. We claim $k^{\mathrm{cut}}_t\le2d_t+o(1)$ for each fixed $t,L$. For $0<\delta<1/4$ erase $|x_1|\le m$, $m=\lfloor\delta R\rfloor$. In (4) use $f=R$ times the exact test at $tR+m$ and $b_0=R$ times the average at layers $j$ for $0\le j<\lfloor m/2\rfloor$. Here $b_0$ has bounded coefficients at fixed $\delta$ and $R^2H=L^2NX$. We justify the extension of (4) to this concentrated $f$ next. Translating the resulting half-space by $-m$ leaves the cut plane exactly at zero. In the full graph translating a plane sum by $s\le2m$ costs $O_L(\delta^a+\delta)$ in squared norm divided by $H$ (take $0<a<1$). Indeed, for $r=\|z\|_\infty\ge s\ge1$,

$$
 0\le G(0,z)-G(s,z)\le g(r)-g(r+s)\le C(s/r)g(\lfloor r/2\rfloor). \tag{10}
$$

For the middle inequality transfer the added distance to the largest coordinate by diagonal reflection monotonicity, then use reflection Cauchy–Schwarz on the difference of the two layer kernels at distances $r,r+s$. That difference is positive semidefinite by the positive transfer contraction. Convexity gives the last bound. For $r<s$ use the axial upper bound. Summing with (2) gives the stated cost, with a vanishing rounding error.

In the proof of (4) now take $Y=f+b_0$. Its row sum $G(l,Y)\lesssim_{L,\delta}X$ follows from the plane sum in (2). Also $J(Y,Y,Y,Y)=o((NX)^2)$. To see this, approximate the concentrated part by averaging it over $\epsilon R$ layers for fixed $\epsilon>0$. The averaged test has bounded coefficients and the squared difference is $O_L(\epsilon^a NX)$ by (10). By the Gaussian moment upper bound for nonnegative linear combinations, the sixth moments of both tests are $O_{L,\delta}((NX)^3)$. Telescoping the fourth moments and applying Cauchy–Schwarz, then sending $\epsilon$ to zero, proves the assertion. Instead of the single-row translation estimate in (4) sum the derivative using Hölder to get
$$
 \sum_l (b_0)_l |(A_0u)_l|
 \lesssim_{L,\delta} (Xg(R))^{1/4}
 \big(\sum_l(b_0)_l\big)^{3/4}
 J(b_0,Y,Y,Y)^{1/4}=o(NX).
$$
This proves the needed extension. The left side of (4) is exactly $R^2H k^{\mathrm{cut}}_t$. By (10) its right side divided by $R^2H$ is at most $2d_t+O_L(\delta^{a/2})+o(1)$, since $k_0$ is bounded at fixed $L$. Sending $\delta$ to zero proves the claim. Therefore (9) implies
$$
 d_{2t}\ge2d_t-2e_t-o(1). \tag{11}
$$

## 5. The plane projection of a normal difference vanishes

Write $A(p)$ for the transverse Fourier transform of $G(0,z)$, $D(p)$ for that of $G(0,z)-G(tR,z)$, and $\Phi(p)$ for that of $\phi(z/W)$. Use normalized Haar measure on $[-\pi,\pi]^2$. At $K<K_c$ all pair sums converge. The transfer representation gives $0\le D\le A$. Projection by Fourier modes gives

$$
 e_t=H^{-1}\int |\Phi(p)|^2 D(p)^2/A(p)\,dp .
$$

Indeed the squared projection is the squared dual norm against trigonometric polynomials with variance weight $A$.

We record two elementary spectral bounds for small $s$, with radii rounded to integers.
$$
 \int_{\|p\|_\infty\le s} A(p)\,dp\le C g(1/s),\qquad
 \inf_{\|p\|_\infty\le c s} A(p)\ge c s^{-2}g(1/s)
 \qquad (1\le1/s\le\xi).
 \tag{12}
$$
For the upper bound majorize by a constant times a periodized Gaussian of width $s$. Its Fourier coefficients are $Cs^2\exp(-c s^2|z|^2)$, and sum against $G(0,z)$ to a quantity comparable to $g(1/s)$ by (2). For the lower bound, in this same Gaussian integral discard the tail outside $\|p\|_\infty\le C_0s$ using a Gaussian of twice the width and choose $C_0$ large. Also discard the strips $|p_i|\le\rho s$. A Gaussian majorant of widths $\rho s,s$ gives mass at most $C\rho(1+|\log\rho|)g(1/s)$. Indeed for $\|z\|_\infty\le1/s$ use (2) for the plane sum times $\rho s^2$. Outside that square use $G(0,z)\lesssim g(1/s)/(s\|z\|_\infty)$ and sum over the long coordinate out to $1/(\rho s)$ with Gaussian tails. Fix $\rho$ small. A point with both frequencies at least $\rho s$ in absolute value then has density at least $c s^{-2}g(1/s)$. The plane transform decreases in each absolute frequency by reflection positivity, as also follows by integrating the full transform over the discarded momentum. For fixed other momentum, positive transfer in that coordinate gives a nonnegative mixture of $\lambda^{|n|}$, $0\le\lambda<1$, in the remaining displacement $n$. Their Fourier transforms are decreasing on $[0,\pi]$. This proves (12).

On $\|p\|_\infty\le1/(\sqrt L R)$, (12) with a suitable constant in $s$ and (2) give $A(p)\gtrsim P L^{a/2}$ for sufficiently large $L$ and then $R$. Split the real-space difference kernel at $\|z\|_\infty=W$. By (10) and (2), the inner part has $\ell^1$ norm at most $C_tP(1+\log L)$, the outer part has squared $\ell^2$ norm at most $C_t P^2/W^2$. Thus $\int |\Phi|^2D^2\lesssim_t W^2P^2(1+\log L)^2$ by Plancherel and $\|\Phi\|_\infty\lesssim W^2$. On the remaining frequencies use $D^2/A\le A$ and $|\Phi(p)|\le C_m W^2(1+W\|p\|_\infty)^{-m}$ by finite differences. On a dyadic band of outer radius $s\ge1/(\sqrt L R)$, (12) and (2) bound the normalized integral by $C_m L^2(1+Rs)^2(Ws)^{-2m}$. For $s$ of order one use $\int A=1$ and $R^2g(R)\gtrsim1$. Summing with $m=6$ proves
$$
 \lim_{L\to\infty}\limsup_{R\to\infty} e_t=0. \tag{13}
$$

## 6. Growth of the normal difference

Uniformly for $L\ge4$, $d_1\ge c>0$ for large $R$. Indeed for $\|z\|_\infty\le\epsilon R$, $G(0,z)\ge g(2\epsilon R)\ge c\epsilon^{-1}g(R)$ and $G(R,z)\le g(R)$, while the transverse weights overlap on order $W^2$ sites. Fix $\epsilon$ small. For each fixed $L,t$, (10) and (3) give
$$
 \limsup_R d_t\le C t^{(1+b)/2}.
$$
For radii below $R$ use (2). Between $R$ and $tR$ sum $r g(r)$, and above $tR$ sum $tR\, g(\lfloor r/2\rfloor)$ out to the support diameter. The constants are independent of $L,t$ since (3) holds on every fixed multiple eventually. Iterate (11) up to any fixed dyadic $t$, then take the sequence limit inferior followed by $L\to\infty$. By (13) the result is at least $ct$, contradicting the previous bound for large fixed $t$.

Thus $B_R\lesssim M_R$. The reverse follows by using the inner third cube. Since $B_R-B_{R/2}\gtrsim M_R$ by (2) and the axial lower comparison, the dyadic contraction $B_{R/2}\le(1-c)B_R$ yields the stated strict relative exponent. This argument concerns zero-field correlations and supplies no numerical value of a critical exponent.
