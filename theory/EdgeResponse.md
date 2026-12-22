# Divergence of susceptibility at the three-dimensional Lee–Yang edge

This note concerns the singularity **at the moving edge**, at any fixed disordered coupling. It can be read independently of the one-arm estimate and of recent scaling-limit claims. We use the elementary complex block argument of [LeeYang, Section 2](LeeYang.md), Lee–Yang, and the monotonicity of signed spin cumulants. All field variables are dimensionless.

The [square-root comparison](RootFlow.md) strengthens the spatial bounds in Section 7. With $s=\alpha-y\downarrow0$, it gives $\xi_2(iy)\gtrsim_K s^{-3/14}\log^{-1/7}(1/s)$ and $\xi_{\exp}(iy)\gtrsim_K s^{-1/4}$, with no density assumption.

## Statement

Let $0\le K<K_c$ on the simple cubic lattice. Write $p(h)$ for infinite-volume log partition function per site, $\alpha>0$ for its Taylor radius at zero, $\alpha_n$ for the first positive imaginary field zero in a free cube of side $n$, and $L=\max(1,\lceil \xi(K)\rceil)$ with $\xi(0)=0$. For each fixed $K$, without any critical scaling input, the argument below gives

$$
 \boxed{\quad p''(iy)\ \ge\ c_K [1-(y/\alpha)^2]^{-1/2}
       \qquad(0\le y<\alpha).\quad} \tag{1}
$$

Here the primes are complex field derivatives, so the real quantity on the left is $-d^2p(iy)/dy^2$. Also as $n\to\infty$,

$$
 0\le \alpha_n/\alpha-1\le C_K(\log n/n)^2 . \tag{2}
$$

Under the additional critical real-shell estimate (A) in [LeeYang](LeeYang.md), both statements have uniform forms. In (1) one can use $c_K=c\chi(K)$, where $\chi=p''(0)$, and in (2) one can use $C[\log(2n/L)/(n/L)]^2$ for $n\ge C_0 L$. The proof separates these two levels. For fixed $K$ the constants are not claimed to be sharp. The case $K=0$ follows immediately from $p=\log(2\cosh h)$ and $\alpha_n=\alpha=\pi/2$.

Section 7 bounds the spatial extent of the response at $0<K<K_c$. With $\Delta=1-(y/\alpha)^2$, the second-moment length of the positive truncated pair satisfies
$$
 c_K\Delta^{-1/10}\le\xi_2(iy)\le C_K\Delta^{-1/2}.
$$

The exponent $1/2$ in (1) is a one-sided bound. In the usual notation for a density proportional to $(a-\alpha)^\sigma$ just above the edge, it implies $\sigma\le 1/2$ if that law exists. For $K>0$ the spatial argument in Section 7 also implies $\sigma\ge-1/4$. No density hypothesis enters the proof.

## 1. Positive measures seen from individual sites

[Jiang and Newman, Theorem 1](https://arxiv.org/pdf/2210.03602#page=2) gives $\alpha_n\downarrow\alpha>0$. Set $u_a=(\alpha/a)^2$ for every positive imaginary zero $ia$ of a free cube, including periodic translates. Define
$$
 \mu_n=\frac{2L^3}{n^3}\sum_{a>0}u_a\,\delta_{u_a},\qquad
 b_{k,n}=\int u^{k-1}\,d\mu_n
 =\frac{L^3\alpha^{2k}(-1)^{k-1}p_n^{(2k)}(0)}{(2k-1)!}.
 \tag{3}
$$
The support lies in $[0,1]$. By [LeeYang, Section 5](LeeYang.md) the measures converge weakly to a finite $\mu$ with support supremum 1, moments $b_k$ and total mass $b_1=L^3\alpha^2\chi$. Equivalently take limits using compact support, convergence of the real pressures and the paired zero product. Under (A), $b_1\asymp1$ uniformly by [LeeYang, (2)](LeeYang.md).

There is a positive measure $\mu_{x,n}$ for each site, averaging to $\mu_n$, supported on the same allowed zero locations. To see this let $m_x(h)$ be the local spin mean under a uniform field. In fugacity variables $z_j=e^{-2h_j}$ the multiaffine partition polynomial is $A+z_x B$ at fixed other fugacities. Multivariate Lee–Yang gives $|B/A|\le1$ when those fugacities have modulus less than one. Thus $m_x=(A-z_xB)/(A+z_xB)$ has positive real part in $\Re h>0$. At a pole $ia$, approach within the right half-plane along every angle. The leading Laurent term forces a simple pole with real positive residue $r_{x,a}$. Give an absent pole residue zero. The site average of $m_x$ is $p_n'$, so the sum of residues over sites equals the multiplicity.

Subtract from $m_x$ one term $r_{x,a}\coth(h-ia)$ per distinct pole modulo $i\pi$. The difference is rational in $e^{-2h}$, regular also at zero and infinity, hence constant. It vanishes by oddness, pairing the pole classes at opposite angles. The standard paired partial fractions of $\coth$ now give

$$
 \mu_{x,n}=2L^3\sum_{a>0}^{\rm distinct}r_{x,a}u_a\,\delta_{u_a},
 \qquad L^3\alpha^2\,\frac{m_x(h)}{h}
 =\int\frac{d\mu_{x,n}(u)}{1+(h/\alpha)^2u}.
 \tag{4}
$$

The distinct sum runs over positive field locations, with all periods. There is no assumption of uniformity of the residues across sites.

By [Camia, Jiang and Newman, Theorem 1 and (6)](https://arxiv.org/pdf/2207.12247#page=1) with their [corrected proof](https://arxiv.org/abs/2611.09151), each signed joint cumulant of even order is nonnegative and increases as bonds are added, including repeated sites. The $k$th coefficient in (4) sums these cumulants with one site fixed and all others free. It is therefore monotone in the domain. The infinite rooted limit equals $b_k$ by translation invariance and averaging. Indeed a fixed inner cube about the root fits at a fraction tending to one of the sites, and the infinite rooted supremum bounds every site from above. Consequently
$$
 0\le b_{k,x,n}:=\int u^{k-1}\,d\mu_{x,n}\le b_k,\qquad
 b_{k,n}\le b_k. \tag{5}
$$
This is an inequality for moments. We do not order these measures on arbitrary sets.

## 2. Exponential accuracy for a central observation

Use $N=n/L$. In this section constants may depend on $K$ for the fixed-temperature proof. In the uniform assertion they are independent of $K\in[K_0,K_c)$, using (A). There is a collection of disjoint interior observations $B$ covering a fixed fraction of the cube for $N$ sufficiently large. For each such observation take the average measure $\mu_{B,n}=|B|^{-1}\sum_{x\in B}\mu_{x,n}$. We claim
$$
 \left|\int u^j\,d(\mu_{B,n}-\mu)\right|
 \le C\exp(Cj-cN),\qquad j\ge0 . \tag{6}
$$

**Fixed coupling.** Take single sites in the central half. [LeeYang, Section 2](LeeYang.md) supplies a disk of radius $r_K>0$, independent of the volume, in which single-cube marginals have norm at most 1.01 and the difference produced by changing the exterior is exponentially small in the distance. The ring proof works for two different free graphs agreeing out to this distance. In the recursion take the supremum over pairs with identical interior, including common additional pins there. Their conditional kernels inside the next ring are identical. At the last step bound the difference by $2.02$. Comparing to larger free boxes and applying Cauchy's coefficient bound to $m_x$ on a circle of radius less than $r_K$ proves (6) using (4)–(5). The real part of the field can vary on the circle because the block argument works for arbitrary real fields.

**Uniform strengthening under (A).** Take full tiling cubes of side $b=\lceil C_1 L\rceil$ inside the central half, using [LeeYang, Section 3](LeeYang.md). Put $s=\sqrt{\chi b^3}$ and use a circle $|h|=c_1/s$ with $c_1$ small. To obtain the correct prefactor, condition on a ring around $B$. In the 27-cube interior with free outer edges at $h=0$, the sum $M_B$ has second moment at most $s^2$ by Griffiths. In the graph including the ring with free outer edges this same bound holds. Conditioning the latter graph on any ring assignment changes the probability of each assignment in $B$ by at most a constant factor by [LeeYang, (7)](LeeYang.md), applied 98 times. Thus the conditional second moment is at most $C s^2$. Turning on $\Re h$ in the interior changes the conditional mean by at most $|{\Re h}| b^3\chi$ by Ding–Song–Sun and FKG. The variance is at most $s^2$. The remaining phase tilt has denominator of modulus at least $1-\delta$ as in [LeeYang, (6)](LeeYang.md). Thus every conditional complex expectation of $M_B$ has modulus at most $C s$.

The ring marginal difference is at most $Ce^{-cN}$ by the same chain product estimate as for the central cube. Hence the difference of means of $M_B/|B|$ is at most $C(s/b^3)e^{-cN}$. The conversion of its coefficient of degree $2j+1$ to the moment in (6) costs $L^3\alpha^{2j+2}(s/c_1)^{2j+1}$. Since $\alpha s\asymp1$ and $b\asymp L$, this proves (6) with uniform constants.

## 3. A first polynomial lower bound with no density assumption

There are constants $d,D>0$ with $b_k\ge d e^{-Dk}$. At fixed coupling use positive mass on $[1/2,1]$. For the uniform statement use [LeeYang, (13)](LeeYang.md) and the scaling of $\alpha$. For $n=\lceil C_2 k L\rceil$ choose $C_2$ sufficiently large. By (6) each central observation then retains at least half of $b_{2k}$. Positivity and the fixed volume fraction imply $b_{2k}\le C b_{2k,n}$. On the other hand the sum of squares of nonnegative numbers is at most the square of their sum. From (3) and (5),

$$
 b_{2k}\le C b_{2k,n}
 \le C(n/L)^3 b_{k,n}^2\le C' k^3 b_k^2 .
$$

Iterate at $k,2k,4k,\ldots$ and use $b_{2^jk}^{1/2^j}\to1$ from the support endpoint. The accumulated factor is $\prod_{i\ge0}(C'(2^ik)^3)^{1/2^{i+1}}=8C'k^3$. Thus

$$
 b_k\ge c k^{-3}\qquad(k\ge1). \tag{7}
$$

In particular $\int (1-u)^{-4}d\mu=\infty$ by the nonnegative power series. This step rules out a measure that reaches the edge with superpolynomially little weight.

## 4. Relative approximation of a resolvent and the singularity

Let $F_p(w)=\int (1-wu)^{-p}d\mu$ and $F_{p,n}$ the analogous box integral, $1/2\le w<1$, $\Delta=1-w$. For each fixed positive integer $p$ we have

$$
 c_p F_p(w)\le F_{p,n}(w)\le F_p(w)
 \qquad\text{if } n\ge C_p L/\sqrt\Delta . \tag{8}
$$

The upper bound follows from (5) term by term. The lower bound uses the Chebyshev polynomial $T_m$ of the first kind. Set

$$
 Q_m(u)=\frac{1-T_m(2u-1)/T_m(2/w-1)}{1-wu}.
$$

The numerator vanishes at $1/w$, so $Q_m$ is a polynomial of degree at most $m-1$. For $m=\lceil D/\sqrt\Delta\rceil$, $D$ a sufficiently large constant, $T_m(2/w-1)=\cosh(m\,\operatorname{arcosh}(2/w-1))\ge 2$. Thus on the **whole** interval $[0,1]$,
$$
 \tfrac12(1-wu)^{-1}\le Q_m(u)\le\tfrac32(1-wu)^{-1}.
$$
The sum of absolute monomial coefficients of $Q_m^p$ is at most $\exp(C_p m)$. This follows from the Chebyshev recurrence followed by division using the first $m$ terms of $\sum_{j\ge0} w^j u^j$. Apply (6) to $Q_m^p$. Increasing $C_p$ in (8) makes the absolute error less than $2^{-p-1}b_1$. Since $F_p(w)\ge b_1$, the lower bound follows first for each central observation and then, by positivity, for their contribution to the average. Relative approximation has reduced the necessary linear size from order $\Delta^{-1}$ to order $\Delta^{-1/2}$.

Choose $n=\lceil C_{2p} L/\sqrt\Delta\rceil$. In the box every atom with $u\ge1/2$ has mass at least $(L/n)^3$. The other atoms contribute at most $2^{2p} b_1$ to $F_{2p,n}$. As in Section 3, square the sum over the large atoms. With (8), this gives

$$
 F_{2p}(w)\le C_p\Delta^{-3/2}F_p(w)^2 .
$$

Hölder interpolation therefore gives
$$
 F_p'(w)\le p F_{p+1}(w)
 \le p F_p(w)^{1-1/p} F_{2p}(w)^{1/p}
 \le C_p (1-w)^{-3/(2p)}F_p(w)^{1+1/p}.
$$
Take $p=4$. By (7), $F_4(1)=\infty$. Integrating the bound on $-(F_4^{-1/4})'$ from $w$ to 1 gives
$$
 F_4(w)\ge c\Delta^{-5/2},\qquad
 F_2(w)\ge\Delta^2 F_4(w)\ge c\Delta^{-1/2}.
$$
Finally (4), averaged and continued inside the disk, gives at $w=y^2/\alpha^2$
$$
 L^3\alpha^2 p''(iy)=\int\frac{1+wu}{(1-wu)^2}\,d\mu\ge F_2(w).
$$
For $w\le1/2$ use $F_2(w)\ge b_1$. This proves (1), including its uniform form. The argument uses only positivity and finite-volume atom sizes after the local comparison. It does not postulate a continuum edge theory.

If the limiting zero count per site per unit field has density comparable to $(a-\alpha)^\sigma$ near $\alpha$ with $\sigma>-1$, the smooth map $a\mapsto u$ and nonzero weight there give the same power for $\mu$ at 1. Its contribution to $F_2$ is comparable to $\int_0^{c} t^\sigma(\Delta+t)^{-2}dt$. This is $o(\Delta^{-1/2})$ for every $\sigma>1/2$, proving the stated restriction.

If the imaginary magnetization has a finite one-sided limit at the edge, integrating (1) also gives
$$
 |\lim_{t\uparrow\alpha}p'(it)-p'(iy)|\ge c_K'\sqrt{\alpha-y}\qquad(\alpha/2\le y<\alpha).
$$
Thus any pure positive power describing this approach is at most $1/2$, without assumptions about a density.

## 5. Locating the first zero and bounding the population near it

There is a second way to exploit polynomial localization, now for powers. With $2u-1=\cos\theta$ write
$$
 u^j=\cos^{2j}(\theta/2)
 =2^{-2j}\sum_{r=-j}^j {2j\choose j+r}\cos(r\theta).
$$
Retain only $|r|\le m=\lceil D\sqrt{k\log(2k)}\rceil$ for $j=2k-1$. This is a polynomial in $u$ of coefficient sum in absolute value at most $e^{Cm}$ by the Chebyshev recurrence. The uniform error is at most $2e^{-m^2/j}$ by the binomial tail bound (zero when $m\ge j$). By (7) we can make this error less than $b_{2k}/(8 b_1)$ with a fixed $D$. Apply (6) at $n=\lceil C L m\rceil$. Thus $b_{2k}\le C b_{2k,n}$, now using much smaller boxes than in Section 3. Squaring and iterating exactly as there gives
$$
 b_{2k}\le C[k\log(2k)]^{3/2} b_k^2,
 \qquad b_k\ge c[k\log(2k)]^{-3/2}.
$$
Indeed the additional product converges after factoring out $\log(2k)$, since $\log(2^{i+1} k)\le(i+1)\log(2k)$.

Let $q=(\alpha/\alpha_n)^2$ and $N=n/L$. For sufficiently large $N$ take $k=\lfloor c_1 N^2/\log(2N)\rfloor$ with $c_1$ small. The same comparison applies. Since $b_{2k,n}\le b_1 q^{2k-1}$, taking logarithms proves (2). Finally choose $k=\lceil D_1\log(2/s)/s\rceil$ with $D_1$ large. The inequality $b_k\le\mu([1-s,1])+b_1(1-s)^{k-1}$ gives
$$
 \mu([1-s,1])\ge c\,s^{3/2}/\log^3(2/s).
$$
Near $u=1$ the weight $2L^3u$ differs from $L^3$ by bounded factors. Hence the limiting count per site in $[\alpha,(1+\varepsilon)\alpha]$ is at least $c L^{-3}\varepsilon^{3/2}/\log^3(2/\varepsilon)$ for small $\varepsilon$, understood as mass of the limiting counting measure. The same lower bound holds for the limit inferior of the free-box counts per site by applying weak convergence to a slightly smaller window, using $\alpha_n\ge\alpha$. The logarithms in this counting bound do not appear in (1).

## 6. Checks in other dimensions

At fixed subcritical coupling the argument works in dimension $d$ with the following changes. Replace the volume exponent by $d$ and use $3^d$ inner cubes and $5^d-3^d$ ring cubes. In the local argument take the norm ceiling $1+1/M$ for $M=5^d-3^d$, and choose the row error below $1/(4eM)$, attainable by exponential decay and a smaller disk. Then the chain-product contraction is strict. The initial lower bound becomes $b_k\ge c_K k^{-d}$, so $F_{d+1}(1)=\infty$. In (8) the atom bound gives $\Delta^{-d/2}$ in place of $\Delta^{-3/2}$. Integrating at $p=d+1$ and using $F_j\ge\Delta^{p-j}F_p$ gives
$$
 F_j(1-\Delta)\ge c_{K,j}\Delta^{d/2-j}\qquad(d/2<j\le d+1).
$$
For even $d$ the identity $(w^jF_j)'=j w^{j-1} F_{j+1}$ gives at least logarithmic divergence at $j=d/2$. For the chain the exact pressure derivative is $\sinh h/\sqrt{\sinh^2 h+e^{-4K}}$. At $K>0$ its imaginary-field divergence is of order $\Delta^{-1/2}$, in agreement with the $d=1,j=1$ bound. At $K=0$ the independent-spin pole is stronger.

The mechanism is dimension dependent because a box of side $O(\Delta^{-1/2})$ has discrete spectral weights of order at least $\Delta^{d/2}$ near the endpoint. Relative polynomial approximation makes this box relevant to the bulk even when the real zero-field correlation length is fixed. No claim about the actual three-dimensional edge exponent follows beyond the inequalities above.
## 7. A spatial singularity, with no assumption on the edge magnetization

Return to three dimensions and fix $0<K<K_c$. Put $w=(y/\alpha)^2$, $\Delta=1-w$, $\chi_y=p''(iy)$ and $M_y=-i p'(iy)$. For $0\le y<\alpha$ let $C_y(x,z)$ be the infinite-volume limit of the truncated spin pair in field $iy$ in free boxes. Despite the complex weights, it is nonnegative. We obtain
$$
 \begin{split}
 \sum_{\|z\|_\infty\ge R} C_y(0,z)&\le C_K\chi_y\, e^{-c_K R\sqrt{\Delta}},\\
 \xi_2(iy)^2&:=\frac{\sum_z |z|_2^2 C_y(0,z)}{6\chi_y},\\
 c_K\Delta^{-1/10}&\le \xi_2(iy)\le C_K\Delta^{-1/2}
 \qquad (\Delta\downarrow0).
 \end{split} \tag{9}
$$
If $M_y$ stays bounded, the lower bound improves to $c_K\Delta^{-1/6}$. The upper bound on the spatial tail can use $C e^{-cR\sqrt\Delta/L}$ in place of the exponential with prefactor under (A).

**Summing the imaginary-field covariances.** The Taylor series for $C_y(x,z)$ in powers of $y$ has nonnegative coefficients increasing under inclusion, by the same signed cumulant theorem. Each finite-volume series converges for $y<\alpha$ by Lee–Yang and the free-box bound on the first zero. The sums over the second site in increasing boxes tend to $\chi_y$ by (4)–(5) and the nonnegative series. This proves existence, translation invariance and $\sum_z C_y(0,z)=\chi_y$ by monotone convergence. Moreover
$$
 0\le C_y(x,z)\le G(x-z)+M_y^2 . \tag{10}
$$
For distinct sites, differentiate $\log Z(iy)-\log Z(0)$ with respect to their bond strength, allowing a new bond of strength zero. All nonconstant Taylor coefficients of this difference in $y$ have nonpositive derivatives by the signed cumulant theorem. The untruncated pair is therefore at most its zero-field value. Derivatives of the finite system may be taken inside any strictly smaller disk by continuity. Subtract the product of the two imaginary means and pass to the limit. For coincident sites (10) is equality.

**The upper tail.** In the central observations of a free cube of side $n$ compare the rooted susceptibility to the bulk. Its integral kernel against (4), up to the common positive normalization, is $(1+wu)/(1-wu)^2$. Replace it by $(1+wu)Q_m(u)^2$ from Section 4, with $m=\lfloor c_0 n/L\rfloor$. The relative error is at most $C\exp(-cm\sqrt\Delta)$ by the explicit denominator $T_m(2/w-1)$. This works also for $0<w<1/2$, and at $w=0$ use the constant polynomial. The absolute integral error for the replacement polynomial is at most $C e^{-c n/L}$ by (6), taking $c_0$ small. The original rooted integral is at most the bulk integral by (5), and the latter is at least $b_1$. This gives a relative difference at most $C e^{-c(n/L)\sqrt\Delta}$. Constants here depend on $K$ unless (A) is used. All omitted sites contribute nonnegatively to that difference, by coefficient monotonicity of the pair. A cube of side $n=R$ omits every displacement of max norm at least $R$ from each of its sites. Averaging over the roots proves the first line of (9). Small boxes are covered by changing the constant. Summing the tail proves the upper bound for $\xi_2$.

**A local shift constrains the spatial response.** In a finite graph with arbitrary purely imaginary site fields and nonzero partition function, set $M_i=-i\langle\sigma_i\rangle$, $W_{ij}=\langle\sigma_i\sigma_j\rangle$. Both are real by spin reversal. For a nearest-neighbour bond of strength $K>0$ put $r=e^{-2K}$. Then
$$
 (1-W_{ij})^2+(M_i-M_j)^2
 \le r^2\big[(1+W_{ij})^2+(M_i+M_j)^2\big]. \tag{11}
$$

Indeed the partition sums with spins $(i,j)$ fixed at $++,+-,-+,--$ are $a,b,\overline b,\overline a$. Remove their direct bond. With $i$ pinned plus, the polynomial in the fugacity of $j$ is zero-free in the open unit disk when the other fugacities have modulus less than one, by multivariate Lee–Yang with the fugacity of $i$ set to zero. Its constant coefficient dominates its linear coefficient in modulus, also when the other fugacities tend to the unit circle. Restoring the bond gives $|b|\le r|a|$. Expressing their real and imaginary parts in the observables gives (11).

Start now at uniform $iy$. Increase the imaginary field at a single site $k$ by $\theta$. The exact transformation follows by multiplying the weight by $\cos\theta+i\sigma_k\sin\theta$:
$$
 M_i'=M_i+t C_y(i,k),\qquad
 t=\frac{\sin\theta}{\cos\theta-M_k\sin\theta}.
$$
The finite-volume $C_y$ is meant here. Every real $t$ is attainable with nonvanishing denominator, since the direction $(\cos\theta,\sin\theta)$ can be chosen proportional to $(1+tM_k,t)$. This also works for $i=k$. Choose $t$ to cancel $M_i'+M_j'$ on a given nearest-neighbour pair. The sum $C_y(i,k)+C_y(j,k)$ is strictly positive for a connected box, by its positive zero-field term. Maximizing $r^2(1+W)^2-(1-W)^2$ over real $W$ in (11) gives
$$
 |M_i'-M_j'|\le 2 r/\sqrt{1-r^2}.
$$
Take the infinite-volume limit of the resulting inequality in the *unshifted* means and covariances. Translation invariance yields
$$
 \boxed{\quad M_y\,\frac{|C_y(i,k)-C_y(j,k)|}{C_y(i,k)+C_y(j,k)}
 \le D_K:=r/\sqrt{1-r^2}.\quad} \tag{12}
$$
There is no requirement that the shifted angles stay inside the original homogeneous gap.

For $M_y\ge 2D_K$, iterating (12) from $C_y(k,k)=1+M_y^2$ gives
$$
 C_y(i,k)\ge (1+M_y^2)\left(\frac{M_y-D_K}{M_y+D_K}\right)^{\|i-k\|_1}.
$$
In particular a ball of radius comparable to $M_y$ retains a fixed fraction of the diagonal for large $M_y$. Summation gives $\chi_y\ge c_K M_y^5$, also for bounded $M_y$ by $\chi_y\ge1$. Two consequences follow.

* Since $dM_y/dy=\chi_y$, integrating the differential inequality up to the edge gives $M_y\le C_K(\alpha-y)^{-1/4}$. By (4) this implies $\mu([1-s,1])\le C_K s^{3/4}$ on taking $w=1-s$, since $1-wu\le2s$ on that interval. In particular there is no atom. Since $\chi_y$ increases by the series, integrating to $(y+\alpha)/2$ also gives $\chi_y\le C_K\Delta^{-5/4}$. A power-law density at the edge must have $\sigma\ge-1/4$.
* By (10), each site contributes at most $1+M_y^2\le C_K\chi_y^{2/5}$. A ball of radius a small constant times $\chi_y^{1/5}$ therefore carries at most half the response when $\chi_y$ is large. The remaining sites give $\xi_2(iy)\ge c_K\chi_y^{1/5}\ge c_K'\Delta^{-1/10}$ by (1). If $M_y$ is bounded, the same volume argument gives $\xi_2(iy)\ge c_K\chi_y^{1/3}$.

Combining the two mass estimates, in the field coordinate $a$ the limiting count per site $\mathcal N$ of positive imaginary zeros obeys
$$
 c_K\frac{\varepsilon^{3/2}}{\log^3(2/\varepsilon)}
 \le \mathcal N([\alpha,(1+\varepsilon)\alpha])
 \le C_K \varepsilon^{3/4}.
$$
The argument uses positivity of the truncated pair series. It does not assume a positive Gibbs probability law at imaginary field. At $K=0$ the two-site inequality loses its strict factor, the edge is an atom and the susceptibility diverges without any growing spatial length. In one dimension the same propagation gives $\chi_y\ge c_K M_y^3$ and $M_y\le C_K(\alpha-y)^{-1/2}$, the correct power for the interacting chain.
## 8. Motion of a zero under changes of real bonds

The same local inequality bounds the speed of *each* field zero, including zeros beyond the first. On a finite connected positive-bond graph the zeros are simple by the Nishimori–Griffiths result quoted in [Hou, Jiang and Newman, Proposition 1](https://arxiv.org/pdf/2208.00917#page=6). At $h=ia$ write $r_i$ for the site residues from (4), so $\sum_i r_i=1$. The coefficient of $(y-a)^{-1}$ in $M_i$ is $-r_i$. The corresponding coefficient in $W_{ij}=\partial_{K_{ij}}\log Z(iy)$ is $-\partial_{K_{ij}} a$. Multiply (11) by $(y-a)^2$ and take the limit. For $r=e^{-2K_{ij}}$ this gives
$$
 (1-r^2)(\partial_{K_{ij}}a)^2+(r_i-r_j)^2
 \le r^2(r_i+r_j)^2.
$$
Thus for uniform coupling in a free cubic box, $|da/dK|\le6/\sqrt{e^{4K}-1}$ independently of volume. Integrating and passing to the first-zero limit gives
$$
 0\le\alpha(K_1)-\alpha(K_2)
 \le3\big[\arccos(e^{-2K_2})-\arccos(e^{-2K_1})\big]
 \quad (0<K_1\le K_2).
$$
This bound controls continuity. It is too coarse to identify a thermal exponent.
